"""Per-agent workspace and sandbox (Section 3.3, "Agent Harness").

Each agent gets a fresh temporary workspace that contains only the files of
its task and its skill: an analyzer gets its raw spectrum, the main agent the
reports, the verifiers no raw spectra.  Bash runs a real shell inside an OS
sandbox (new user, mount, network and PID namespaces, read-only minimal
root) that exposes only this workspace; Read/Write/Edit take paths relative
to it.  Controller-owned inputs (raw spectra, skills, reports.json) are
restored when a command modifies them.
"""

from __future__ import annotations

import json
import os
import sys
import re
import signal
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

from .probes import MAX_OUT
from .text_edit import replace_text

# Read returns whole numbered lines up to this many characters, below the
# 7000-char tool-result cut of the main agent and aux loops, and says where the
# next page starts instead of ending in a bare ``<truncated>``.
READ_MAX_CHARS = 6000
READ_DEFAULT_LINES = 2000
READ_MAX_LINE_CHARS = 2000


@dataclass
class ShellResult:
    ok: bool
    output: str
    truncated: bool = False


class Workspace:
    """Persistent per-agent workspace behind one general shell tool."""

    def __init__(self, *, mode: str, spectrum_path: Optional[str] = None,
                 skill_text: str = "",
                 skill_dirs: Optional[list[str]] = None,
                 timeout: int = 120,
                 input_spectra: Optional[list[tuple[str, str]]] = None,
                 spectrum_name: Optional[str] = None,
                 inventory_only: bool = False):
        if mode not in {"spectrum", "main"}:
            raise ValueError(f"unsupported shell mode: {mode}")
        if mode == "spectrum" and not spectrum_path:
            raise ValueError("spectrum workspace requires spectrum_path")
        self.mode = mode
        self.timeout = timeout
        self._tmp = tempfile.TemporaryDirectory(prefix=f"spectrum-{mode}-")
        self.root = Path(self._tmp.name).resolve()
        # No package code is importable by a model command: every
        # deterministic tool an agent runs is a skill script whose source is
        # in its context.  The (empty, read-only) /package mount is kept so
        # the sandbox layout does not change.
        self._pkg = tempfile.TemporaryDirectory(prefix="spectrum-pkg-")
        self.package_root = Path(self._pkg.name).resolve()
        self.assigned_path: Optional[Path] = None
        self.staged_spectra: dict[str, Path] = {}
        # inventory_only (the main agent): the raw files are not staged;
        # spectra.json lists which spectra exist (id -> file name and kind).
        self.inventory: dict[str, dict[str, str]] = {}
        # Controller-owned inputs are readable evidence, not model-authored
        # artifacts. Keep byte snapshots so a shell command cannot silently
        # replace evidence and then validate a graph against the replacement.
        self._protected: dict[Path, bytes] = {}
        if spectrum_path:
            src = Path(spectrum_path).resolve()
            suffix = src.suffix if src.suffix else ".txt"
            display_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", spectrum_name or "assigned_spectrum")
            self.assigned_path = self.root / f"{display_name}{suffix}"
            shutil.copy2(src, self.assigned_path)
            self.staged_spectra[display_name] = self.assigned_path
        elif input_spectra and inventory_only:
            from .files import identify_file
            for spectrum_id, spectrum_path in input_spectra:
                src = Path(spectrum_path)
                if src.is_file():
                    self.inventory[str(spectrum_id)] = {
                        "file": src.name, "kind": identify_file(str(src)).kind}
            (self.root / "spectra.json").write_text(
                json.dumps(self.inventory, ensure_ascii=False, indent=1), encoding="utf-8")
        else:
            if input_spectra:
                spectra_dir = self.root / "spectra"
                spectra_dir.mkdir()
                for spectrum_id, spectrum_path in input_spectra:
                    src = Path(spectrum_path).resolve()
                    if not src.is_file():
                        continue
                    safe_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(spectrum_id))
                    suffix = src.suffix if src.suffix else ".txt"
                    target = spectra_dir / f"{safe_id}{suffix}"
                    shutil.copy2(src, target)
                    self.staged_spectra[str(spectrum_id)] = target
        from .modalities import skills_enabled
        if skill_text or skills_enabled():     # no SKILL.md in the no-skill ablation
            (self.root / "SKILL.md").write_text(skill_text or "<no skill card>\n",
                                                 encoding="utf-8")
        # A skill folder (reference.md, scripts/) is staged read-only under
        # ./skill/; the model copies a template before editing it.
        for folder in skill_dirs or []:
            if folder and os.path.isdir(folder):
                shutil.copytree(folder, self.root / "skill", dirs_exist_ok=True)
                from .modalities import unit_test_enabled
                if not unit_test_enabled():     # unit-test ablation: no test template
                    for name in ("test_candidate.py", "score_candidates.py"):
                        (self.root / "skill" / "scripts" / name).unlink(missing_ok=True)

        self._snapshot_protected()

    @property
    def spectrum_ids(self) -> list[str]:
        """Ids of the input spectra, staged or listed in spectra.json."""
        return list(self.staged_spectra) or list(self.inventory)

    def update_main_context(self, constraints: Optional[dict[str, Any]],
                              reports: list[dict[str, Any]]) -> None:
        if self.mode != "main":
            raise RuntimeError("not a main agent workspace")
        (self.root / "reports.json").write_text(
            json.dumps(reports, ensure_ascii=False, indent=2), encoding="utf-8")
        self._snapshot_protected()
        # Constraints remain controller state.  They are intentionally not
        # serialized into the model-facing workspace: the model must derive,
        # audit, and repair its own molecule_spec.json from reports and raw
        # spectra.
        (self.root / "constraints.json").unlink(missing_ok=True)

    def _snapshot_protected(self) -> None:
        """Remember controller-owned workspace files for tamper detection."""
        paths = [self.root / "SKILL.md", self.root / "spectra.json"]
        paths.extend(self.staged_spectra.values())
        paths.extend(path for path in (self.root / "spectra").glob("*")
                     if path.is_file())
        paths.extend(path for path in (self.root / "skill").rglob("*")
                     if path.is_file())
        if self.mode == "main":
            paths.append(self.root / "reports.json")
        for path in paths:
            try:
                self._protected[path.resolve()] = path.read_bytes()
            except OSError:
                continue

    def _restore_protected(self) -> list[str]:
        """Restore modified controller inputs and return relative path names."""
        changed: list[str] = []
        for path, original in self._protected.items():
            try:
                current = path.read_bytes()
            except OSError:
                current = None
            if current == original and not path.is_symlink():
                continue
            try:
                # Never follow a model-planted symlink: the controller runs on
                # the host, so writing through it would overwrite a host file.
                if path.is_symlink() or path.exists():
                    path.unlink()
                path.parent.mkdir(parents=True, exist_ok=True)
                fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644)
                with os.fdopen(fd, "wb") as fh:
                    fh.write(original)
            except OSError:
                pass
            try:
                changed.append(str(path.relative_to(self.root)))
            except ValueError:
                changed.append(str(path))
        return changed

    def _mutable_target(self, target: Path) -> Optional[str]:
        protected = self._protected.get(target.resolve())
        if protected is not None:
            try:
                return str(target.resolve().relative_to(self.root))
            except ValueError:
                return str(target)
        return None

    def _safe_file(self, path: str, *, allow_reserved: bool = False) -> Path:
        """Resolve a model-selected relative path inside this workspace."""
        if not isinstance(path, str) or not path.strip():
            raise ValueError("file path is empty")
        raw = Path(path)
        if raw.is_absolute():
            raise ValueError(
                f"absolute path {path!r} is not allowed; Read/Write/Edit paths must be "
                "relative to the workspace root, e.g. 'evidence_matrix.json'")
        if ".." in raw.parts:
            raise ValueError("file path must stay inside the workspace")
        resolved = (self.root / raw).resolve()
        if self.root not in resolved.parents and resolved != self.root:
            raise ValueError("file path escapes the workspace")
        if resolved == self.root:
            raise ValueError("workspace directory is not a file")
        return resolved

    @staticmethod
    def _file_text(content: Any) -> str:
        if isinstance(content, dict) and set(content) == {"text"}:
            value = content["text"]
            if not isinstance(value, str):
                raise ValueError("content.text must be a string")
            return value
        if isinstance(content, str):
            return content
        try:
            return json.dumps(content, ensure_ascii=False, indent=2) + "\n"
        except (TypeError, ValueError) as exc:
            raise ValueError(f"file content is not serializable: {exc}") from exc

    @staticmethod
    def _atomic_text(path: Path, value: str) -> None:
        if len(value.encode("utf-8")) > 256_000:
            raise ValueError("file content exceeds 256 KiB")
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(f".{path.name}.tmp")
        tmp.write_text(value, encoding="utf-8")
        os.replace(tmp, path)

    def write_file(self, path: str, content: Any) -> ShellResult:
        """Write a workspace file atomically, including an existing file."""
        try:
            target = self._safe_file(path)
            protected = self._mutable_target(target)
            if protected:
                value = self._file_text(content)
                expected = self._protected[target.resolve()]
                if value.rstrip().encode("utf-8") != expected.rstrip():
                    raise ValueError(f"controller-owned input is read-only: {protected}")
                return ShellResult(True, f"<write_file> {path} already contains controller input")
            self._atomic_text(target, self._file_text(content))
            return ShellResult(True, f"<write_file> wrote {path}")
        except (OSError, TypeError, ValueError) as exc:
            return ShellResult(False, f"<write_file> {type(exc).__name__}: {exc}")

    def read_file(self, path: str, offset: Any = None, limit: Any = None) -> ShellResult:
        """Return numbered lines of a workspace file, one page at a time.

        Controller-owned inputs (SKILL.md, reports.json, spectra) are readable.
        A page ends on a whole line and names the offset of the next page, so
        a long file is never silently cut.
        """
        try:
            target = self._safe_file(path)
            if not target.is_file():
                return ShellResult(False, f"<read_file> file does not exist: {path}")
            start = 1 if offset in (None, "") else int(offset)
            count = READ_DEFAULT_LINES if limit in (None, "") else int(limit)
            if start < 1 or count < 1:
                raise ValueError("offset and limit must be positive integers")
            data = target.read_bytes()
            if b"\x00" in data[:8192]:
                return ShellResult(False, f"<read_file> {path} is a binary file")
            lines = data.decode("utf-8", errors="replace").splitlines()
            total = len(lines)
            if total == 0:
                return ShellResult(True, f"<read_file> {path} is empty")
            if start > total:
                return ShellResult(False, f"<read_file> offset {start} is past the end "
                                          f"of {path} ({total} lines)")
            out: list[str] = []
            used = 0
            end = start - 1
            for number in range(start, min(total, start + count - 1) + 1):
                line = lines[number - 1]
                if len(line) > READ_MAX_LINE_CHARS:
                    line = line[:READ_MAX_LINE_CHARS] + " <line truncated>"
                row = f"{number:6d}\t{line}"
                if out and used + len(row) + 1 > READ_MAX_CHARS:
                    break
                out.append(row)
                used += len(row) + 1
                end = number
            text = "\n".join(out)
            if start > 1 or end < total:
                text += f"\n<read_file> showed lines {start}-{end} of {total}"
                if end < total:
                    text += f"; continue with offset={end + 1}"
            return ShellResult(True, text, end < total)
        except (OSError, TypeError, ValueError) as exc:
            return ShellResult(False, f"<read_file> {type(exc).__name__}: {exc}")

    def edit_file(self, path: str, edits: Any) -> ShellResult:
        """Apply small text edits to an existing workspace file.

        Structured molecule-spec edits are handled by ``MoleculeSpecStore``
        at the graph boundary.  This workspace method intentionally handles
        only generic text files and test fixtures.
        """
        try:
            target = self._safe_file(path)
            protected = self._mutable_target(target)
            if protected:
                raise ValueError(f"controller-owned input is read-only: {protected}")
            if not target.is_file():
                return ShellResult(False, f"<edit_file> file does not exist: {path}")
            if not isinstance(edits, list) or not edits:
                return ShellResult(False, "<edit_file> edits must be a non-empty array")
            value = target.read_text(encoding="utf-8")
            for edit in edits:
                if not isinstance(edit, dict):
                    raise ValueError("each edit must be an object")
                op = str(edit.get("op") or edit.get("operation") or "").strip()
                if op in {"replace", "replace_text"}:
                    old, new = edit.get("old"), edit.get("new")
                    value = replace_text(value, old, new, edit.get("replace_all", False))
                elif op == "append":
                    text = edit.get("text")
                    if not isinstance(text, str):
                        raise ValueError("append requires string text")
                    value += text
                elif op == "prepend":
                    text = edit.get("text")
                    if not isinstance(text, str):
                        raise ValueError("prepend requires string text")
                    value = text + value
                else:
                    raise ValueError(f"unsupported text edit: {op!r}")
            self._atomic_text(target, value)
            return ShellResult(True, f"<edit_file> updated {path}")
        except (OSError, TypeError, ValueError) as exc:
            return ShellResult(False, f"<edit_file> {type(exc).__name__}: {exc}")

    def _environment(self) -> dict[str, str]:
        # Minimal environment: do not pass provider keys or the host user's
        # HOME to a model-controlled command. The package path is available so
        # the registered CLI can run, but no helper module is staged in the
        # workspace.
        env = {
            "PATH": os.environ.get("PATH", "/usr/local/bin:/usr/bin:/bin"),
            "PYTHONPATH": str(self.root) + os.pathsep + str(self.package_root),
            "LANG": os.environ.get("LANG", "C.UTF-8"),
            "LC_ALL": os.environ.get("LC_ALL", "C.UTF-8"),
            "PWD": str(self.root),
            # Candidate tests use one canonical module path.  Avoid stale
            # bytecode and pytest's prepend-path import collisions when a
            # model has repaired that file repeatedly.
            "PYTHONDONTWRITEBYTECODE": "1",
            "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
            "PYTEST_ADDOPTS": "--import-mode=importlib",
            # Make the normal ``cd ~`` fallback land in this workspace rather
            # than the host user's home directory.
            "HOME": str(self.root),
            "TMPDIR": str(self.root),
        }
        return env

    def _validate(self, command: str) -> tuple[bool, str]:
        """Run a normal shell while keeping the staging directory boundary.

        There is deliberately no executable or syntax allow-list.  The only
        rejected forms are obvious attempts to address a parent/host path;
        ``sed``, ``awk``, redirects, pipelines, scripts, and multiline shell
        remain available for files in this workspace.
        """
        if not isinstance(command, str) or not command.strip():
            return False, "empty command"
        if len(command) > 32_000:
            return False, "command exceeds 32000 characters"
        if re.search(r"(?:^|[\s'\"(])\.\.(?:[/\s'\")]|$)", command):
            return False, "parent-directory paths are outside the workspace"
        if re.search(r"(?:^|[\s'\"(])/((?:etc|proc|sys|root|home)/|/)", command):
            return False, "absolute host paths are outside the workspace"
        return True, ""

    def run(self, command: str) -> ShellResult:
        ok, why = self._validate(command)
        if not ok:
            return ShellResult(False, f"<shell policy error> {why}")
        cmd = self._sandbox_command(command)
        try:
            # Capture into temporary files rather than memory.  A model can
            # accidentally stream the named spectrum file indefinitely; the
            # parent only reads a bounded prefix after the process exits.
            with tempfile.TemporaryFile() as stdout_fh, tempfile.TemporaryFile() as stderr_fh:
                proc = subprocess.Popen(
                    cmd, cwd=self.root, env=self._environment(),
                    stdout=stdout_fh, stderr=stderr_fh, start_new_session=True)
                try:
                    proc.wait(timeout=self.timeout)
                except subprocess.TimeoutExpired:
                    # Kill the complete shell process group so background
                    # children cannot survive a timed-out model command.
                    try:
                        os.killpg(proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    proc.wait()
                    self._restore_protected()
                    return ShellResult(False,
                                       f"<shell timeout> exceeded {self.timeout}s")
                stdout_fh.seek(0)
                stderr_fh.seek(0)
                out = stdout_fh.read(MAX_OUT + 1).decode("utf-8", errors="replace")
                err = stderr_fh.read(MAX_OUT + 1).decode("utf-8", errors="replace")
        except subprocess.TimeoutExpired:
            return ShellResult(False, f"<shell timeout> exceeded {self.timeout}s")
        # Keep the end of stderr (the traceback line that matters) even when
        # stdout is long: stderr gets up to half of the output budget.
        truncated = len(out) > MAX_OUT or len(err) > MAX_OUT
        err = err.strip()
        if len(err) > MAX_OUT // 2:
            err = "<truncated>\n" + err[-(MAX_OUT // 2):]
        room = MAX_OUT - len(err) - 20 if err else MAX_OUT
        if len(out) > room:
            out = out[:max(0, room)] + "\n<truncated>"
            truncated = True
        if err:
            out = (out + "\n<stderr> " + err).strip()
        if not out.strip():
            out = "<no output>"
        changed = self._restore_protected()
        if changed:
            out = (out + "\n<workspace policy> controller-owned input was "
                   "modified and restored: " + ", ".join(changed)).strip()
        if proc.returncode != 0:
            # Same convention as Claude Code's Bash tool: the model sees the
            # exit status instead of guessing success from the text.
            out = f"{out}\nExit code {proc.returncode}"
        return ShellResult(proc.returncode == 0 and not changed, out, truncated)

    def _sandbox_command(self, command: str) -> list[str]:
        """Build an OS-isolated command when user namespaces are available.

        Textual path checks alone are bypassable by model-written Python that
        constructs a host path dynamically.  The command runs in a new user,
        mount, network and PID namespace, chrooted into a read-only tmpfs root
        that contains only /usr, /etc, /dev, the Python runtime (read-only),
        an empty read-only /package and this workspace (the
        only writable path).  Host data, other cases' workspaces, the repo
        source and /proc are not visible.  Set ``SPECODEX_OS_SANDBOX=0`` only
        on hosts without usable user namespaces.
        """
        enabled = os.environ.get("SPECODEX_OS_SANDBOX", "1").strip().lower()
        unshare = shutil.which("unshare")
        if enabled in {"0", "false", "off", "no"}:
            return ["/bin/bash", "--noprofile", "--norc", "-o", "pipefail",
                    "-c", command]
        if not unshare:
            return ["/bin/bash", "-c",
                    "echo '<sandbox unavailable: user namespaces are required>' >&2; exit 125"]
        # A virtualenv keeps its packages under sys.prefix while its python
        # symlinks into /usr; mount the venv itself so numpy/rdkit/pytest are
        # importable inside the sandbox.  Conda and system installs resolve
        # through the interpreter path as before.
        if sys.prefix != sys.base_prefix:
            runtime_root = str(Path(sys.prefix).resolve())
        else:
            runtime_root = str(Path(sys.executable).resolve().parents[1])
        if runtime_root == "/usr" or runtime_root.startswith("/usr/"):
            runtime_root = ""
        script = """set -eu
NEW=""
for d in /mnt /media /srv /opt; do
  if [ -d "$d" ]; then NEW="$d"; break; fi
done
[ -n "$NEW" ] || { echo '<sandbox unavailable: no staging mount point>' >&2; exit 125; }
mount -t tmpfs -o mode=755 tmpfs "$NEW"
mkdir -p "$NEW/usr" "$NEW/etc" "$NEW/dev" "$NEW/workspace" "$NEW/package" "$NEW/tmp"
for l in bin lib lib32 lib64 sbin; do
  if [ -L "/$l" ]; then ln -s "usr/$l" "$NEW/$l"; fi
done
mount --rbind /usr "$NEW/usr"; mount -o remount,bind,ro "$NEW/usr"
mount --rbind /etc "$NEW/etc"; mount -o remount,bind,ro "$NEW/etc"
mount --rbind /dev "$NEW/dev"
# /dev/shm is the host's shared tmpfs: replace it with an empty private one.
if [ -d "$NEW/dev/shm" ]; then mount -t tmpfs -o size=256m,mode=1777 tmpfs "$NEW/dev/shm"; fi
mount --bind "$1" "$NEW/workspace"
mount --bind "$2" "$NEW/package"; mount -o remount,bind,ro "$NEW/package"
if [ -n "$3" ]; then
  mkdir -p "$NEW$3"; mount --bind "$3" "$NEW$3"; mount -o remount,bind,ro "$NEW$3"
fi
mount -t tmpfs tmpfs "$NEW/tmp"
# Hosts whose coreutils are uutils (Rust) abort without /proc/self/auxv, and
# the sandbox has no /proc. Put the GNU variants (gnuls, gnumkdir, ...) first
# on PATH under their plain names.
GNUBIN=""
if readlink -f /usr/bin/ls | grep -q cargo; then
  mkdir -p "$NEW/gnubin"
  for f in /usr/bin/gnu*; do
    b=${f##*/gnu}
    if [ -n "$b" ] && [ -L "/usr/bin/$b" ] && readlink -f "/usr/bin/$b" | grep -q cargo; then
      ln -s "$f" "$NEW/gnubin/$b"
    fi
  done
  GNUBIN="/gnubin:"
fi
mount -o remount,ro,bind "$NEW"
RUNTIME_BIN=""
if [ -n "$3" ]; then RUNTIME_BIN="$3/bin:"; fi
export HOME=/workspace TMPDIR=/workspace/tmp PWD=/workspace
export PATH="${GNUBIN}${RUNTIME_BIN}/usr/local/bin:/usr/bin:/bin" PYTHONPATH=/workspace:/package
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
CHROOT=$(command -v chroot || echo /usr/sbin/chroot)
SETPRIV=/usr/bin/setpriv; [ -x "$SETPRIV" ] || SETPRIV=/bin/setpriv
exec "$CHROOT" "$NEW" "$SETPRIV" --inh-caps=-all --bounding-set=-all \\
  --no-new-privs /bin/bash --noprofile --norc -o pipefail \\
  -c 'cd /workspace && mkdir -p tmp && eval "$0"' "$4"
"""
        return [unshare, "--user", "--map-root-user", "--mount", "--net",
                "--pid", "--fork", "/bin/bash", "-c", script, "_", str(self.root),
                str(self.package_root), runtime_root, command]

    def close(self) -> None:
        self._tmp.cleanup()
        self._pkg.cleanup()
