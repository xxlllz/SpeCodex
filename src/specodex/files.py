"""Input file handling and spectrum identification.

This is the main agent's first step: given N input files, decide how many
spectra there are and of what kind — without loading the files into any
prompt.  Identification only reads a small head sample of each file.
"""

from __future__ import annotations

import os
import re
from typing import Iterator, Optional

from .models import SpectrumRef

HEAD_BYTES = 4096  # identification never reads more than this

_KIND_BY_NAME = [
    # cosy/hmbc must precede hsqc: correlation matrices share the same
    # x,y,intensity column layout, the name is the only reliable separator.
    ("cosy", ["cosy"]),
    ("hmbc", ["hmbc"]),
    ("hsqc", ["hsqc", "heteronuclear_single_quantum"]),
    ("hnmr", ["hnmr", "1hnmr", "h_nmr", "1h_nmr", "1h", "proton"]),
    ("cnmr", ["cnmr", "13cnmr", "c_nmr", "13c_nmr", "13c"]),
    ("nmr", ["nmr"]),
    ("ir", ["ir", "ftir", "infrared"]),
    ("ms", ["ms", "msms", "ms_ms", "mass", "mz"]),
    ("uv", ["uv", "vis", "uvvis"]),
]

_KIND_BY_COLUMN = [
    # Converted HSQC files have an explicit two-dimensional H/C header.  This
    # must precede the generic ``ppm`` NMR fallback so they are not mistaken
    # for a 1D proton or carbon spectrum.
    ("hsqc", ["h_ppm", "c_ppm", "h-shifts", "c-shifts"]),
    ("ir", ["wavenumber", "cm-1", "cm^-1"]),
    ("ms", ["m/z", "mz"]),
    ("nmr", ["ppm", "chemical_shift", "chemicalshift", "delta"]),
    ("uv", ["wavelength", "nm", "absorbance"]),
]


def _sniff_name(path: str) -> Optional[str]:
    """Kind from whole name tokens of the file stem, then of its directory.

    Keys must match whole "_"-separated tokens: a substring match sent every
    file whose id starts with "ms..." to the MS analyzer
    ("ms" in "msx_001" -> 1H, 13C and HSQC files all became MS)."""
    for part in (os.path.splitext(os.path.basename(path))[0],
                 os.path.basename(os.path.dirname(os.path.abspath(path)))):
        norm = "_" + re.sub(r"[^a-z0-9]+", "_", part.lower()).strip("_") + "_"
        for kind, keys in _KIND_BY_NAME:
            if any(f"_{k}_" in norm for k in keys):
                return kind
    return None


def _sniff_head(head: str) -> Optional[str]:
    lower = head.lower()
    for kind, cols in _KIND_BY_COLUMN:
        if any(c in lower for c in cols):
            return kind
    return None


def _x_range_hint(head: str) -> Optional[str]:
    """Last resort: guess from the numeric range of the first column."""
    xs = []
    for x, _ in iter_points_text(head):
        xs.append(x)
        if len(xs) >= 200:
            break
    if len(xs) < 10:
        return None
    lo, hi = min(xs), max(xs)
    if 1500 <= hi <= 5000 and lo >= 0:
        return "ir"
    if lo < 0:
        # negative chemical shifts only occur in NMR; 1H stays within ~[-2, 15]
        return "hnmr" if hi <= 25 else "cnmr"
    if 0 <= lo <= 15 and hi <= 25:
        return "hnmr"
    if hi <= 250:
        return "cnmr"
    if 30 <= hi:
        return "ms"
    if 150 <= lo and hi <= 900:
        return "uv"
    return None


def identify_file(path: str, sample_id: Optional[str] = None) -> SpectrumRef:
    """Classify one file as a spectrum without reading it fully."""
    if not os.path.isfile(path):
        raise FileNotFoundError(path)
    with open(path, "rb") as fh:
        head = fh.read(HEAD_BYTES).decode("utf-8", errors="replace")
    kind = _sniff_name(path) or _sniff_head(head) or _x_range_hint(head) or "unknown"
    if kind == "nmr":
        # "ppm" header alone cannot distinguish 1H from 13C; the x range can.
        kind = _x_range_hint(head) or "nmr"
    n_lines = None
    if os.path.getsize(path) <= 64 * 1024 * 1024:
        with open(path, "rb") as fh:
            n_lines = sum(1 for _ in fh)
    return SpectrumRef(
        id=os.path.splitext(os.path.basename(path))[0],
        path=os.path.abspath(path),
        kind=kind,
        size_bytes=os.path.getsize(path),
        n_lines=n_lines,
        sample_id=sample_id,
    )


def identify_inputs(paths: list[str]) -> list[SpectrumRef]:
    """Main agent step 1: how many spectra, of which kinds.

    Files in the same directory are assumed to belong to one sample unless
    the caller says otherwise; duplicate ids get suffixed.
    """
    refs = []
    seen: dict[str, int] = {}
    for p in paths:
        ref = identify_file(p)
        if ref.id in seen:
            # same stem from different kind dirs: suffix with kind, not a
            # bare counter, so reports stay readable
            candidate = f"{ref.id}_{ref.kind}"
            if candidate not in seen:
                ref.id = candidate
            else:
                seen[ref.id] += 1
                ref.id = f"{ref.id}_{seen[ref.id]}"
        seen.setdefault(ref.id, 1)
        refs.append(ref)
    return refs


def iter_points_text(text: str) -> Iterator[tuple[float, float]]:
    """Parse (x, y) pairs from a text blob; non-numeric lines are skipped."""
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith(("#", "//")):
            continue
        parts = re.split(r"[,\t;]|\s+", line, maxsplit=2)
        if len(parts) < 2:
            continue
        try:
            yield float(parts[0]), float(parts[1])
        except ValueError:
            continue  # header row or comment


def iter_points(path: str) -> Iterator[tuple[float, float]]:
    """Stream (x, y) pairs from a spectrum file, one line at a time."""
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(("#", "//")):
                continue
            parts = re.split(r"[,\t;]|\s+", line, maxsplit=2)
            if len(parts) < 2:
                continue
            try:
                yield float(parts[0]), float(parts[1])
            except ValueError:
                continue
