"""Exact text replacement shared by workspace and molecule-spec editors."""


def replace_text(text: str, old: str, new: str, replace_all: bool = False) -> str:
    if not isinstance(old, str) or not old:
        raise ValueError("old_string must be a non-empty string")
    if not isinstance(new, str):
        raise ValueError("new_string must be a string (use an empty string to delete)")
    if not isinstance(replace_all, bool):
        raise ValueError("replace_all must be a boolean")
    count = text.count(old)
    if count == 0:
        raise ValueError("old_string was not found")
    if count > 1 and not replace_all:
        raise ValueError("old_string matched multiple locations; set replace_all=true "
                         "or provide a more specific old_string")
    return text.replace(old, new, -1 if replace_all else 1)
