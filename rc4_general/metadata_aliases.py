"""Explicit source spreadsheet aliases; no scientific values are corrected."""
from math import isfinite

ALIASES = {"Ytop_X": "Ytop_ X", "Ybottom_X": "Ybottom_ X"}

def _present(v):
    return v is not None and str(v).strip() != ""

def _pair(v):
    parts = str(v).strip().strip("()[]").split(",")
    if len(parts) != 2:
        return None
    try:
        result = tuple(float(x.strip()) for x in parts)
    except ValueError:
        return None
    return result if all(isfinite(x) for x in result) else None

def normalize_markers(row):
    result = dict(row)
    for canonical, alias in ALIASES.items():
        a, b = result.get(canonical), result.get(alias)
        if _present(a) and _present(b):
            if str(a).strip() != str(b).strip() and (_pair(a) is None or _pair(a) != _pair(b)):
                raise ValueError(f"Conflicting metadata columns: {canonical} / {alias} for {row.get('DataID', '?')}")
        elif _present(b):
            result[canonical] = b
        # Preserve the raw column in the derived row for auditability.
    return result
