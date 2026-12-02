from __future__ import annotations

import json
import os
import re
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np
import pandas as pd
from PIL import Image


def read_csv_flexible(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin1"):
        try:
            return pd.read_csv(path, encoding=enc)
        except UnicodeDecodeError:
            continue
    return pd.read_csv(path)


def find_metadata_row(metadata_csv: str | Path, data_id: str) -> pd.Series:
    df = read_csv_flexible(metadata_csv)
    if "DataID" not in df.columns:
        raise ValueError(f"Metadata file {metadata_csv} has no DataID column")
    q = df[df["DataID"].astype(str).str.strip().eq(str(data_id).strip())]
    if q.empty:
        raise KeyError(f"DataID={data_id!r} not found in {metadata_csv}")
    return q.iloc[0]


def safe_float(v: Any, default=np.nan) -> float:
    try:
        if pd.isna(v):
            return float(default)
        return float(v)
    except Exception:
        return float(default)


def safe_int(v: Any, default: int = 0) -> int:
    try:
        if pd.isna(v):
            return int(default)
        return int(float(v))
    except Exception:
        return int(default)


def physical_section_id(row: pd.Series) -> str:
    core = str(row.get("CoreID", "ALHIC2302")).replace(" ", "").replace("-", "")
    sec = str(row.get("Tube_Section", "unknown")).strip().replace(" ", "_")
    top = safe_float(row.get("TopDepth", np.nan))
    bot = safe_float(row.get("BottomDepth", np.nan))
    if np.isfinite(top) and np.isfinite(bot):
        return f"{core}__{sec}__{top:.3f}-{bot:.3f}m"
    return f"{core}__{sec}__unknown-depth"


def light_method(row: pd.Series) -> str:
    lm = str(row.get("light_mode", "") or "").strip().lower()
    if lm in {"bottom_dominant", "bottom_only", "top_only", "top_plus_bottom", "combined"}:
        return "bottom_dominant" if lm == "bottom_only" else lm
    tl = safe_float(row.get("TopLight", np.nan))
    bl = safe_float(row.get("BottomLight", np.nan))
    if np.isfinite(tl) and np.isfinite(bl):
        if bl >= 50 and tl <= 10:
            return "bottom_dominant"
        if tl >= 50 and bl <= 10:
            return "top_only"
        if tl >= 20 and bl >= 20:
            return "top_plus_bottom"
    return "unknown"


def _candidate_data_dirs(base: Path, row: pd.Series, hsi_root: str | Path | None = None) -> list[Path]:
    """Build candidate HSI data directories from metadata and optional lab HSI root."""
    data_id = str(row.get("DataID", "")).strip()
    data_dir = str(row.get("DataDir", "")).strip()
    dir_name = str(row.get("DirName", "")).strip()
    hsi_scan_dir = str(row.get("hsi_scan_dir", "")).strip()
    roots: list[Path] = []
    if hsi_root:
        roots.append(Path(hsi_root).expanduser())
    env_root = os.environ.get("HSI_ROOT", "").strip()
    if env_root:
        roots.append(Path(env_root).expanduser())
    roots.append(base)

    cands: list[Path] = []
    if hsi_scan_dir:
        # Operational lab metadata may carry the exact resolved scan folder.
        # Treat absolute paths directly; relative paths are interpreted under each root below.
        p = Path(hsi_scan_dir).expanduser()
        cands.append(p)
        if not p.is_absolute():
            for root in roots:
                cands.append(root / p)
    for root in roots:
        if dir_name and data_dir:
            cands.append(root / data_dir / dir_name)
        if dir_name:
            cands.append(root / dir_name)
            cands.append(Path(dir_name).expanduser())
        if data_dir and data_id:
            cands.append(root / data_dir / data_id)
        if data_id:
            cands.append(root / data_id)
            cands.append(root / f"{data_id}")
            cands.append(root / f"{data_id}_capture")
    # Preserve order while de-duplicating.
    out: list[Path] = []
    seen: set[str] = set()
    for c in cands:
        key = str(c)
        if key not in seen:
            seen.add(key); out.append(c)
    return out


def _dir_has_envi_header(p: Path) -> bool:
    if not p.exists():
        return False
    if p.is_file() and p.suffix.lower() == ".hdr":
        return True
    if not p.is_dir():
        return False
    try:
        return any(p.glob("*.hdr")) or any(p.glob("*.HDR")) or any((p / "capture").glob("*.hdr")) or any((p / "capture").glob("*.HDR"))
    except Exception:
        return False


def resolve_data_dir(metadata_csv: str | Path, row: pd.Series, hsi_root: str | Path | None = None) -> Path:
    """Resolve the ENVI scan directory for a metadata row.

    RC3 original metadata usually supplied DataDir + DirName next to the metadata
    CSV.  Operational lab metadata may only supply a DataID while the HSI scans
    live under a separate root such as /data/hsidata/JULY2026CPL.  The optional
    hsi_root argument, or HSI_ROOT environment variable, enables that layout.
    """
    metadata_csv = Path(metadata_csv)
    base = metadata_csv.parent
    data_id = str(row.get("DataID", "")).strip()

    for p in _candidate_data_dirs(base, row, hsi_root=hsi_root):
        if p.is_file() and p.suffix.lower() == ".hdr":
            return p.parent
        if _dir_has_envi_header(p):
            return p

    roots = []
    if hsi_root:
        roots.append(Path(hsi_root).expanduser())
    env_root = os.environ.get("HSI_ROOT", "").strip()
    if env_root:
        roots.append(Path(env_root).expanduser())
    roots.append(base)
    # Last-resort search: look for files/directories containing DataID.
    if data_id:
        for root in roots:
            if not root.exists() or not root.is_dir():
                continue
            patterns = [f"**/{data_id}*.hdr", f"**/*{data_id}*/*.hdr", f"**/{data_id}*/*.hdr"]
            for pat in patterns:
                try:
                    hits = sorted(root.glob(pat))
                except Exception:
                    hits = []
                if hits:
                    return hits[0].parent
            try:
                dirs = [d for d in root.glob(f"**/*{data_id}*") if d.is_dir()]
            except Exception:
                dirs = []
            for d in sorted(dirs):
                if _dir_has_envi_header(d):
                    return d
    raise FileNotFoundError(f"Could not resolve data directory for DataID={row.get('DataID')} from {metadata_csv}; hsi_root={hsi_root or os.environ.get('HSI_ROOT','')}")


def parse_px_dimensions(v: Any) -> Optional[list[int]]:
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    nums = re.findall(r"[-+]?\d+", str(v))
    if len(nums) >= 4:
        return [int(x) for x in nums[:4]]
    return None


def find_envi_header(data_dir: str | Path) -> Path:
    data_dir = Path(data_dir)
    hdrs = list(data_dir.glob("*.hdr")) + list(data_dir.glob("*.HDR"))
    if not hdrs:
        hdrs = list(data_dir.rglob("*.hdr")) + list(data_dir.rglob("*.HDR"))
    if not hdrs:
        raise FileNotFoundError(f"No ENVI .hdr found in {data_dir}")
    # Prefer main cube over white/dark/reference headers.
    def score(p: Path) -> tuple[int, int]:
        name = p.name.lower()
        bad = any(k in name for k in ("white", "dark", "ref", "reference", "wr", "dr"))
        # larger associated file is usually the main cube
        assoc = associated_binary_for_hdr(p)
        size = assoc.stat().st_size if assoc and assoc.exists() else 0
        return (1 if bad else 0, -size)
    return sorted(hdrs, key=score)[0]


def associated_binary_for_hdr(hdr: Path) -> Optional[Path]:
    stem = hdr.with_suffix("")
    candidates = [stem, stem.with_suffix(".raw"), stem.with_suffix(".dat"), stem.with_suffix(".img"), stem.with_suffix(".bil"), stem.with_suffix(".bsq"), stem.with_suffix(".bip")]
    for c in candidates:
        if c.exists() and c.is_file():
            return c
    # fallback: largest non-hdr file in same dir sharing stem prefix
    files = [p for p in hdr.parent.iterdir() if p.is_file() and p.suffix.lower() != ".hdr"]
    if not files:
        return None
    files = sorted(files, key=lambda p: p.stat().st_size, reverse=True)
    return files[0]


def load_envi_cube(data_dir: str | Path) -> Tuple[np.ndarray, np.ndarray, Optional[np.ndarray], Dict[str, Any], Path]:
    """Load ENVI cube as float32 using spectral Python.

    Returns cube, wavelengths_nm, fwhm, metadata, header_path.
    """
    try:
        import spectral
        spectral.settings.envi_support_nonlowercase_params = True
    except Exception as e:
        raise ImportError("bottom_bubbles_v0 requires the spectral Python package for ENVI loading") from e

    hdr = find_envi_header(data_dir)
    img = spectral.open_image(str(hdr))
    cube = np.asarray(img.load(), dtype=np.float32)
    md = dict(getattr(img, "metadata", {}) or {})
    # spectral returns rows, cols, bands for ENVI; if another order slips through, keep as-is and fail later.
    wavelengths = md.get("wavelength") or md.get("wavelengths") or md.get("Wavelength")
    if wavelengths is None:
        wvls = np.arange(cube.shape[-1], dtype=float)
    else:
        wvls = np.array([float(str(x).strip()) for x in wavelengths], dtype=float)
        # ENVI often stores microns; convert to nm if values look < 20.
        if np.nanmedian(wvls) < 20:
            wvls = wvls * 1000.0
    fwhm = md.get("fwhm") or md.get("FWHM")
    if fwhm is not None:
        try:
            fwhm_arr = np.array([float(str(x).strip()) for x in fwhm], dtype=float)
        except Exception:
            fwhm_arr = None
    else:
        fwhm_arr = None
    cube[~np.isfinite(cube)] = np.nan
    return cube, wvls, fwhm_arr, md, hdr


def apply_roi(cube: np.ndarray, roi_rows: Optional[str] = None, roi_cols: Optional[str] = None) -> Tuple[np.ndarray, int, int]:
    def parse_slice(text: Optional[str], n: int) -> tuple[slice, int]:
        if not text:
            return slice(0, n), 0
        a, b = text.split(":", 1)
        start = int(a) if a.strip() else 0
        stop = int(b) if b.strip() else n
        start = max(0, min(n, start))
        stop = max(start, min(n, stop))
        return slice(start, stop), start
    rs, r0 = parse_slice(roi_rows, cube.shape[0])
    cs, c0 = parse_slice(roi_cols, cube.shape[1])
    return cube[rs, cs, :], r0, c0


def robust_rgb(cube: np.ndarray, wavelengths_nm: Optional[np.ndarray] = None, bands: Optional[tuple[int, int, int]] = None) -> np.ndarray:
    if cube.ndim != 3:
        raise ValueError("cube must be 3D")
    n_b = cube.shape[-1]
    if bands is None:
        if wavelengths_nm is not None and len(wavelengths_nm) == n_b and np.nanmax(wavelengths_nm) > 20:
            targets = [650.0, 550.0, 450.0]
            bands = tuple(int(np.nanargmin(np.abs(wavelengths_nm - t))) for t in targets)
        else:
            bands = (int(n_b * 0.75), int(n_b * 0.45), int(n_b * 0.20))
    arrs = []
    for b in bands:
        b = max(0, min(n_b - 1, int(b)))
        x = np.asarray(cube[:, :, b], dtype=float)
        finite = np.isfinite(x)
        if not finite.any():
            arrs.append(np.zeros(x.shape, dtype=np.uint8)); continue
        lo, hi = np.nanpercentile(x[finite], [1, 99.7])
        if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
            lo, hi = np.nanmin(x[finite]), np.nanmax(x[finite])
        y = np.clip((x - lo) / max(hi - lo, 1e-9), 0, 1)
        arrs.append((255 * y).astype(np.uint8))
    return np.dstack(arrs)


def save_rgb(rgb: np.ndarray, path: str | Path) -> None:
    Image.fromarray(rgb.astype(np.uint8)).save(path)


def write_json(path: str | Path, obj: Dict[str, Any]) -> None:
    Path(path).write_text(json.dumps(obj, indent=2, default=str), encoding="utf-8")


def load_envi_references(data_dir: str | Path) -> tuple[np.ndarray | None, np.ndarray | None, Path | None, Path | None]:
    """Load WHITEREF_* and DARKREF_* ENVI cubes from the capture folder if present.

    These are used only for instrument/window QA in the bottom-light fork, not for
    reflectance correction.
    """
    try:
        import spectral
        spectral.settings.envi_support_nonlowercase_params = True
    except Exception as e:
        raise ImportError("spectral Python package is required for ENVI reference loading") from e
    data_dir = Path(data_dir)
    search_dirs = [data_dir, data_dir / "capture"]
    wh_hdr = dk_hdr = None
    for d in search_dirs:
        if not d.exists():
            continue
        wh = sorted(list(d.glob("WHITEREF*.hdr")) + list(d.glob("*WHITE*.hdr")) + list(d.glob("*white*.hdr")))
        dk = sorted(list(d.glob("DARKREF*.hdr")) + list(d.glob("*DARK*.hdr")) + list(d.glob("*dark*.hdr")))
        if wh and wh_hdr is None:
            wh_hdr = wh[0]
        if dk and dk_hdr is None:
            dk_hdr = dk[0]
    w_arr = d_arr = None
    if wh_hdr is not None:
        w_arr = np.asarray(spectral.open_image(str(wh_hdr)).load(), dtype=np.float32)
        w_arr[~np.isfinite(w_arr)] = np.nan
    if dk_hdr is not None:
        d_arr = np.asarray(spectral.open_image(str(dk_hdr)).load(), dtype=np.float32)
        d_arr[~np.isfinite(d_arr)] = np.nan
    return w_arr, d_arr, wh_hdr, dk_hdr
