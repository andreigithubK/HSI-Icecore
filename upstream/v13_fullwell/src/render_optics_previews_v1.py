#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from hsi_bubble_detector_rc3.hsi_cube_io_rc3 import (
    load_envi_cube, load_envi_references, resolve_data_dir, apply_roi, parse_px_dimensions,
)
from hsi_bubble_detector_rc3.hsi_bubble_detector_core_rc3 import BottomDetectorConfig
from hsi_bubble_detector_rc3.core_aoi_detector_rc3 import CoreAOIConfig, detect_core_aoi_from_cube
from hsi_bubble_detector_rc3.hsi_preview_v12_2_js10_rc3 import (
    crop_reference_columns,
    rectangular_core_mask,
    synthesize_preview_rgb_with_qa,
    natural_ice_hdr_v12_2,
    save_rgb_png,
    save_rgb16_tiff,
)


def canonical_coreid(value: object) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "", str(value or "")).upper()


def detector_default_aoi(cube: np.ndarray, wavelengths: np.ndarray, row: pd.Series):
    px = parse_px_dimensions(row.get("PxDimensions", None))
    if px is not None and len(px) == 4:
        top, bottom, left, right = [int(x) for x in px]
        return f"{top}:{bottom}", f"{left}:{right}", {"roi_source": "metadata_pxdimensions"}
    det_cfg = BottomDetectorConfig()
    aoi_cfg = CoreAOIConfig(
        mode="auto-if-missing", margin_rows_px=10, margin_cols_px=60,
        min_height_frac=0.20, min_width_frac=0.05, max_width_frac=0.90,
        min_area_frac=0.02, max_area_frac=0.95, smooth_sigma_px=2.0,
        texture_enabled=True, texture_low_sigma_px=25.0, texture_smooth_sigma_px=3.0,
        save_qa=False,
    )
    (rr, cc), _mask, _src, info = detect_core_aoi_from_cube(cube, wavelengths, det_cfg, aoi_cfg)
    if str(info.get("status", "")) != "ok":
        raise RuntimeError(f"RC3 core AOI failed: {info}")
    info = dict(info)
    info["roi_source"] = "core_aoi_auto"
    return rr, cc, info


def log(msg: str, t0: float | None = None) -> None:
    dt = "" if t0 is None else f" | +{time.perf_counter()-t0:.1f}s"
    print(f"[hsi-preview-v12.2 {time.strftime('%H:%M:%S')}] {msg}{dt}", flush=True)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="RC3 v12.2 Jetstream-safe natural-color photographic HDR ice-core preview")
    p.add_argument("--metadata", default=os.environ.get("METADATA_FILE", ""))
    p.add_argument("--hsi-root", default=os.environ.get("HSI_ROOT", ""))
    sel = p.add_mutually_exclusive_group(required=True)
    sel.add_argument("--dataids", help="Comma-separated top+bottom DataIDs")
    sel.add_argument("--coreid", help="Select all top+bottom acquisitions for this physical CoreID")
    p.add_argument("--depth-min", type=float, default=None,
                   help="With --coreid, keep intervals overlapping this minimum depth")
    p.add_argument("--depth-max", type=float, default=None,
                   help="With --coreid, keep intervals overlapping this maximum depth")
    p.add_argument("--outdir", required=True)
    p.add_argument("--workers", type=int, default=10,
                   help="Parallel section workers for rendering; default 10")
    p.add_argument("--dry-run", action="store_true",
                   help="Resolve and print the selection only; do not open HSI cubes")
    p.add_argument("--preferred-selection-csv", default=None,
                   help="Optional preferred-DataID CSV. If omitted, defaults/analysis_dataid_selection.csv is used when present")
    p.add_argument("--selection-depth-tolerance-m", type=float, default=0.02,
                   help="Tolerance for matching preferred-selection interval edges; default 0.02 m")
    p.add_argument("--no-optimal-exposure-selection", action="store_true",
                   help="Diagnostic only: keep exposure repeats instead of selecting one optimal acquisition")
    p.add_argument("--chunk-rows", type=int, default=128)
    p.add_argument("--visible-min-nm", type=float, default=430.0)
    p.add_argument("--visible-max-nm", type=float, default=700.0)
    p.add_argument("--spectral-smooth-sigma-bands", type=float, default=1.0)

    # v12.1 photographic defaults retained unless explicitly changed.
    p.add_argument("--black-percentile", type=float, default=0.02)
    p.add_argument("--white-percentile", type=float, default=99.98)
    p.add_argument("--tone-alpha", type=float, default=3.2)
    p.add_argument("--detail-sigma-px", type=float, default=22.0)
    p.add_argument("--detail-gain", type=float, default=0.075)
    p.add_argument("--chroma-gain", type=float, default=1.06)
    p.add_argument("--cool-shadow-strength", type=float, default=0.055)
    p.add_argument("--cool-mid-strength", type=float, default=0.020)
    p.add_argument("--cool-grade-scale", type=float, default=1.0,
                   help="Scale only the creative cool-ice grade; 0 preserves HSI chroma with no added cool grade")
    p.add_argument("--highlight-desat-start", type=float, default=0.82)
    p.add_argument("--highlight-desat-end", type=float, default=0.995)
    p.add_argument("--shoulder-start", type=float, default=0.72)
    p.add_argument("--shoulder-end", type=float, default=0.995)
    p.add_argument("--shoulder-gamma", type=float, default=0.90)
    p.add_argument("--no-16bit-tiff", action="store_true",
                   help="Skip the true 16-bit RGB TIFF presentation master")
    return p.parse_args()


def _saturation_value_from_roi(cube_roi: np.ndarray) -> float | None:
    h, w, _ = cube_roi.shape
    rs = max(1, h // 256)
    cs = max(1, w // 128)
    sample = np.asarray(cube_roi[::rs, ::cs, :], dtype=np.float32)
    vmax = float(np.nanmax(sample))
    if vmax > 1024.0:
        return 4095.0
    if vmax <= 255.0:
        return 255.0
    return None


def select_rows(df: pd.DataFrame, args: argparse.Namespace) -> pd.DataFrame:
    if "DataID" not in df.columns:
        raise RuntimeError("Metadata has no DataID column")

    if args.dataids:
        wanted = [x.strip() for x in args.dataids.split(",") if x.strip()]
        present = set(df["DataID"].astype(str))
        absent = [x for x in wanted if x not in present]
        if absent:
            raise RuntimeError("DataIDs absent from metadata: " + ", ".join(absent))
        q = df[df["DataID"].astype(str).isin(wanted)].copy()
        q["_order"] = q["DataID"].astype(str).map({d: i for i, d in enumerate(wanted)})
        q = q.sort_values("_order")
        # Explicit DataIDs may be top+bottom or bottom-only in this additive renderer.
        return q

    core_col = "CoreID" if "CoreID" in df.columns else ("CoreDir" if "CoreDir" in df.columns else None)
    if core_col is None:
        raise RuntimeError("Metadata has neither CoreID nor CoreDir")
    target = canonical_coreid(args.coreid)
    q = df[df[core_col].map(canonical_coreid) == target].copy()
    if q.empty:
        examples = sorted(df[core_col].dropna().astype(str).unique())[:10]
        raise RuntimeError(f"No metadata rows for CoreID={args.coreid}; examples={examples}")

    top_light = pd.to_numeric(q.get("TopLight"), errors="coerce")
    bottom_light = pd.to_numeric(q.get("BottomLight"), errors="coerce")
    q = q[(top_light > 0) & (bottom_light > 0)].copy()

    # Core-wide preview selection is for physical, depth-resolved samples only.
    # This excludes daily standards and metadata-only rows with no valid depth.
    top_depth = pd.to_numeric(q.get("TopDepth"), errors="coerce")
    bottom_depth = pd.to_numeric(q.get("BottomDepth"), errors="coerce")
    valid_depth = top_depth.notna() & bottom_depth.notna() & (bottom_depth > top_depth)
    q = q[valid_depth].copy()
    if "is_standard" in q.columns:
        is_standard = pd.to_numeric(q["is_standard"], errors="coerce").fillna(0)
        q = q[is_standard == 0].copy()
    if "valid_depth" in q.columns:
        vd = pd.to_numeric(q["valid_depth"], errors="coerce").fillna(0)
        q = q[vd > 0].copy()
    if "run_status" in q.columns:
        rs = q["run_status"].astype(str).str.lower()
        q = q[~rs.str.contains("missing_hsi_scan_dir|missing.*scan|not_found", regex=True, na=False)].copy()
    # Fresh operational_metadata.csv from prepare_lab_metadata.py carries the
    # resolved HSI directory.  For a full-core Jetstream run, process only rows
    # that are actually present in the current HSI tree.
    if "hsi_scan_dir" in q.columns:
        hsi_dir = q["hsi_scan_dir"].fillna("").astype(str).str.strip()
        q = q[hsi_dir.ne("")].copy()

    top_depth = pd.to_numeric(q.get("TopDepth"), errors="coerce")
    bottom_depth = pd.to_numeric(q.get("BottomDepth"), errors="coerce")
    if args.depth_min is not None:
        q = q[bottom_depth > float(args.depth_min)].copy()
    if args.depth_max is not None:
        q = q[top_depth < float(args.depth_max)].copy()

    sort_cols = [c for c in ("TopDepth", "BottomDepth", "DataID") if c in q.columns]
    if sort_cols:
        q = q.sort_values(sort_cols, kind="stable")
    return q



def _default_preferred_selection_csv() -> Path | None:
    root = Path(__file__).resolve().parent
    p = root / "defaults" / "analysis_dataid_selection.csv"
    if p.is_file():
        return p
    p2 = root / "defaults" / "hsi_preview_preferred_dataid_selection_v12_2_js10.csv"
    return p2 if p2.is_file() else None


def load_preferred_selection(path_arg: str | None, coreid: str | None) -> tuple[pd.DataFrame, Path | None]:
    p = Path(path_arg).expanduser() if path_arg else _default_preferred_selection_csv()
    if p is None or not p.is_file():
        return pd.DataFrame(), p
    d = pd.read_csv(p)
    required = {"CoreID", "light_mode", "interval_left_m", "interval_right_m", "DataID"}
    if not required.issubset(d.columns):
        raise RuntimeError(f"Preferred selection CSV missing columns: {sorted(required - set(d.columns))}")
    if coreid:
        target = canonical_coreid(coreid)
        d = d[d["CoreID"].map(canonical_coreid) == target].copy()
    mode = d["light_mode"].astype(str).str.lower().str.replace("_", " ", regex=False).str.strip()
    mode = mode.replace({"top plus bottom": "top+bottom", "top bottom": "top+bottom"})
    d = d[mode.eq("top+bottom")].copy()
    if "status" in d.columns:
        st = d["status"].astype(str).str.upper()
        d = d[st.isin(["USE", "USE_PROVISIONAL"])].copy()
    d["interval_left_m"] = pd.to_numeric(d["interval_left_m"], errors="coerce")
    d["interval_right_m"] = pd.to_numeric(d["interval_right_m"], errors="coerce")
    d = d[d["interval_left_m"].notna() & d["interval_right_m"].notna()].copy()
    return d, p


def _interval_key_frame(q: pd.DataFrame) -> pd.DataFrame:
    td = pd.to_numeric(q["TopDepth"], errors="coerce").round(6)
    bd = pd.to_numeric(q["BottomDepth"], errors="coerce").round(6)
    return pd.DataFrame({"_top_key": td, "_bottom_key": bd}, index=q.index)


def apply_preferred_exposure_rows(q: pd.DataFrame, preferred: pd.DataFrame, tol: float) -> tuple[pd.DataFrame, list[dict]]:
    out = q.copy()
    out["exposure_selection_source"] = "single_or_pending"
    out["exposure_selection_reason"] = ""
    decisions: list[dict] = []
    if preferred.empty:
        return out, decisions
    keep = pd.Series(True, index=out.index)
    td = pd.to_numeric(out["TopDepth"], errors="coerce")
    bd = pd.to_numeric(out["BottomDepth"], errors="coerce")
    for _, r in preferred.iterrows():
        left = float(r["interval_left_m"]); right = float(r["interval_right_m"]); did = str(r["DataID"])
        match = (td.sub(left).abs() <= float(tol)) & (bd.sub(right).abs() <= float(tol))
        if not match.any():
            continue
        preferred_here = match & out["DataID"].astype(str).eq(did)
        if not preferred_here.any():
            decisions.append({"TopDepth": left, "BottomDepth": right, "selected_DataID": did,
                              "source": "preferred_csv_missing", "reason": str(r.get("reason", ""))})
            continue
        candidate = out.loc[match]
        # A preferred audited DataID resolves the whole repeated interval, even
        # when duplicate acquisitions happen to use the same nominal exposure.
        keep.loc[match & ~preferred_here] = False
        out.loc[preferred_here, "exposure_selection_source"] = "preferred_selection_csv"
        out.loc[preferred_here, "exposure_selection_reason"] = str(r.get("reason", "preferred audited DataID"))
        decisions.append({"TopDepth": left, "BottomDepth": right, "selected_DataID": did,
                          "source": "preferred_selection_csv", "reason": str(r.get("reason", ""))})
    return out.loc[keep].copy(), decisions


def audit_exposure_candidate(meta_path: Path, hsi_root: Path, row: pd.Series, args: argparse.Namespace) -> dict:
    did = str(row["DataID"])
    data_dir = resolve_data_dir(meta_path, row, hsi_root=hsi_root)
    cube, wvls, _fwhm, _md, _hdr = load_envi_cube(data_dir)
    rr, cc, aoi_info = detector_default_aoi(cube, wvls, row)
    cube_roi, source_row0, source_col0 = apply_roi(cube, rr, cc)
    white, dark, _wh, _dh = load_envi_references(data_dir)
    white_cols, dark_cols, ref_mode = crop_reference_columns(
        white, dark, cube.shape[-1], int(source_col0), cube_roi.shape[1]
    )
    core_mask = rectangular_core_mask(cube_roi.shape[:2], aoi_info, int(source_row0), int(source_col0))
    sat_value = _saturation_value_from_roi(cube_roi)
    natural_linear, valid_frac, stability, sat_frac = synthesize_preview_rgb_with_qa(
        cube_roi, wvls, white_cols, dark_cols,
        chunk_rows=args.chunk_rows,
        visible_min_nm=args.visible_min_nm,
        visible_max_nm=args.visible_max_nm,
        spectral_smooth_sigma_bands=args.spectral_smooth_sigma_bands,
        saturation_value=sat_value,
    )
    finite_core = core_mask & np.isfinite(valid_frac) & np.isfinite(stability) & np.isfinite(sat_frac)
    if not finite_core.any():
        raise RuntimeError(f"No finite core QA pixels for exposure audit: {did}")
    y = 0.2126 * natural_linear[..., 0] + 0.7152 * natural_linear[..., 1] + 0.0722 * natural_linear[..., 2]
    yv = y[core_mask & np.isfinite(y)]
    rec = {
        "DataID": did,
        "Exposure": float(pd.to_numeric(pd.Series([row.get("Exposure")]), errors="coerce").iloc[0]),
        "reference_mode": ref_mode,
        "visible_saturation_fraction_mean": float(np.nanmean(sat_frac[finite_core])),
        "visible_saturation_fraction_p95_pixel": float(np.nanpercentile(sat_frac[finite_core], 95.0)),
        "valid_visible_band_fraction_median": float(np.nanmedian(valid_frac[finite_core])),
        "spectral_stability_proxy_median": float(np.nanmedian(stability[finite_core])),
        "corrected_luminance_p95": float(np.nanpercentile(yv, 95.0)) if yv.size else np.nan,
    }
    del cube, cube_roi, white, dark, natural_linear
    return rec


def resolve_optimal_exposure_repeats(q: pd.DataFrame, meta_path: Path, hsi_root: Path,
                                     args: argparse.Namespace, outdir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    if args.no_optimal_exposure_selection or not args.coreid:
        return q.copy(), pd.DataFrame()
    work = q.copy()
    keys = _interval_key_frame(work)
    work["_top_key"] = keys["_top_key"]
    work["_bottom_key"] = keys["_bottom_key"]
    audit_rows: list[dict] = []
    keep_indices: list[int] = []
    for (tk, bk), g in work.groupby(["_top_key", "_bottom_key"], sort=True, dropna=False):
        exps = pd.to_numeric(g.get("Exposure"), errors="coerce")
        if len(g) <= 1:
            keep_indices.extend(g.index.tolist())
            continue
        log(f"exposure audit {float(tk):.3f}-{float(bk):.3f} m candidates={len(g)}")
        cand = []
        for idx, row in g.iterrows():
            rec = audit_exposure_candidate(meta_path, hsi_root, row, args)
            rec.update(TopDepth=float(tk), BottomDepth=float(bk), row_index=int(idx))
            cand.append(rec); audit_rows.append(rec.copy())
            log(
                f"  {rec['DataID']} E{rec['Exposure']:g}: sat_mean={rec['visible_saturation_fraction_mean']:.6g} "
                f"sat_p95={rec['visible_saturation_fraction_p95_pixel']:.6g} "
                f"valid={rec['valid_visible_band_fraction_median']:.3f} "
                f"stability={rec['spectral_stability_proxy_median']:.2f}"
            )
        cdf = pd.DataFrame(cand)
        # Exposure optimum: minimize measured visible clipping first. If clipping
        # is effectively tied, maximize usable spectral coverage and stability;
        # finally prefer the higher exposure for signal utilization.
        sat_min = float(cdf["visible_saturation_fraction_mean"].min())
        sat_tol = max(1e-8, sat_min * 0.10)
        pool = cdf[cdf["visible_saturation_fraction_mean"] <= sat_min + sat_tol].copy()
        pool = pool.sort_values(
            ["visible_saturation_fraction_p95_pixel", "valid_visible_band_fraction_median",
             "spectral_stability_proxy_median", "Exposure", "DataID"],
            ascending=[True, False, False, False, True], kind="stable"
        )
        best = pool.iloc[0]
        best_idx = int(best["row_index"])
        keep_indices.append(best_idx)
        work.loc[best_idx, "exposure_selection_source"] = "on_the_fly_visible_exposure_audit"
        work.loc[best_idx, "exposure_selection_reason"] = (
            "minimum visible science-cube clipping; ties by spectral coverage/stability then higher exposure"
        )
        for r in audit_rows:
            if r.get("TopDepth") == float(tk) and r.get("BottomDepth") == float(bk):
                r["selected"] = (r["DataID"] == str(best["DataID"]))
        log(f"  SELECT {best['DataID']} E{best['Exposure']:g}")
    out = work.loc[sorted(set(keep_indices))].copy()
    out = out.drop(columns=["_top_key", "_bottom_key"], errors="ignore")
    sort_cols = [c for c in ("TopDepth", "BottomDepth", "DataID") if c in out.columns]
    if sort_cols:
        out = out.sort_values(sort_cols, kind="stable")
    audit_df = pd.DataFrame(audit_rows)
    return out, audit_df


def selection_table(q: pd.DataFrame) -> pd.DataFrame:
    cols = [c for c in (
        "DataID", "CoreID", "Tube_Section", "Scan", "DirName", "TopLight", "BottomLight",
        "Exposure", "TopDepth", "BottomDepth", "light_mode", "run_status",
        "exposure_selection_source", "exposure_selection_reason"
    ) if c in q.columns]
    return q[cols].copy()


def print_selection(q: pd.DataFrame, args: argparse.Namespace) -> None:
    print()
    print("=== v12.2 preview selection ===")
    print(f"rows: {len(q)}")
    if args.coreid:
        print(f"CoreID request: {args.coreid} canonical={canonical_coreid(args.coreid)}")
    if len(q) and "TopDepth" in q.columns and "BottomDepth" in q.columns:
        td = pd.to_numeric(q["TopDepth"], errors="coerce")
        bd = pd.to_numeric(q["BottomDepth"], errors="coerce")
        if td.notna().any() and bd.notna().any():
            print(f"depth range: {td.min():.3f}-{bd.max():.3f} m")
        key = pd.DataFrame({"t": td.round(6), "b": bd.round(6)})
        dup = key.duplicated(keep=False)
        print(f"rows in repeated exact depth intervals: {int(dup.sum())}")
        if dup.any():
            print("NOTE: remaining repeated intervals are unresolved in dry-run; the real run audits them and keeps one best acquisition.")
    print()
    for _, r in q.iterrows():
        did = str(r.get("DataID", ""))
        sec = str(r.get("Tube_Section", ""))
        t = pd.to_numeric(pd.Series([r.get("TopDepth")]), errors="coerce").iloc[0]
        b = pd.to_numeric(pd.Series([r.get("BottomDepth")]), errors="coerce").iloc[0]
        exp = r.get("Exposure", "")
        tl = r.get("TopLight", "")
        bl = r.get("BottomLight", "")
        if np.isfinite(t) and np.isfinite(b):
            print(f"{did:12s} {t:8.3f}-{b:8.3f} m  {sec:18s} T{tl}/B{bl} E{exp}")
        else:
            print(f"{did:12s} {sec:18s} T{tl}/B{bl} E{exp}")


def expected_paths(outdir: Path, row: pd.Series, write_tiff: bool) -> tuple[str, Path, Path | None, Path]:
    did = str(row["DataID"])
    section = str(row.get("Tube_Section", "")).strip()
    stem = f"{did}_{section}" if section else did
    png = outdir / f"{stem}_preview_natural_hdr.png"
    tif = outdir / f"{stem}_preview_natural_hdr_16bit.tif" if write_tiff else None
    js = outdir / f"{stem}_preview_natural_hdr.json"
    return stem, png, tif, js


def write_dataframe_exclusive(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing manifest: {path}")
    with path.open("x", encoding="utf-8", newline="") as f:
        df.to_csv(f, index=False)


def write_json_exclusive(obj: dict, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing JSON: {path}")
    with path.open("x", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, default=str)


def output_collision_state(paths: list[Path]) -> tuple[bool, bool, list[str]]:
    present = [p.is_file() for p in paths]
    names = [str(p) for p, exists in zip(paths, present) if exists]
    return all(present), any(present), names


def render_one_preview(
    row_dict: dict,
    args: argparse.Namespace,
    meta: Path,
    root: Path,
    outdir: Path,
    write_tiff: bool,
    ordinal: int,
    total: int,
) -> dict:
    """Render exactly one selected acquisition.

    Workers write only unique per-acquisition PNG/TIFF/JSON products. Selection,
    exposure-audit, summary CSV, and HTML remain single-writer parent products.
    """
    row = pd.Series(row_dict)
    did = str(row["DataID"])
    top = float(pd.to_numeric(pd.Series([row.get("TopLight")]), errors="coerce").iloc[0])
    bot = float(pd.to_numeric(pd.Series([row.get("BottomLight")]), errors="coerce").iloc[0])
    stem, png, tif, js = expected_paths(outdir, row, write_tiff)
    rec = {
        "DataID": did,
        "Tube_Section": str(row.get("Tube_Section", "")),
        "TopDepth": row.get("TopDepth", np.nan),
        "BottomDepth": row.get("BottomDepth", np.nan),
        "png": str(png),
        "tiff16": str(tif) if tif else "",
        "json": str(js),
    }

    if not (np.isfinite(top) and top >= 0 and np.isfinite(bot) and bot > 0):
        rec.update(status="failed", error=f"requires bottom illumination: TopLight={top} BottomLight={bot}", elapsed_s=0.0)
        log(f"[{ordinal}/{total}] FAIL {did}: {rec['error']}")
        return rec

    needed = [png, js] + ([tif] if tif is not None else [])
    all_exist, any_exist, existing_names = output_collision_state(needed)
    if all_exist:
        rec.update(status="skipped_existing", error="", elapsed_s=0.0)
        log(f"[{ordinal}/{total}] SKIP existing complete product {did}")
        return rec
    if any_exist:
        rec.update(
            status="blocked_existing_partial",
            error="refusing to overwrite partial existing product: " + "; ".join(existing_names),
            elapsed_s=0.0,
        )
        log(f"[{ordinal}/{total}] BLOCK existing partial product {did}: {rec['error']}")
        return rec

    t_scan = time.perf_counter()
    cube = cube_roi = white = dark = natural_linear = preview_srgb = preview_linear = None
    try:
        log(f"[{ordinal}/{total}] loading {did} selected lighting T{top:g}/B{bot:g} E{row.get('Exposure','')}")
        data_dir = resolve_data_dir(meta, row, hsi_root=root)
        cube, wvls, _fwhm, _md, _hdr = load_envi_cube(data_dir)
        rr, cc, aoi_info = detector_default_aoi(cube, wvls, row)
        cube_roi, source_row0, source_col0 = apply_roi(cube, rr, cc)
        white, dark, _wh, _dh = load_envi_references(data_dir)
        white_cols, dark_cols, ref_mode = crop_reference_columns(
            white, dark, cube.shape[-1], int(source_col0), cube_roi.shape[1]
        )
        core_mask = rectangular_core_mask(cube_roi.shape[:2], aoi_info, int(source_row0), int(source_col0))
        sat_value = _saturation_value_from_roi(cube_roi)
        log(f"[{ordinal}/{total}] ROI={cube_roi.shape} reference={ref_mode} core={core_mask.mean():.3f} saturation={sat_value}")

        t = time.perf_counter()
        natural_linear, valid_frac, stability, sat_frac = synthesize_preview_rgb_with_qa(
            cube_roi, wvls, white_cols, dark_cols,
            chunk_rows=args.chunk_rows,
            visible_min_nm=args.visible_min_nm,
            visible_max_nm=args.visible_max_nm,
            spectral_smooth_sigma_bands=args.spectral_smooth_sigma_bands,
            saturation_value=sat_value,
        )
        valid_med = float(np.nanmedian(valid_frac[core_mask]))
        stability_med = float(np.nanmedian(stability[core_mask]))
        log(f"[{ordinal}/{total}] corrected HSI broad-band RGB: valid_med={valid_med:.3f} stability_med={stability_med:.2f}", t)

        t = time.perf_counter()
        preview_srgb, preview_linear, render_info = natural_ice_hdr_v12_2(
            natural_linear, core_mask,
            black_percentile=args.black_percentile,
            white_percentile=args.white_percentile,
            tone_alpha=args.tone_alpha,
            detail_sigma_px=args.detail_sigma_px,
            detail_gain=args.detail_gain,
            chroma_gain=args.chroma_gain,
            cool_shadow_strength=args.cool_shadow_strength,
            cool_mid_strength=args.cool_mid_strength,
            highlight_desat_start=args.highlight_desat_start,
            highlight_desat_end=args.highlight_desat_end,
            shoulder_start=args.shoulder_start,
            shoulder_end=args.shoulder_end,
            shoulder_gamma=args.shoulder_gamma,
            cool_grade_scale=args.cool_grade_scale,
        )
        log(
            f"[{ordinal}/{total}] HDR luminance + preserved HSI chroma: "
            f"source_chroma={render_info['source_log_chroma_spread_median']:.5f} "
            f"final_chroma={render_info['final_log_chroma_spread_median']:.5f}", t
        )

        save_rgb_png(preview_srgb, png)
        outputs = [png.name]
        if tif is not None:
            save_rgb16_tiff(preview_srgb, tif)
            outputs.append(tif.name)

        provenance = {
            "version": "v12_2_natural_color_photographic_hdr_parallel",
            "DataID": did,
            "Tube_Section": str(row.get("Tube_Section", "")),
            "CoreID": str(row.get("CoreID", row.get("CoreDir", ""))),
            "TopDepth": row.get("TopDepth", None),
            "BottomDepth": row.get("BottomDepth", None),
            "source": "bottom_only" if top == 0 else "top_plus_bottom",
            "TopLight": top, "BottomLight": bot,
            "parallel_workers_requested": int(args.workers),
            "exposure_selection": {
                "source": str(row.get("exposure_selection_source", "explicit_or_single")),
                "reason": str(row.get("exposure_selection_reason", "")),
                "Exposure": row.get("Exposure", None),
            },
            "color_pipeline": {
                "color_preserved": True,
                "source": "HSI broad-band RGB synthesized from corrected 430-700 nm spectrum",
                "hdr_operation": "luminance tone mapping followed by recombination with HSI-derived chroma",
                "creative_cool_grade_scale": float(args.cool_grade_scale),
            },
            "native_roi_height_px": int(cube_roi.shape[0]),
            "native_roi_width_px": int(cube_roi.shape[1]),
            "reference_mode": ref_mode,
            "visible_min_nm": float(args.visible_min_nm),
            "visible_max_nm": float(args.visible_max_nm),
            "spectral_smooth_sigma_bands": float(args.spectral_smooth_sigma_bands),
            "qa": {
                "valid_visible_band_fraction_median": valid_med,
                "spectral_stability_proxy_median": stability_med,
                "visible_saturation_fraction_median": float(np.nanmedian(sat_frac[core_mask])),
                "visible_saturation_fraction_mean": float(np.nanmean(sat_frac[core_mask])),
                "visible_saturation_fraction_p95_pixel": float(np.nanpercentile(sat_frac[core_mask], 95)),
                "fraction_core_pixels_with_any_visible_band_saturation": float(np.mean(sat_frac[core_mask] > 0)),
            },
            "render": render_info,
        }
        write_json_exclusive(provenance, js)

        elapsed = time.perf_counter() - t_scan
        rec.update(
            status="ok", error="", elapsed_s=elapsed,
            native_width_px=int(cube_roi.shape[1]), native_height_px=int(cube_roi.shape[0]),
            source_chroma_spread=render_info["source_log_chroma_spread_median"],
            final_chroma_spread=render_info["final_log_chroma_spread_median"],
        )
        log(f"[{ordinal}/{total}] wrote {'; '.join(outputs)} native_px={cube_roi.shape[1]}x{cube_roi.shape[0]}", t_scan)
        return rec
    except KeyboardInterrupt:
        raise
    except Exception as e:
        rec.update(status="failed", error=f"{type(e).__name__}: {e}", elapsed_s=time.perf_counter()-t_scan)
        log(f"[{ordinal}/{total}] FAIL {did}: {rec['error']}")
        return rec
    finally:
        del cube, cube_roi, white, dark, natural_linear, preview_srgb, preview_linear


def main() -> int:
    args = parse_args()
    if not args.dataids or args.coreid:
        raise ValueError("This comparison renderer requires explicit --dataids; no core-wide mode")
    if int(args.workers) < 1:
        raise ValueError("--workers must be >= 1")
    t_all = time.perf_counter()
    meta = Path(args.metadata)
    root = Path(args.hsi_root)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    if not meta.is_file():
        raise FileNotFoundError(meta)
    if not root.is_dir():
        raise FileNotFoundError(root)

    df = pd.read_csv(meta)
    q = select_rows(df, args)
    if q.empty:
        raise RuntimeError("Preview selection is empty")

    preferred, preferred_path = load_preferred_selection(args.preferred_selection_csv, args.coreid)
    preferred_decisions = []
    if args.coreid and not args.no_optimal_exposure_selection:
        q, preferred_decisions = apply_preferred_exposure_rows(
            q, preferred, args.selection_depth_tolerance_m
        )
        if preferred_path is not None and preferred_path.is_file():
            log(f"preferred exposure selection: {preferred_path} decisions={len(preferred_decisions)}")

    # Exposure-repeat resolution is intentionally single-writer/serial. It is a
    # one-time selection audit; only the much larger rendering stage is parallel.
    if (not args.dry_run) and args.coreid and (not args.no_optimal_exposure_selection):
        q, exposure_audit = resolve_optimal_exposure_repeats(q, meta, root, args, outdir)
    else:
        exposure_audit = pd.DataFrame()

    print_selection(q, args)
    selection_csv = outdir / "preview_selection_v12_2.csv"
    write_dataframe_exclusive(selection_table(q), selection_csv)
    print(f"Selection CSV: {selection_csv}")
    if not exposure_audit.empty:
        exposure_csv = outdir / "preview_exposure_audit_v12_2.csv"
        write_dataframe_exclusive(exposure_audit, exposure_csv)
        print(f"Exposure audit CSV: {exposure_csv}")
    if args.dry_run:
        print("DRY RUN: no HSI cubes opened")
        return 0

    write_tiff = not args.no_16bit_tiff
    rows = [row.to_dict() for _, row in q.iterrows()]
    total = len(rows)
    workers = min(int(args.workers), max(1, total))
    log(f"render stage: selected={total} workers={workers}")

    summary_rows: list[dict] = []
    if workers == 1:
        for i, row_dict in enumerate(rows, start=1):
            summary_rows.append(render_one_preview(row_dict, args, meta, root, outdir, write_tiff, i, total))
    else:
        with ThreadPoolExecutor(max_workers=workers, thread_name_prefix="hsi-preview") as pool:
            futures = {
                pool.submit(render_one_preview, row_dict, args, meta, root, outdir, write_tiff, i, total): i
                for i, row_dict in enumerate(rows, start=1)
            }
            for fut in as_completed(futures):
                summary_rows.append(fut.result())

    # Sort the manifest by depth regardless of completion order.
    summary_df = pd.DataFrame(summary_rows)
    if not summary_df.empty:
        sort_cols = [c for c in ("TopDepth", "BottomDepth", "DataID") if c in summary_df.columns]
        if sort_cols:
            summary_df = summary_df.sort_values(sort_cols, kind="stable")
    summary = outdir / "preview_run_summary_v12_2.csv"
    write_dataframe_exclusive(summary_df, summary)
    ok = sum(r.get("status") == "ok" for r in summary_rows)
    skipped = sum(r.get("status") == "skipped_existing" for r in summary_rows)
    failed = sum(r.get("status") in {"failed", "blocked_existing_partial"} for r in summary_rows)
    log(f"DONE v12.2 outdir={outdir} selected={len(q)} ok={ok} skipped={skipped} failed={failed} workers={workers}", t_all)
    print(f"Run summary: {summary}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
