#!/usr/bin/env python3
from __future__ import annotations

# RC3 external release path shim: allow direct script execution.
from pathlib import Path as _RC3Path
import sys as _rc3_sys
_rc3_root = _RC3Path(__file__).resolve().parents[1]
if str(_rc3_root) not in _rc3_sys.path:
    _rc3_sys.path.insert(0, str(_rc3_root))


import argparse
from datetime import datetime
from pathlib import Path
import json
import time

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw

from hsi_bubble_detector_rc3.hsi_cube_io_rc3 import (
    find_metadata_row,
    resolve_data_dir,
    load_envi_cube,
    load_envi_references,
    apply_roi,
    robust_rgb,
    save_rgb,
    write_json,
    physical_section_id,
    light_method,
    safe_float,
)
from hsi_bubble_detector_rc3.hsi_bubble_detector_core_rc3 import BottomDetectorConfig, run_bottom_detector, overlay_boundaries
from hsi_bubble_detector_rc3.core_aoi_detector_rc3 import (
    CoreAOIConfig,
    detect_core_aoi_from_cube,
    save_core_aoi_qa,
)


def _mem_mb() -> float:
    try:
        import psutil  # type: ignore
        return float(psutil.Process().memory_info().rss) / (1024.0 ** 2)
    except Exception:
        return float("nan")


def save_roi_rectangle_qa(rgb01: np.ndarray, roi_rows: str | None, roi_cols: str | None, out_png: Path) -> None:
    """Save full-frame QA with a manual/metadata ROI rectangle.

    This complements auto-AOI QA.  It is deliberately simple: it shows exactly
    the ROI that will be cropped before detector processing.
    """
    img = Image.fromarray((255 * np.clip(rgb01, 0, 1)).astype(np.uint8)).convert("RGB")
    dr = ImageDraw.Draw(img)
    try:
        r0, r1 = [int(x) for x in str(roi_rows).split(":", 1)]
        c0, c1 = [int(x) for x in str(roi_cols).split(":", 1)]
        dr.rectangle((c0, r0, c1 - 1, r1 - 1), outline=(255, 0, 0), width=3)
    except Exception:
        pass
    out_png.parent.mkdir(parents=True, exist_ok=True)
    img.save(out_png)


class StepTimer:
    def __init__(self, verbose: bool):
        self.verbose = verbose
        self.t0 = time.perf_counter()
        self.last = self.t0
        self.rows = []

    def log(self, phase: str, detail: str = ""):
        now = time.perf_counter()
        dt = now - self.last
        total = now - self.t0
        self.rows.append({"phase": phase, "sec": dt, "total_sec": total, "detail": detail})
        if self.verbose:
            mem = _mem_mb()
            mem_s = f" | RSS={mem:,.0f} MB" if np.isfinite(mem) else ""
            detail_s = f" | {detail}" if detail else ""
            print(f"[main {time.strftime('%H:%M:%S')}] {phase}: +{dt:.2f}s, total={total:.2f}s{detail_s}{mem_s}", flush=True)
        self.last = now



def parse_px_dimensions(row) -> tuple[str | None, str | None, dict]:
    """Parse PxDimensions as top,bottom,left,right and return roi strings."""
    val = row.get("PxDimensions", None)
    info = {"px_dimensions_raw": None, "parsed": False}
    if val is None or (isinstance(val, float) and pd.isna(val)):
        return None, None, info
    txt = str(val).strip()
    info["px_dimensions_raw"] = txt
    try:
        parts = [int(float(x.strip())) for x in txt.replace(";", ",").split(",") if x.strip()]
        if len(parts) >= 4:
            top, bottom, left, right = parts[:4]
            if bottom > top and right > left:
                info.update({"parsed": True, "top_row": top, "bottom_row": bottom, "left_col": left, "right_col": right})
                return f"{top}:{bottom}", f"{left}:{right}", info
    except Exception as e:
        info["error"] = str(e)
    return None, None, info


def choose_roi_from_args_or_metadata(args, row) -> tuple[str | None, str | None, dict]:
    meta_rows, meta_cols, pxinfo = parse_px_dimensions(row)
    roi_rows = args.roi_rows
    roi_cols = args.roi_cols
    source = "manual" if (roi_rows or roi_cols) else "full_frame"
    if not args.no_metadata_roi and str(getattr(args, "core_aoi_mode", "auto-if-missing")).lower() != "auto":
        if roi_rows is None and meta_rows is not None:
            roi_rows = meta_rows
            source = "metadata_pxdimensions" if source == "full_frame" else source + "+metadata_rows"
        if roi_cols is None and meta_cols is not None:
            roi_cols = meta_cols
            source = "metadata_pxdimensions" if source == "full_frame" else source + "+metadata_cols"
    if source == "metadata_pxdimensions+metadata_cols":
        source = "metadata_pxdimensions"
    info = {"roi_rows": roi_rows, "roi_cols": roi_cols, "roi_source": source, **pxinfo}
    return roi_rows, roi_cols, info


def make_detector_config_from_args(args) -> BottomDetectorConfig:
    return BottomDetectorConfig(
        pixel_size_um=args.pixel_size_um,
        max_bands=args.max_bands,
        det_min_nm=args.det_min_nm,
        det_max_nm=args.det_max_nm,
        spec_min_nm=args.spec_min_nm,
        spec_max_nm=args.spec_max_nm,
        spectral_mode=args.spectral_mode,
        spectral_eps_frac=args.spectral_eps_frac,
        source=args.source,
        wiener_size=args.wiener_size,
        median_size=args.median_size,
        threshold_mad=args.threshold_mad,
        min_distance_px=args.min_distance_px,
        max_spots=args.max_spots,
        edge_margin_px=args.edge_margin_px,
        ignore_left_px=args.ignore_left_px,
        ignore_right_px=args.ignore_right_px,
        ignore_top_px=args.ignore_top_px,
        ignore_bottom_px=args.ignore_bottom_px,
        core_mask_auto=not args.no_core_mask_auto,
        shape_patch_radius_px=args.shape_patch_radius_px,
        depth_bin_cm=args.depth_bin_cm,
        export_review_crops=args.export_review_crops,
    )


def should_run_core_aoi_auto(args, roi_info: dict) -> bool:
    mode = str(getattr(args, "core_aoi_mode", "auto-if-missing")).strip().lower()
    if mode in ("full-frame", "full_frame", "none", "off"):
        return False
    if mode == "metadata":
        return False
    if args.roi_rows or args.roi_cols:
        return False
    if mode == "auto":
        return True
    # auto-if-missing default: use metadata PxDimensions when present; auto otherwise.
    return str(roi_info.get("roi_source", "")) == "full_frame"


def make_core_aoi_config(args) -> CoreAOIConfig:
    return CoreAOIConfig(
        mode=str(args.core_aoi_mode),
        margin_rows_px=int(args.core_aoi_margin_rows),
        margin_cols_px=int(args.core_aoi_margin_cols),
        min_height_frac=float(args.core_aoi_min_height_frac),
        min_width_frac=float(args.core_aoi_min_width_frac),
        max_width_frac=float(args.core_aoi_max_width_frac),
        min_area_frac=float(args.core_aoi_min_area_frac),
        max_area_frac=float(args.core_aoi_max_area_frac),
        smooth_sigma_px=float(args.core_aoi_smooth_sigma),
        texture_enabled=not bool(args.no_core_aoi_texture),
        texture_low_sigma_px=float(args.core_aoi_texture_low_sigma),
        texture_smooth_sigma_px=float(args.core_aoi_texture_smooth_sigma),
        save_qa=not bool(args.no_core_aoi_qa),
    )


def _band_median(arr, n_bands: int):
    if arr is None:
        return None
    a = np.asarray(arr, dtype=np.float32)
    if a.shape[-1] != n_bands:
        for ax, n in enumerate(a.shape):
            if n == n_bands:
                a = np.moveaxis(a, ax, -1)
                break
    if a.shape[-1] != n_bands:
        return None
    return np.nanmedian(a.reshape(-1, n_bands), axis=0).astype(float)


def select_reference_data_dir(metadata_csv: str, science_row, science_data_dir: Path, args) -> tuple[str, Path, str]:
    if args.reference_data_id:
        ref_row = find_metadata_row(metadata_csv, args.reference_data_id)
        return str(ref_row.get("DataID", args.reference_data_id)), resolve_data_dir(metadata_csv, ref_row, hsi_root=getattr(args, "hsi_root", None)), "explicit_reference_data_id"
    if args.reference_select == "current":
        return str(science_row.get("DataID", args.data_id)), science_data_dir, "current_scan_reference"
    if args.reference_select == "same-section-top":
        meta = pd.read_csv(metadata_csv)
        sci_section = str(science_row.get("Tube_Section", ""))
        sci_core = str(science_row.get("CoreID", ""))
        q = meta.copy()
        if "Tube_Section" in q.columns:
            q = q[q["Tube_Section"].astype(str) == sci_section]
        if "CoreID" in q.columns and sci_core:
            q = q[q["CoreID"].astype(str) == sci_core]
        top = pd.to_numeric(q.get("TopLight"), errors="coerce")
        bot = pd.to_numeric(q.get("BottomLight"), errors="coerce")
        exp = pd.to_numeric(q.get("Exposure"), errors="coerce")
        q = q[(top >= args.top_ref_min_toplight) & (bot <= args.top_ref_max_bottomlight)].copy()
        if q.empty:
            return str(science_row.get("DataID", args.data_id)), science_data_dir, "current_scan_reference_fallback"
        q["_exposure_num"] = exp.loc[q.index]
        q = q.sort_values(["_exposure_num", "DataID"], ascending=[False, True])
        ref_row = q.iloc[0].to_dict()
        return str(ref_row.get("DataID", "")), resolve_data_dir(metadata_csv, ref_row, hsi_root=getattr(args, "hsi_root", None)), "same_section_top_light_reference"
    return str(science_row.get("DataID", args.data_id)), science_data_dir, "current_scan_reference"


def build_spectral_calibration(science_data_dir: Path, ref_data_dir: Path, wavelengths_nm: np.ndarray, spec_min_nm: float, spec_max_nm: float, args):
    """Build spectral-shape correction from upper-light white/dark reference.

    This is not reflectance correction. It is a 1-D wavelength response correction used
    for spectral features only.
    """
    n_bands = len(wavelengths_nm)
    info = {"enabled": False, "reason": "disabled"}
    if args.spectral_calibration == "none":
        return None, info
    try:
        # Science dark is used for subtracting the bottom-light science spectrum if present.
        _, sci_dark, _, sci_dark_hdr = load_envi_references(science_data_dir)
        w_ref, d_ref, w_hdr, d_hdr = load_envi_references(ref_data_dir)
    except Exception as e:
        info.update({"reason": "reference_load_failed", "error": str(e)})
        return None, info
    if w_ref is None:
        info.update({"reason": "missing_white_reference"})
        return None, info
    white_med = _band_median(w_ref, n_bands)
    ref_dark_med = _band_median(d_ref, n_bands) if d_ref is not None else np.zeros(n_bands, dtype=float)
    sci_dark_med = _band_median(sci_dark, n_bands) if sci_dark is not None else ref_dark_med
    if white_med is None or ref_dark_med is None or sci_dark_med is None:
        info.update({"reason": "reference_band_count_mismatch"})
        return None, info
    response = white_med - ref_dark_med
    w = np.asarray(wavelengths_nm, dtype=float)
    use = np.isfinite(w) & (w >= spec_min_nm) & (w <= spec_max_nm) & np.isfinite(response) & (response > 0)
    if use.sum() < 3:
        info.update({"reason": "too_few_good_response_bands"})
        return None, info
    # Check saturation in white reference. This is mostly for accidental fully saturated reference cards.
    sat_value = args.saturation_value
    sat_frac = None
    max_white = float(np.nanmax(w_ref)) if np.isfinite(w_ref).any() else np.nan
    if sat_value is None:
        sat_value = 4095.0 if max_white > 1024 else 255.0 if max_white <= 255 else None
    if sat_value is not None:
        sat_frac = float(np.nanmean(np.asarray(w_ref, dtype=float) >= float(sat_value)))
        if sat_frac >= args.max_reference_saturation_frac:
            info.update({
                "enabled": False,
                "reason": "white_reference_saturated",
                "white_reference_saturation_fraction": sat_frac,
                "saturation_value": sat_value,
                "max_white_reference_dn": max_white,
            })
            return None, info
    norm = np.nanmedian(response[use])
    if not np.isfinite(norm) or norm <= 0:
        info.update({"reason": "invalid_response_norm"})
        return None, info
    response_norm = response / norm
    info.update({
        "enabled": True,
        "reason": "ok",
        "mode": args.spectral_calibration,
        "reference_white_header": str(w_hdr) if w_hdr else "",
        "reference_dark_header": str(d_hdr) if d_hdr else "",
        "science_dark_header": str(sci_dark_hdr) if sci_dark_hdr else "",
        "response_norm_median": float(norm),
        "response_min_in_band": float(np.nanmin(response[use])),
        "response_max_in_band": float(np.nanmax(response[use])),
        "max_white_reference_dn": max_white,
        "saturation_value": sat_value,
        "white_reference_saturation_fraction": sat_frac,
    })
    return {"enabled": True, "response_norm": response_norm, "science_dark": sci_dark_med}, info

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Bottom-light raw-HSI microbubble detector v0")
    p.add_argument("data_id")
    p.add_argument("batch_id", nargs="?", default="bottom_v0")
    p.add_argument("--metadata", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--flat-output", action="store_true",
                   help="Write products directly into --output-dir with no legacy bottom_v0/core/timestamp hierarchy.")
    p.add_argument("--product-prefix", default=None,
                   help="Filename prefix for detector products. Default: DataID in flat mode, DataID_bottom_v0 in legacy mode.")
    p.add_argument("--hsi-root", default=None, help="Optional HSI scan root for operational lab metadata. Also accepted from HSI_ROOT env var.")
    p.add_argument("--pixel-size-um", type=float, default=100.0)
    p.add_argument("--roi-rows", default=None)
    p.add_argument("--roi-cols", default=None)
    p.add_argument("--no-metadata-roi", action="store_true", help="Do not use PxDimensions rows/cols automatically when ROI is not provided")
    p.add_argument("--core-aoi-mode", choices=["auto-if-missing", "auto", "metadata", "full-frame"], default="auto-if-missing",
                   help="Core-only AOI policy. auto-if-missing preserves metadata PxDimensions when present and detects core AOI when absent.")
    p.add_argument("--core-aoi-margin-rows", type=int, default=10)
    p.add_argument("--core-aoi-margin-cols", type=int, default=60)
    p.add_argument("--core-aoi-min-height-frac", type=float, default=0.20)
    p.add_argument("--core-aoi-min-width-frac", type=float, default=0.05)
    p.add_argument("--core-aoi-max-width-frac", type=float, default=0.90)
    p.add_argument("--core-aoi-min-area-frac", type=float, default=0.02)
    p.add_argument("--core-aoi-max-area-frac", type=float, default=0.95)
    p.add_argument("--core-aoi-smooth-sigma", type=float, default=2.0)
    p.add_argument("--core-aoi-texture-low-sigma", type=float, default=25.0,
                   help="Gaussian low-pass sigma used to build the high-frequency texture image for auto core AOI")
    p.add_argument("--core-aoi-texture-smooth-sigma", type=float, default=3.0,
                   help="Gaussian smoothing sigma applied to the texture image for auto core AOI")
    p.add_argument("--no-core-aoi-texture", action="store_true",
                   help="Disable texture-based auto core AOI candidate; intensity candidates still run")
    p.add_argument("--allow-core-aoi-full-frame-fallback", action="store_true",
                   help="Diagnostic only: if auto core AOI fails, continue with full frame instead of stopping")
    p.add_argument("--no-core-aoi-qa", action="store_true", help="Do not write the full-frame core-AOI QA image")
    p.add_argument("--max-bands", type=int, default=24)
    p.add_argument("--det-min-nm", type=float, default=430.0, help="left wavelength limit for detector source")
    p.add_argument("--det-max-nm", type=float, default=960.0, help="right wavelength limit for detector source")
    p.add_argument("--spec-min-nm", type=float, default=430.0, help="left wavelength limit for spectral features")
    p.add_argument("--spec-max-nm", type=float, default=960.0, help="right wavelength limit for spectral features")
    p.add_argument("--spectral-mode", choices=["log_ratio", "fractional", "difference"], default="log_ratio", help="local spectral contrast model")
    p.add_argument("--spectral-eps-frac", type=float, default=1e-3)
    p.add_argument("--spectral-calibration", choices=["none", "upper_reference"], default="upper_reference", help="Use upper-light white/dark reference for 1-D spectral-shape correction of spectral features")
    p.add_argument("--reference-select", choices=["current", "same-section-top"], default="same-section-top")
    p.add_argument("--reference-data-id", default=None, help="Explicit DataID to use for white/dark reference, e.g. HSIUM-43")
    p.add_argument("--top-ref-min-toplight", type=float, default=50.0)
    p.add_argument("--top-ref-max-bottomlight", type=float, default=10.0)
    p.add_argument("--saturation-value", type=float, default=None, help="DN saturation value for white reference; default inferred as 4095 or 255")
    p.add_argument("--max-reference-saturation-frac", type=float, default=0.02, help="disable spectral calibration if white reference saturated fraction exceeds this")
    p.add_argument("--source", choices=["broadband", "topk_mean"], default="broadband")
    p.add_argument("--wiener-size", type=int, default=1)
    p.add_argument("--median-size", type=int, default=31)
    p.add_argument("--threshold-mad", type=float, default=0.7)
    p.add_argument("--min-distance-px", type=int, default=1)
    p.add_argument("--max-spots", type=int, default=0,
                   help="Cap local-maxima spots after sorting by residual strength; 0 means no cap/full science run")
    p.add_argument("--edge-margin-px", type=int, default=25)
    p.add_argument("--ignore-left-px", type=int, default=25)
    p.add_argument("--ignore-right-px", type=int, default=10)
    p.add_argument("--ignore-top-px", type=int, default=0)
    p.add_argument("--ignore-bottom-px", type=int, default=20)
    p.add_argument("--no-core-mask-auto", action="store_true")
    p.add_argument("--shape-patch-radius-px", type=int, default=4)
    p.add_argument("--depth-bin-cm", type=float, default=5.0)
    p.add_argument("--export-review-crops", type=int, default=0)
    p.add_argument("--no-qa", action="store_true")
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--progress-every-spots", type=int, default=5000, help="Verbose progress cadence for per-spot measurements")
    return p.parse_args()


def rc4_metadata_geometry(args, row):
    """RC4 exact native half-open crop; audited physical markers set row depth."""
    if not (float(row['TopLight']) > 0 and float(row['BottomLight']) > 0):
        raise ValueError('RC4 requires top+bottom')
    if args.core_aoi_mode != 'metadata' or args.roi_rows or args.roi_cols or args.no_metadata_roi:
        raise ValueError('RC4 requires metadata ROI mode, without overrides')
    rr, cc, info = choose_roi_from_args_or_metadata(args, row)
    if not info.get('parsed') or info.get('roi_source') != 'metadata_pxdimensions':
        raise ValueError('RC4 cannot parse exact metadata ROI')
    bounds = tuple(int(x) for x in (*rr.split(':'), *cc.split(':')))
    r0,r1,c0,c1 = bounds
    y0,y1 = float(row['RC4_physical_y0']),float(row['RC4_physical_y1'])
    d0,d1 = float(row['TopDepth']),float(row['BottomDepth'])
    if not (np.isfinite([y0,y1,d0,d1]).all() and 0 <= y0 <= r0 < r1 <= y1 and d0 < d1 and 0 <= c0 < c1):
        raise ValueError('Invalid RC4 physical geometry')
    scale=(d1-d0)/(y1-y0)
    t,b=d0+(r0-y0)*scale,d0+(r1-y0)*scale
    if not np.allclose([t,b],[float(row['RC4_roi_depth_top_m']),float(row['RC4_roi_depth_bottom_m'])],rtol=0,atol=1e-9):
        raise ValueError('RC4 depth mapping disagrees with audit')
    if should_run_core_aoi_auto(args, info):
        raise ValueError('RC4 refuses automatic AOI')
    info.update(image_depth_top_m=t,image_depth_bottom_m=b,source_row0=r0,source_row1=r1,
                source_col0=c0,source_col1=c1,source_crop_coord_system='metadata_pxdimensions_original_full_rows',
                depth_mapping_source='RC4_physical_markers_crop_compensated',physical_y0=y0,physical_y1=y1,
                depth_scale_m_px=scale)
    return rr,cc,info


def main() -> int:
    args = parse_args()
    timer = StepTimer(args.verbose)
    t0 = timer.t0

    row = find_metadata_row(args.metadata, args.data_id)
    rr4,cc4,geometry4 = rc4_metadata_geometry(args,row)
    lm = light_method(row)
    timer.log("metadata row loaded", f"light_method={lm}")
    if lm != "bottom_dominant":
        print(f"WARNING: DataID={args.data_id} light_method={lm}; detector calibration should be reviewed for this illumination mode", flush=True)

    data_dir = resolve_data_dir(args.metadata, row, hsi_root=args.hsi_root)
    sec_id = physical_section_id(row)
    if args.flat_output:
        outdir = Path(args.output_dir)
        product_prefix = str(args.product_prefix or args.data_id)
    else:
        ts = datetime.now().strftime("%Y-%m-%d_%H%M%S")
        out_base = Path(args.output_dir) / "bottom_v0" / str(row.get("CoreID", "core")).replace(" ", "") / sec_id.split("__")[1]
        outdir = out_base / f"{args.data_id}-{ts}"
        product_prefix = str(args.product_prefix or f"{args.data_id}_bottom_v0")
    outdir.mkdir(parents=True, exist_ok=True)
    timer.log("paths resolved", f"data_dir={data_dir}; output={outdir}")

    if args.verbose:
        print(f"DataID: {args.data_id}", flush=True)
        print(f"Data dir: {data_dir}", flush=True)
        print(f"Output: {outdir}", flush=True)

    # v11: fail closed; the worker creates the strict linear calibrated ROI once.
    import os
    shared = Path(os.environ['RC4_V11_SHARED'])
    contract = json.loads((shared/'contract.json').read_text())
    r0,r1,c0,c1 = [geometry4[k] for k in ('source_row0','source_row1','source_col0','source_col1')]
    if contract['DataID'] != args.data_id or contract['roi'] != [r0,r1,c0,c1]:
        raise ValueError('Calibrated cube identity/geometry mismatch')
    cube = np.load(shared/'calibrated.npy', mmap_mode='r')
    wvls = np.asarray(contract['wavelength_nm'],float)
    if cube.shape != (r1-r0,c1-c0,len(wvls)): raise ValueError('Calibrated cube shape mismatch')
    sat = np.load(shared/'quality.npz')['sat']
    if sat.shape != cube.shape[:2]: raise ValueError('Saturation shape mismatch')
    band_ok = np.asarray(contract['strict_band'],bool)
    # Exclude unavailable bands before legacy band selection; never use preview estimates.
    # The memory-mapped cube retains all 224 bands for downstream spectral statistics.
    cfg = make_detector_config_from_args(args)
    cfg.det_min_nm=430.; cfg.det_max_nm=960.; cfg.spec_min_nm=430.; cfg.spec_max_nm=960.
    selected=np.asarray(contract['detector_band_indices'],int)
    if len(selected)<12 or not band_ok[selected].all(): raise ValueError('Insufficient strict detection support')
    top_depth_m = safe_float(row.get("TopDepth", 0.0),0.0)
    roi_rows, roi_cols, roi_info = rr4,cc4,geometry4
    crop_row0,crop_col0=r0,c0
    roi_info.update({'crop_row0':r0,'crop_col0':c0,'cropped_shape':list(cube.shape)})
    hdr=contract['native_header']
    spectral_calibration=None
    spectral_calibration_info={'enabled':True,'reason':'v11 panel-calibrated linear input; no second correction','contract':str(shared/'contract.json')}
    timer.log('v11 calibrated cube loaded',f'shape={cube.shape}, strict bands={band_ok.sum()}, detection bands={selected.tolist()}')
    bubbles, depth_df, summary, src, resid, valid, center_support = run_bottom_detector(
        cube, wvls, cfg, top_depth_m=top_depth_m, crop_row0=crop_row0,
        verbose=args.verbose, progress_every_spots=args.progress_every_spots,
        spectral_calibration=spectral_calibration,
        detector_band_indices=selected, external_invalid=sat,
        depth_origin_m=geometry4["image_depth_top_m"], depth_scale_m_px=geometry4["depth_scale_m_px"],
    )
    timer.log("detector returned", f"n_spots={len(bubbles):,}, density={summary.get('density_spots_cm2'):.3f}")

    # Save QA from cropped cube.
    if not args.no_qa:
        rgb = robust_rgb(cube, wvls)
        save_rgb(rgb, outdir / f"{product_prefix}_raw_rgb_cropped.png")
        overlay_boundaries(rgb, bubbles, outdir / f"{product_prefix}_boundaries.png", point_radius=1)
        Image.fromarray((255 * np.clip(src, 0, 1)).astype(np.uint8)).save(outdir / f"{product_prefix}_source.png")
        finite = np.isfinite(resid)
        if finite.any():
            lo, hi = np.nanpercentile(resid[finite], [1, 99.7])
            im = np.clip((resid - lo) / max(hi - lo, 1e-9), 0, 1)
            Image.fromarray((255 * im).astype(np.uint8)).save(outdir / f"{product_prefix}_residual.png")
        Image.fromarray((255 * valid.astype(np.uint8))).save(outdir / f"{product_prefix}_valid_mask.png")
        Image.fromarray((255 * center_support.astype(np.uint8))).save(outdir / f"{product_prefix}_center_support.png")
        timer.log("QA images written", "raw_cropped, boundaries, source, residual, valid_mask, center_support")
    else:
        timer.log("QA images skipped", "--no-qa")

    bubbles.to_csv(outdir / f"{product_prefix}_bubbles.csv", index=False)
    depth_df.to_csv(outdir / f"{product_prefix}_depth_summary.csv", index=False)
    timer.log("CSV outputs written", f"bubbles_rows={len(bubbles):,}, depth_rows={len(depth_df):,}")

    total_runtime = time.perf_counter() - t0
    run_info = {
        "script_id": "hsi_microbubble_detector_rc3_lab_flat_v1" if args.flat_output else "bottom_detect_one_v0.8",
        "data_id": args.data_id,
        "batch_id": args.batch_id,
        "metadata_csv": str(args.metadata),
        "data_dir": str(data_dir),
        "hsi_root": str(args.hsi_root or ""),
        "envi_header": str(hdr),
        "output_path": str(outdir),
        "flat_output": bool(args.flat_output),
        "product_prefix": product_prefix,
        "physical_section_id": sec_id,
        "light_method": lm,
        "radiometric_mode": "panel_calibrated_linear_local_contrast",
        "reflectance_correction_used": False,
        "radiometric_contract": contract,
        "spectral_shape_calibration_used": bool(spectral_calibration_info.get("enabled", False)),
        "spectral_calibration_info": spectral_calibration_info,
        "roi_info": roi_info,
        "config": cfg.__dict__,
        "metadata": {k: (None if pd.isna(v) else v) for k, v in row.to_dict().items()},
        "summary": summary,
        "main_timing_profile": timer.rows,
        "total_runtime_sec": total_runtime,
    }
    write_json(outdir / f"{product_prefix}_summary.json", run_info)
    pd.DataFrame(timer.rows).to_csv(outdir / f"{product_prefix}_timing_profile.csv", index=False)
    timer.log("summary JSON/timing written", f"total_runtime={total_runtime:.2f}s")

    print("\nTiming profile:", flush=True)
    for r in timer.rows:
        print(f"  {r['phase']:<28} +{r['sec']:8.2f}s  total={r['total_sec']:8.2f}s  {r.get('detail','')}", flush=True)
    print(f"TOTAL RUN TIME: {total_runtime:.2f}s", flush=True)
    print(f"Detected {len(bubbles)} micro-spots in {args.data_id}", flush=True)
    print(f"Output: {outdir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
