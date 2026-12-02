#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_bubble_physics_profiles_rc3.py

RC3_gapaware_v4cc physical profile extraction for bottom-bubble ice-core imagery.

Key policies
------------
1. Use audited RC2b/RC2f depth map only.
2. Bubble count density is raw plot-only context, not a narrow-layer detector.
3. Do not smooth across DataID/depth gaps.
4. Invalid or under-supported windows are NaN, not zero, for physical metrics.
5. Carry edge/cut-artifact flags forward.
6. Add physical families:
   V_bubble_volume_proxy
   O_bubble_orientation
   S_bubble_center_spectrum
   S_background_spectrum_proxy

This script is deliberately conservative. It creates:
  - object-level bubble/component table
  - depth-window profile table
  - text summary
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Optional, List, Dict, Any, Tuple

import numpy as np
import pandas as pd


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

def first_existing(df: pd.DataFrame, names: List[str]) -> Optional[str]:
    lower = {str(c).lower(): c for c in df.columns}
    for n in names:
        if n in df.columns:
            return n
        if n.lower() in lower:
            return lower[n.lower()]
    return None


def fnum(x, default=np.nan) -> float:
    try:
        if pd.isna(x):
            return default
        return float(x)
    except Exception:
        return default


def as_bool_series(s: pd.Series) -> pd.Series:
    if s.dtype == bool:
        return s.fillna(False)
    vals = s.astype(str).str.strip().str.lower()
    return vals.isin(["true", "1", "yes", "y", "ok", "valid", "component", "clean"])


def robust_median(x, default=np.nan) -> float:
    v = pd.to_numeric(pd.Series(x), errors="coerce").dropna().to_numpy(dtype=float)
    if v.size == 0:
        return default
    return float(np.nanmedian(v))


def robust_quantile(x, q, default=np.nan) -> float:
    v = pd.to_numeric(pd.Series(x), errors="coerce").dropna().to_numpy(dtype=float)
    if v.size == 0:
        return default
    return float(np.nanquantile(v, q))


def axial_wrap_deg(theta_deg):
    """Wrap axial angles to [-90, 90); directions 180 degrees apart are equal."""
    theta = pd.to_numeric(pd.Series(theta_deg), errors="coerce")
    return ((theta + 90.0) % 180.0) - 90.0


def axial_wrap_scalar_deg(theta_deg: float) -> float:
    if not np.isfinite(theta_deg):
        return np.nan
    return float(((float(theta_deg) + 90.0) % 180.0) - 90.0)


def axial_angle_from_east_clockwise_deg(theta_from_x_deg):
    """Convert image-axis angle to axial degrees clockwise from East.

    The source watershed moment angle is measured from the +column image axis
    (+column = East/right; +row = South/down), so positive rotation is
    clockwise. Output is in [-90, 90): 0 is East-West, +45 slopes down-right,
    -45 slopes up-right, and +/-90 is North-South. Opposite directions are
    equivalent.
    """
    return axial_wrap_deg(theta_from_x_deg)


def axial_angle_from_vertical_deg(theta_from_x_deg):
    """Legacy compatibility angle: axial degrees from vertical."""
    theta_east = axial_angle_from_east_clockwise_deg(theta_from_x_deg)
    return axial_wrap_deg(theta_east - 90.0)


def add_quantiles(rec: Dict[str, Any], prefix: str, values) -> None:
    """Add customer-facing asymmetric distribution summaries."""
    rec[f"{prefix}_p25"] = robust_quantile(values, 0.25)
    rec[f"{prefix}_median"] = robust_quantile(values, 0.50)
    rec[f"{prefix}_p75"] = robust_quantile(values, 0.75)
    rec[f"{prefix}_p90"] = robust_quantile(values, 0.90)


def set_nan_quantiles(rec: Dict[str, Any], prefix: str) -> None:
    for suffix in ("p25", "median", "p75", "p90"):
        rec[f"{prefix}_{suffix}"] = np.nan


def depth_from_row(row_px: float, image_depth_top_m: float, image_depth_bottom_m: float, image_height_px: float) -> float:
    """RC2f-audited mapping: image row 0 -> depth_top; row H -> depth_bottom."""
    return image_depth_top_m + (row_px / image_height_px) * (image_depth_bottom_m - image_depth_top_m)


def parse_data_id_from_shape_file(path: Path, known_data_ids: Optional[List[str]] = None) -> str:
    """Resolve DataID from a shape filename.

    User-facing RC3 filenames may append ``_<Tube_Section>`` after DataID, for
    example ``HSIUM-1293_ALHIC-2502-47_bubble_shapes_center_component.csv``.
    The depth map remains authoritative for the exact DataID.  Match the
    longest known DataID prefix before falling back to legacy parsing.
    """
    name = path.name
    if "_bubble_shapes_center_component.csv" in name:
        stem = name.split("_bubble_shapes_center_component.csv")[0]
    else:
        stem = name.split("_bubble_shapes")[0]

    if known_data_ids:
        matches = [
            str(data_id) for data_id in known_data_ids
            if stem == str(data_id) or stem.startswith(str(data_id) + "_")
        ]
        if matches:
            return max(matches, key=len)

    if "_bottom_" in stem:
        return stem.split("_bottom_")[0]
    return stem


def circular_orientation_stats(theta_deg: pd.Series, weights: Optional[pd.Series] = None) -> Tuple[float, float, int]:
    """Orientation tensor / circular stats on 2θ, angle returned in [-90, 90)."""
    theta = pd.to_numeric(theta_deg, errors="coerce").to_numpy(dtype=float)
    ok = np.isfinite(theta)
    if weights is None:
        w = np.ones_like(theta, dtype=float)
    else:
        w = pd.to_numeric(weights, errors="coerce").fillna(0).to_numpy(dtype=float)
    ok = ok & np.isfinite(w) & (w > 0)
    if ok.sum() == 0:
        return np.nan, np.nan, 0

    th = np.deg2rad(theta[ok])
    ww = w[ok]
    c = np.sum(ww * np.cos(2 * th)) / np.sum(ww)
    s = np.sum(ww * np.sin(2 * th)) / np.sum(ww)
    strength = float(np.sqrt(c * c + s * s))
    ang = float(0.5 * np.rad2deg(np.arctan2(s, c)))
    while ang >= 90:
        ang -= 180
    while ang < -90:
        ang += 180
    return ang, strength, int(ok.sum())


def gaussian_smooth_by_depth(depth: np.ndarray, y: np.ndarray, sigma_m: float, min_points: int = 3) -> np.ndarray:
    """Gaussian smooth within one continuous profile segment only."""
    d = np.asarray(depth, dtype=float)
    yy = np.asarray(y, dtype=float)
    out = np.full_like(yy, np.nan, dtype=float)
    if sigma_m <= 0:
        return yy.copy()

    finite_all = np.isfinite(d) & np.isfinite(yy)
    for i, di in enumerate(d):
        if not np.isfinite(di):
            continue
        ok = finite_all & (np.abs(d - di) <= 3 * sigma_m)
        if ok.sum() < min_points:
            continue
        w = np.exp(-0.5 * ((d[ok] - di) / sigma_m) ** 2)
        out[i] = float(np.sum(w * yy[ok]) / np.sum(w))
    return out


def add_gap_aware_profile_segments(prof: pd.DataFrame, max_gap_m: float) -> pd.DataFrame:
    """Assign profile_segment_id; never smooth/plot across DataID or depth gaps."""
    if prof.empty:
        prof["profile_segment_id"] = pd.Series(dtype=int)
        prof["profile_segment_note"] = pd.Series(dtype=str)
        return prof

    prof = prof.sort_values(["DataID", "depth_center_m"]).copy()
    seg_ids = []
    notes = []
    seg = -1
    prev_id = None
    prev_depth = None

    for _, r in prof.iterrows():
        data_id = str(r.get("DataID", ""))
        depth = fnum(r.get("depth_center_m"))
        new_seg = False
        note = ""

        if prev_id is None or data_id != prev_id:
            new_seg = True
            note = "new_DataID"
        elif not np.isfinite(depth) or not np.isfinite(prev_depth):
            new_seg = True
            note = "nonfinite_depth"
        elif max_gap_m > 0 and abs(depth - prev_depth) > max_gap_m:
            new_seg = True
            note = f"depth_gap_gt_{max_gap_m:g}_m"

        if new_seg:
            seg += 1

        seg_ids.append(seg)
        notes.append(note)
        prev_id = data_id
        prev_depth = depth

    prof["profile_segment_id"] = seg_ids
    prof["profile_segment_note"] = notes
    return prof


def cleanup_short_valid_runs(
    prof: pd.DataFrame,
    cols: List[str],
    min_points: int,
    min_depth_span_m: float,
    max_gap_m: float,
) -> pd.DataFrame:
    """Convert tiny finite line islands to NaN.

    This removes the last visually obvious edge-tail artifacts that survive the
    center-based halo filter. A physical core segment should contribute a
    run of several adjacent depth windows; one- or two-point islands near a
    segment boundary are almost always cut/edge remnants.
    """
    if prof.empty or min_points <= 1 and min_depth_span_m <= 0:
        return prof

    prof = prof.copy()
    prof["rc3_short_run_cleanup_removed_any"] = False

    for col in cols:
        if col not in prof.columns:
            continue
        flag_col = f"{col}__short_run_removed"
        prof[flag_col] = False

        group_col = "profile_segment_id" if "profile_segment_id" in prof.columns else "DataID"
        for _, idx_obj in prof.groupby(group_col, sort=False).groups.items():
            idx = list(idx_obj)
            g = prof.loc[idx].sort_values("depth_center_m")
            gidx = list(g.index)
            x = pd.to_numeric(g["depth_center_m"], errors="coerce").to_numpy(dtype=float)
            y = pd.to_numeric(g[col], errors="coerce").to_numpy(dtype=float)
            valid = np.isfinite(x) & np.isfinite(y)
            vi = np.where(valid)[0]
            if vi.size == 0:
                continue

            runs = []
            cur = [vi[0]]
            prev = vi[0]
            for i in vi[1:]:
                gap = abs(x[i] - x[prev]) if np.isfinite(x[i]) and np.isfinite(x[prev]) else np.inf
                if i == prev + 1 and (max_gap_m <= 0 or gap <= max_gap_m):
                    cur.append(i)
                else:
                    runs.append(cur)
                    cur = [i]
                prev = i
            runs.append(cur)

            for run in runs:
                run_x = x[run]
                span = float(np.nanmax(run_x) - np.nanmin(run_x)) if len(run) > 1 else 0.0
                if len(run) < min_points or span < min_depth_span_m:
                    drop_idx = [gidx[i] for i in run]
                    prof.loc[drop_idx, col] = np.nan
                    prof.loc[drop_idx, flag_col] = True
                    prof.loc[drop_idx, "rc3_short_run_cleanup_removed_any"] = True

    return prof



def find_shape_files(v10_root: Path) -> List[Path]:
    return sorted(v10_root.rglob("*_bubble_shapes_center_component.csv"))


# -----------------------------------------------------------------------------
# Object table
# -----------------------------------------------------------------------------

def build_object_table(args, dm: pd.DataFrame) -> pd.DataFrame:
    dm = dm.copy()
    dm["DataID"] = dm["DataID"].astype(str)
    dm_by_id = dm.set_index("DataID", drop=False)
    known_data_ids = list(dm_by_id.index.astype(str))
    all_objects = []
    shape_files = find_shape_files(args.v10_root)

    for fp in shape_files:
        data_id = parse_data_id_from_shape_file(fp, known_data_ids)
        if data_id not in dm_by_id.index:
            continue

        drow = dm_by_id.loc[data_id]
        if isinstance(drow, pd.DataFrame):
            drow = drow.iloc[0]

        image_h = fnum(drow.get("image_height_px"))
        image_w = fnum(drow.get("image_width_px"))
        depth_top = fnum(drow.get("image_depth_top_m"))
        depth_bottom = fnum(drow.get("image_depth_bottom_m"))
        mapping_source = str(drow.get("mapping_source", ""))

        if not (np.isfinite(image_h) and np.isfinite(depth_top) and np.isfinite(depth_bottom) and image_h > 0):
            print(f"WARNING: bad depth map values for {data_id}; skipped")
            continue

        try:
            sh = pd.read_csv(fp)
        except Exception as e:
            print(f"WARNING: failed to read {fp}: {e}")
            continue

        row_col = first_existing(sh, [
            "component_centroid_row_px", "spot_moment_cy_px", "row_px", "shape_input_row_px"
        ])
        col_col = first_existing(sh, [
            "component_centroid_col_px", "spot_moment_cx_px", "col_px", "shape_input_col_px"
        ])
        if row_col is None:
            print(f"WARNING: no row coordinate in {fp}")
            continue

        sh = sh.copy()
        sh["DataID"] = data_id
        sh["source_shapes_csv"] = str(fp)
        sh["rc3_depth_mapping_source"] = mapping_source
        sh["rc3_image_height_px"] = image_h
        sh["rc3_image_width_px"] = image_w
        sh["rc3_image_depth_top_m"] = depth_top
        sh["rc3_image_depth_bottom_m"] = depth_bottom

        sh["rc3_center_row_px"] = pd.to_numeric(sh[row_col], errors="coerce")
        sh["rc3_center_col_px"] = pd.to_numeric(sh[col_col], errors="coerce") if col_col else np.nan
        sh["rc3_depth_m"] = sh["rc3_center_row_px"].apply(
            lambda y: depth_from_row(float(y), depth_top, depth_bottom, image_h) if np.isfinite(y) else np.nan
        )

        sh["rc3_edge_distance_top_m"] = sh["rc3_depth_m"] - depth_top
        sh["rc3_edge_distance_bottom_m"] = depth_bottom - sh["rc3_depth_m"]
        sh["rc3_edge_distance_m"] = np.minimum(sh["rc3_edge_distance_top_m"], sh["rc3_edge_distance_bottom_m"])
        sh["rc3_segment_edge_flag"] = sh["rc3_edge_distance_m"] < args.edge_margin_m

        if np.isfinite(image_w) and col_col:
            col = sh["rc3_center_col_px"]
            sh["rc3_side_distance_px"] = np.minimum(col, image_w - col)
            sh["rc3_side_edge_flag"] = sh["rc3_side_distance_px"] < args.side_edge_margin_px
        else:
            sh["rc3_side_distance_px"] = np.nan
            sh["rc3_side_edge_flag"] = False

        area_px_col = first_existing(sh, ["component_area_px"])
        area_mm_col = first_existing(sh, ["component_area_mm2"])
        eq_diam_col = first_existing(sh, ["component_eq_diameter_mm"])
        elong_col = first_existing(sh, ["component_elongation", "spot_moment_elongation"])
        orient_col = first_existing(sh, ["component_orientation_deg", "spot_moment_orientation_deg"])
        status_col = first_existing(sh, ["component_status", "component_quality_class"])

        sh["rc3_area_px"] = pd.to_numeric(sh[area_px_col], errors="coerce") if area_px_col else np.nan
        sh["rc3_area_mm2"] = pd.to_numeric(sh[area_mm_col], errors="coerce") if area_mm_col else np.nan

        if sh["rc3_area_mm2"].isna().all() and area_px_col:
            px_mm = args.pixel_size_um / 1000.0
            sh["rc3_area_mm2"] = sh["rc3_area_px"] * px_mm * px_mm

        sh["rc3_volume_proxy_mm3"] = np.where(
            sh["rc3_area_mm2"].notna() & (sh["rc3_area_mm2"] > 0),
            np.power(sh["rc3_area_mm2"], 1.5),
            np.nan,
        )
        sh["rc3_eq_diameter_mm"] = pd.to_numeric(sh[eq_diam_col], errors="coerce") if eq_diam_col else np.nan
        if sh["rc3_eq_diameter_mm"].isna().all():
            sh["rc3_eq_diameter_mm"] = np.where(
                sh["rc3_area_mm2"].notna() & (sh["rc3_area_mm2"] > 0),
                2.0 * np.sqrt(sh["rc3_area_mm2"] / np.pi),
                np.nan,
            )
        # Sphere-equivalent volume is a transparent 3-D proxy derived from the
        # watershed equivalent-circle diameter. It is not measured porosity.
        sh["rc3_sphere_eq_volume_proxy_mm3"] = np.where(
            sh["rc3_eq_diameter_mm"].notna() & (sh["rc3_eq_diameter_mm"] > 0),
            (np.pi / 6.0) * np.power(sh["rc3_eq_diameter_mm"], 3),
            np.nan,
        )
        sh["rc3_elongation"] = pd.to_numeric(sh[elong_col], errors="coerce") if elong_col else np.nan
        sh["rc3_orientation_deg"] = pd.to_numeric(sh[orient_col], errors="coerce") if orient_col else np.nan
        sh["rc3_orientation_deg_from_east_clockwise"] = axial_angle_from_east_clockwise_deg(sh["rc3_orientation_deg"]).to_numpy()
        # Retain the former vertical-reference field only for backward compatibility.
        sh["rc3_orientation_deg_from_vertical"] = axial_angle_from_vertical_deg(sh["rc3_orientation_deg"]).to_numpy()
        sh["rc3_orientation_axis_anisotropy"] = np.where(
            sh["rc3_elongation"].notna() & (sh["rc3_elongation"] > 0),
            np.clip((sh["rc3_elongation"] - 1.0) / (sh["rc3_elongation"] + 1.0), 0.0, 1.0),
            np.nan,
        )
        sh["rc3_orientation_weight"] = sh["rc3_area_px"] * sh["rc3_orientation_axis_anisotropy"]

        if status_col:
            st = sh[status_col].astype(str).str.lower()
            ok_status = (
                st.str.contains("component")
                | st.str.contains("ok")
                | st.str.contains("clean")
                | st.str.contains("valid")
            )
        else:
            ok_status = pd.Series(True, index=sh.index)

        ok_area = sh["rc3_area_px"].notna() & (sh["rc3_area_px"] >= args.min_component_area_px)
        not_depth_edge = ~sh["rc3_segment_edge_flag"].fillna(False).astype(bool)
        not_side_edge = ~sh["rc3_side_edge_flag"].fillna(False).astype(bool)

        sh["rc3_valid_bubble_object"] = ok_status & ok_area
        sh["rc3_valid_for_narrow_physics"] = sh["rc3_valid_bubble_object"] & not_depth_edge & not_side_edge
        sh["rc3_valid_for_orientation"] = (
            sh["rc3_valid_for_narrow_physics"]
            & sh["rc3_orientation_deg"].notna()
            & sh["rc3_elongation"].notna()
            & (sh["rc3_elongation"] >= args.min_orientation_elongation)
        )

        extreme_col = first_existing(sh, ["spot_extreme_score_flag", "saturation_flag", "saturated"])
        if extreme_col:
            sh["rc3_saturation_or_extreme_score_flag"] = sh[extreme_col].astype(str).str.lower().isin(["true", "1", "yes"])
        else:
            sh["rc3_saturation_or_extreme_score_flag"] = False

        all_objects.append(sh)

    if not all_objects:
        return pd.DataFrame()
    return pd.concat(all_objects, ignore_index=True, sort=False)


# -----------------------------------------------------------------------------
# Profile table
# -----------------------------------------------------------------------------

BUBBLE_SPECTRAL_COLS = [
    "spectral_peak_wavelength_nm",
    "spectral_min_wavelength_nm",
    "spectral_centroid_wavelength_nm",
    "spectral_peak_contrast",
    "spectral_min_contrast",
    "spectral_contrast_mean",
    "spectral_contrast_abs_mean",
    "spectral_contrast_std",
    "spectral_integral_abs",
    "spectral_slope",
    "contrast_blue_median_430_550",
    "contrast_red_median_600_750",
    "contrast_nir_median_850_960",
    "contrast_red_minus_blue",
    "contrast_nir_minus_red",
    "red_blue_contrast_ratio",
    "nir_red_contrast_ratio",
    "nir_blue_contrast_ratio",
    "spectral_positive_fraction",
]

BACKGROUND_PROXY_COLS = [
    "background_corr_blue_median_430_550",
    "background_corr_red_median_600_750",
    "background_corr_nir_median_850_960",
    "background_corr_red_blue_ratio",
    "background_corr_nir_red_ratio",
    "background_corr_nir_blue_ratio",
    "background_corr_slope",
]

# Only these compact customer-facing spectral features receive p25/p75/p90
# in addition to the established median. All other spectral features retain
# their existing window median to avoid an unnecessarily wide profile table.
BUBBLE_SPECTRAL_QUANTILE_COLS = [
    "spectral_contrast_abs_mean",
    "spectral_slope",
    "contrast_red_minus_blue",
    "contrast_nir_minus_red",
]
BACKGROUND_PROXY_QUANTILE_COLS: List[str] = []


def make_window_grid(dm: pd.DataFrame, args) -> pd.DataFrame:
    rows = []
    for _, d in dm.iterrows():
        data_id = str(d["DataID"])
        top = fnum(d.get("image_depth_top_m"))
        bottom = fnum(d.get("image_depth_bottom_m"))
        h = fnum(d.get("image_height_px"))
        w = fnum(d.get("image_width_px"))
        if not (np.isfinite(top) and np.isfinite(bottom) and bottom > top):
            continue

        # Absolute full-sample AOI bounds. Detector sidecars are the preferred
        # source; metadata ROI coordinates are a fallback. Leave NaN rather than
        # inventing absolute coordinates when neither is available.
        source_row0 = fnum(d.get("source_row0"))
        source_row1 = fnum(d.get("source_row1"))
        source_col0 = fnum(d.get("source_col0"))
        source_col1 = fnum(d.get("source_col1"))
        if not np.isfinite(source_row0):
            source_row0 = fnum(d.get("roi_row0_original"))
        if not np.isfinite(source_row1):
            source_row1 = fnum(d.get("roi_row1_original"))
        if not np.isfinite(source_col0):
            source_col0 = fnum(d.get("roi_col0_original"))
        if not np.isfinite(source_col1):
            source_col1 = fnum(d.get("roi_col1_original"))

        first_center = math.ceil((top - 0.5 * args.step_m) / args.step_m) * args.step_m
        centers = np.arange(first_center, bottom + args.step_m, args.step_m)
        for c in centers:
            left = c - 0.5 * args.window_m
            right = c + 0.5 * args.window_m
            if right <= top or left >= bottom:
                continue

            clip_left = max(left, top)
            clip_right = min(right, bottom)
            valid_len_m = clip_right - clip_left
            if valid_len_m <= 0:
                continue

            valid_fraction = valid_len_m / args.window_m if args.window_m > 0 else np.nan
            has_support = np.isfinite(valid_fraction) and (valid_fraction >= args.min_window_valid_fraction)
            touches_edge = (clip_left - top < args.edge_margin_m) or (bottom - clip_right < args.edge_margin_m)

            center_distance_to_edge = min(float(c) - top, bottom - float(c))
            center_inside_edge_halo = (
                np.isfinite(center_distance_to_edge)
                and center_distance_to_edge < args.segment_edge_exclusion_m
            )
            core_interior_only = has_support and (not touches_edge) and (not center_inside_edge_halo)

            # Pixel rectangle uses 0-based, half-open bounds. The depth mapping
            # uses the complete vertical AOI extent; horizontal detector insets do
            # not alter depth. The rectangle spans the full core AOI width.
            if np.isfinite(h) and h > 0:
                local_r0_f = (clip_left - top) / (bottom - top) * h
                local_r1_f = (clip_right - top) / (bottom - top) * h
                local_r0 = int(np.clip(math.floor(local_r0_f), 0, int(round(h))))
                local_r1 = int(np.clip(math.ceil(local_r1_f), 0, int(round(h))))
            else:
                local_r0 = local_r1 = None

            abs_ok = (
                local_r0 is not None
                and np.isfinite(source_row0)
                and np.isfinite(source_col0)
                and np.isfinite(source_col1)
            )
            if abs_ok:
                wr0 = int(math.floor(source_row0 + local_r0))
                wr1 = int(math.ceil(source_row0 + local_r1))
                wc0 = int(math.floor(source_col0))
                wc1 = int(math.ceil(source_col1))
                pixel_status = "absolute_full_sample_from_aoi_sidecar_or_metadata"
            else:
                wr0 = wr1 = wc0 = wc1 = np.nan
                pixel_status = "absolute_coordinates_unavailable"

            rows.append({
                "DataID": data_id,
                "depth_center_m": float(c),
                "depth_left_m": float(left),
                "depth_right_m": float(right),
                "depth_left_clipped_m": float(clip_left),
                "depth_right_clipped_m": float(clip_right),
                "window_width_requested_m": float(args.window_m),
                "window_step_m": float(args.step_m),
                "window_valid_length_m": float(valid_len_m),
                "window_valid_fraction": float(valid_fraction),
                "window_has_sufficient_depth_support": bool(has_support),
                "window_touches_segment_edge": bool(touches_edge),
                "window_center_inside_edge_halo": bool(center_inside_edge_halo),
                "rc3_center_distance_to_segment_edge_m": float(center_distance_to_edge),
                "segment_edge_exclusion_m": float(args.segment_edge_exclusion_m),
                "window_is_core_interior": bool(core_interior_only),
                "image_depth_top_m": top,
                "image_depth_bottom_m": bottom,
                "image_height_px": h,
                "image_width_px": w,
                "core_aoi_row_start_px": int(math.floor(source_row0)) if np.isfinite(source_row0) else np.nan,
                "core_aoi_row_end_exclusive_px": int(math.ceil(source_row1)) if np.isfinite(source_row1) else np.nan,
                "core_aoi_col_start_px": int(math.floor(source_col0)) if np.isfinite(source_col0) else np.nan,
                "core_aoi_col_end_exclusive_px": int(math.ceil(source_col1)) if np.isfinite(source_col1) else np.nan,
                "window_row_start_px": wr0,
                "window_row_end_exclusive_px": wr1,
                "window_col_start_px": wc0,
                "window_col_end_exclusive_px": wc1,
                "window_height_px": (wr1 - wr0) if abs_ok else np.nan,
                "window_width_px": (wc1 - wc0) if abs_ok else np.nan,
                "window_center_row_px": 0.5 * (wr0 + wr1 - 1) if abs_ok and wr1 > wr0 else np.nan,
                "window_center_col_px": 0.5 * (wc0 + wc1 - 1) if abs_ok and wc1 > wc0 else np.nan,
                "window_pixel_coordinate_convention": "0-based half-open absolute full-sample image",
                "window_pixel_coordinate_status": pixel_status,
                "window_mapping_source": str(d.get("mapping_source", "")),
            })
    return pd.DataFrame(rows)

def nan_spectral_columns(rec: Dict[str, Any]) -> None:
    for c in BUBBLE_SPECTRAL_COLS:
        rec[f"S_bubble_center_{c}_median"] = np.nan
    for c in BUBBLE_SPECTRAL_QUANTILE_COLS:
        for suffix in ("p25", "p75", "p90"):
            rec[f"S_bubble_center_{c}_{suffix}"] = np.nan
    for c in BACKGROUND_PROXY_COLS:
        rec[f"S_background_proxy_{c}_median"] = np.nan
    for c in BACKGROUND_PROXY_QUANTILE_COLS:
        for suffix in ("p25", "p75", "p90"):
            rec[f"S_background_proxy_{c}_{suffix}"] = np.nan


def build_profiles(obj: pd.DataFrame, dm: pd.DataFrame, args) -> pd.DataFrame:
    grid = make_window_grid(dm, args)
    if grid.empty:
        return grid

    obj_by_id = {k: v.copy() for k, v in obj.groupby("DataID")} if not obj.empty and "DataID" in obj.columns else {}
    rows = []

    for _, wr in grid.iterrows():
        data_id = str(wr["DataID"])
        left = fnum(wr["depth_left_m"])
        right = fnum(wr["depth_right_m"])
        valid_len = fnum(wr["window_valid_length_m"])
        has_support = bool(wr["window_has_sufficient_depth_support"])
        touches_edge = bool(wr.get("window_touches_segment_edge", False))
        center_inside_edge_halo = bool(wr.get("window_center_inside_edge_halo", False))
        core_interior = bool(wr.get("window_is_core_interior", False))
        usable_window = bool(has_support and core_interior)
        image_w = fnum(wr["image_width_px"])
        image_h = fnum(wr["image_height_px"])
        depth_span = fnum(wr["image_depth_bottom_m"]) - fnum(wr["image_depth_top_m"])
        px_per_m = image_h / depth_span if np.isfinite(image_h) and depth_span > 0 else np.nan
        metric_window_height_px = valid_len * px_per_m if np.isfinite(px_per_m) else np.nan
        usable_area_px = image_w * metric_window_height_px if np.isfinite(image_w) and np.isfinite(metric_window_height_px) else np.nan

        sub_all = obj_by_id.get(data_id, pd.DataFrame())
        if sub_all.empty:
            sub = sub_all.copy()
        else:
            sub = sub_all[
                sub_all["rc3_depth_m"].between(left, right, inclusive="left")
                & sub_all["rc3_valid_bubble_object"].fillna(False).astype(bool)
            ].copy()

        if sub.empty:
            sub_safe = sub.copy()
        else:
            sub_safe = sub[sub["rc3_valid_for_narrow_physics"].fillna(False).astype(bool)].copy()

        rec: Dict[str, Any] = dict(wr)

        n_all = int(len(sub))
        n_safe = int(len(sub_safe))
        rec["bubble_count"] = n_all
        rec["bubble_count_edge_safe"] = n_safe

        # Density is plot-only raw context, but edge-touching windows are treated as artifacts and dropped.
        if usable_window and valid_len > 0:
            rec["bubble_count_per_cm_depth_raw"] = n_all / (valid_len * 100.0)
            rec["bubble_count_per_cm_depth_edge_safe_raw"] = n_safe / (valid_len * 100.0)
            # Backward-compatible aliases.
            rec["bubble_count_per_cm_depth"] = rec["bubble_count_per_cm_depth_raw"]
            rec["bubble_count_per_cm_depth_edge_safe"] = rec["bubble_count_per_cm_depth_edge_safe_raw"]
        else:
            rec["bubble_count_per_cm_depth_raw"] = np.nan
            rec["bubble_count_per_cm_depth_edge_safe_raw"] = np.nan
            rec["bubble_count_per_cm_depth"] = np.nan
            rec["bubble_count_per_cm_depth_edge_safe"] = np.nan

        rec["bubble_count_density_is_plot_only"] = True

        # Area fraction: NaN if under-supported or too few edge-safe objects.
        if usable_window and np.isfinite(usable_area_px) and usable_area_px > 0:
            area_all = float(pd.to_numeric(sub["rc3_area_px"], errors="coerce").sum()) if n_all else 0.0
            area_safe = float(pd.to_numeric(sub_safe["rc3_area_px"], errors="coerce").sum()) if n_safe else 0.0
        else:
            area_all = np.nan
            area_safe = np.nan

        rec["bubble_area_px_sum"] = area_all
        rec["bubble_area_px_sum_edge_safe"] = area_safe
        rec["bubble_area_fraction"] = area_all / usable_area_px if usable_window and np.isfinite(area_all) and np.isfinite(usable_area_px) and usable_area_px > 0 else np.nan
        rec["bubble_area_fraction_edge_safe"] = (
            area_safe / usable_area_px
            if usable_window and n_safe >= args.min_area_bubbles and np.isfinite(area_safe) and np.isfinite(usable_area_px) and usable_area_px > 0
            else np.nan
        )

        # Volume proxy: NaN if under-supported or too few edge-safe objects.
        vol_all = float(pd.to_numeric(sub["rc3_volume_proxy_mm3"], errors="coerce").sum()) if usable_window and n_all else np.nan
        if usable_window and n_safe >= args.min_volume_bubbles:
            vol_safe = float(pd.to_numeric(sub_safe["rc3_volume_proxy_mm3"], errors="coerce").sum())
        else:
            vol_safe = np.nan

        rec["bubble_volume_proxy_mm3_sum"] = vol_all
        rec["bubble_volume_proxy_mm3_sum_edge_safe"] = vol_safe
        rec["bubble_volume_proxy_per_cm"] = vol_all / (valid_len * 100.0) if usable_window and valid_len > 0 and np.isfinite(vol_all) else np.nan
        rec["bubble_volume_proxy_per_cm_edge_safe"] = vol_safe / (valid_len * 100.0) if usable_window and valid_len > 0 and np.isfinite(vol_safe) else np.nan

        sphere_all = float(pd.to_numeric(sub["rc3_sphere_eq_volume_proxy_mm3"], errors="coerce").sum()) if usable_window and n_all and "rc3_sphere_eq_volume_proxy_mm3" in sub.columns else np.nan
        sphere_safe = (
            float(pd.to_numeric(sub_safe["rc3_sphere_eq_volume_proxy_mm3"], errors="coerce").sum())
            if usable_window and n_safe >= args.min_volume_bubbles and "rc3_sphere_eq_volume_proxy_mm3" in sub_safe.columns
            else np.nan
        )
        rec["bubble_sphere_eq_volume_mm3_sum"] = sphere_all
        rec["bubble_sphere_eq_volume_mm3_sum_edge_safe"] = sphere_safe
        rec["bubble_sphere_eq_volume_per_cm"] = sphere_all / (valid_len * 100.0) if usable_window and valid_len > 0 and np.isfinite(sphere_all) else np.nan
        rec["bubble_sphere_eq_volume_per_cm_edge_safe"] = sphere_safe / (valid_len * 100.0) if usable_window and valid_len > 0 and np.isfinite(sphere_safe) else np.nan

        # Asymmetric distributions: p25, median, p75, and p90. Measurements
        # come from final watershed/center-component segmentation.
        for col, outname in [
            ("rc3_area_mm2", "bubble_area_mm2"),
            ("rc3_eq_diameter_mm", "bubble_eq_diameter_mm"),
            ("rc3_elongation", "bubble_elongation"),
            ("rc3_volume_proxy_mm3", "bubble_volume_proxy_mm3"),
            ("rc3_sphere_eq_volume_proxy_mm3", "bubble_sphere_eq_volume_mm3"),
        ]:
            if usable_window and not sub_safe.empty and col in sub_safe.columns and n_safe >= args.min_area_bubbles:
                add_quantiles(rec, outname, sub_safe[col])
            else:
                set_nan_quantiles(rec, outname)

        # Orientation family.
        if usable_window and not sub_safe.empty:
            orient_sub = sub_safe[sub_safe["rc3_valid_for_orientation"].fillna(False).astype(bool)].copy()
        else:
            orient_sub = pd.DataFrame()

        ang, strength, n_oriented = circular_orientation_stats(
            orient_sub.get("rc3_orientation_deg_from_east_clockwise", pd.Series(dtype=float)),
            orient_sub.get("rc3_orientation_weight", pd.Series(dtype=float)),
        )
        rec["O_orientation_bubble_count"] = n_oriented
        rec["O_orientation_angle_reference"] = (
            "axial degrees clockwise from East (+column/right); 0=East-West; "
            "+45=SE-NW; -45=NE-SW; +/-90=North-South; range [-90,90)"
        )
        rec["O_orientation_weighting"] = "watershed area x axis anisotropy; elongation threshold applied"
        if usable_window and n_oriented >= args.min_orientation_count:
            rec["O_orientation_dominant_deg"] = ang
            rec["O_orientation_angle_deg_from_east_clockwise"] = ang
            # Backward-compatible vertical-reference alias for older consumers.
            rec["O_orientation_angle_deg_from_vertical"] = axial_wrap_scalar_deg(ang - 90.0)
            rec["O_orientation_strength"] = strength
            rec["O_orientation_family_valid"] = True
        else:
            rec["O_orientation_dominant_deg"] = np.nan
            rec["O_orientation_angle_deg_from_east_clockwise"] = np.nan
            rec["O_orientation_angle_deg_from_vertical"] = np.nan
            rec["O_orientation_strength"] = np.nan
            rec["O_orientation_family_valid"] = False

        # Bubble center spectrum family, from per-component summary columns.
        if usable_window and not sub_safe.empty:
            spec_sub = sub_safe[~sub_safe["rc3_saturation_or_extreme_score_flag"].fillna(False).astype(bool)].copy()
        else:
            spec_sub = pd.DataFrame()

        rec["S_bubble_center_spectrum_bubble_count"] = int(len(spec_sub))
        rec["S_bubble_center_saturation_fraction"] = float(sub_safe["rc3_saturation_or_extreme_score_flag"].mean()) if usable_window and not sub_safe.empty else np.nan
        rec["S_background_spectrum_proxy_source"] = "component_local_background_corr_columns"

        if usable_window and len(spec_sub) >= args.min_spectral_bubbles:
            for c in BUBBLE_SPECTRAL_COLS:
                rec[f"S_bubble_center_{c}_median"] = robust_median(spec_sub[c]) if c in spec_sub.columns else np.nan
            for c in BUBBLE_SPECTRAL_QUANTILE_COLS:
                if c in spec_sub.columns:
                    rec[f"S_bubble_center_{c}_p25"] = robust_quantile(spec_sub[c], 0.25)
                    rec[f"S_bubble_center_{c}_p75"] = robust_quantile(spec_sub[c], 0.75)
                    rec[f"S_bubble_center_{c}_p90"] = robust_quantile(spec_sub[c], 0.90)
                else:
                    for suffix in ("p25", "p75", "p90"):
                        rec[f"S_bubble_center_{c}_{suffix}"] = np.nan
            for c in BACKGROUND_PROXY_COLS:
                rec[f"S_background_proxy_{c}_median"] = robust_median(spec_sub[c]) if c in spec_sub.columns else np.nan
            for c in BACKGROUND_PROXY_QUANTILE_COLS:
                if c in spec_sub.columns:
                    rec[f"S_background_proxy_{c}_p25"] = robust_quantile(spec_sub[c], 0.25)
                    rec[f"S_background_proxy_{c}_p75"] = robust_quantile(spec_sub[c], 0.75)
                    rec[f"S_background_proxy_{c}_p90"] = robust_quantile(spec_sub[c], 0.90)
                else:
                    for suffix in ("p25", "p75", "p90"):
                        rec[f"S_background_proxy_{c}_{suffix}"] = np.nan
        else:
            nan_spectral_columns(rec)

        rec["rc3_window_edge_fraction_objects"] = float(sub["rc3_segment_edge_flag"].mean()) if usable_window and not sub.empty else np.nan
        rec["rc3_profile_valid_for_narrow_layer_tests"] = bool(
            usable_window
            and n_safe >= args.min_window_bubbles
        )
        rec["rc3_window_excluded_edge_touch"] = bool(has_support and touches_edge)
        rec["rc3_window_excluded_edge_halo"] = bool(has_support and center_inside_edge_halo)
        rec["rc3_window_excluded_edge_artifact"] = bool(
            has_support and (touches_edge or center_inside_edge_halo)
        )

        rows.append(rec)

    prof = pd.DataFrame(rows)
    if prof.empty:
        return prof

    # Gap-aware segments first, then optional smooth context within each segment only.
    max_seg_gap = max(args.step_m * 2.5, args.window_m * 1.5)
    prof = add_gap_aware_profile_segments(prof, max_gap_m=max_seg_gap)
    prof = prof.sort_values(["profile_segment_id", "depth_center_m"]).reset_index(drop=True)

    # Remove tiny finite islands left after edge-halo filtering.
    cleanup_cols = [
        "bubble_count_per_cm_depth_raw",
        "bubble_count_per_cm_depth_edge_safe_raw",
        "bubble_count_per_cm_depth",
        "bubble_count_per_cm_depth_edge_safe",
        "bubble_area_fraction",
        "bubble_area_fraction_edge_safe",
        "bubble_volume_proxy_per_cm",
        "bubble_volume_proxy_per_cm_edge_safe",
        "bubble_sphere_eq_volume_per_cm",
        "bubble_sphere_eq_volume_per_cm_edge_safe",
        "O_orientation_strength",
        "O_orientation_dominant_deg",
        "O_orientation_angle_deg_from_east_clockwise",
    ]
    quantile_suffixes = ("_p25", "_median", "_p75", "_p90")
    cleanup_cols += [c for c in prof.columns if c.startswith("S_bubble_center_") and c.endswith(quantile_suffixes)]
    cleanup_cols += [c for c in prof.columns if c.startswith("S_background_proxy_") and c.endswith(quantile_suffixes)]
    prof = cleanup_short_valid_runs(
        prof,
        cleanup_cols,
        min_points=args.min_valid_run_points,
        min_depth_span_m=args.min_valid_run_depth_m,
        max_gap_m=max_seg_gap,
    )

    prof["plot_only_bubble_count_density_smooth_per_cm"] = np.nan
    sigma = args.smooth_m / 2.355 if args.smooth_m > 0 else 0.0
    for seg_id, idx in prof.groupby("profile_segment_id", sort=False).groups.items():
        idx = list(idx)
        prof.loc[idx, "plot_only_bubble_count_density_smooth_per_cm"] = gaussian_smooth_by_depth(
            prof.loc[idx, "depth_center_m"].to_numpy(),
            prof.loc[idx, "bubble_count_per_cm_depth_edge_safe_raw"].to_numpy(),
            sigma_m=sigma,
            min_points=3,
        )
    prof["plot_only_bubble_count_density_smooth_window_m"] = args.smooth_m
    prof["plot_gap_policy"] = "do_not_smooth_or_connect_across_DataID_or_depth_gaps"
    return prof


# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

def valid_count(df: pd.DataFrame, col: str) -> int:
    if col not in df.columns:
        return 0
    return int(pd.to_numeric(df[col], errors="coerce").notna().sum())


def write_summary(path: Path, obj: pd.DataFrame, prof: pd.DataFrame, args):
    lines = []
    lines.append("RC3_gapaware_v4cc bubble physics profiles")
    lines.append("======================================")
    lines.append("")
    lines.append(f"v10_root:        {args.v10_root}")
    lines.append(f"depth_map_csv:   {args.depth_map_csv}")
    lines.append(f"out_object_csv:  {args.out_object_csv}")
    lines.append(f"out_profile_csv: {args.out_profile_csv}")
    lines.append("")
    lines.append("RC3 gap policy:")
    lines.append("  do not smooth or connect across DataID or depth gaps")
    lines.append("")
    lines.append("Density policy:")
    lines.append("  raw density plotted; smoothed density optional only")
    lines.append("  bubble count density is plot-only context, not a narrow-layer detector")
    lines.append("")
    lines.append("NaN policy:")
    lines.append("  invalid / under-supported physical windows are NaN, not zero")
    lines.append("  windows touching the start/end of a core segment are treated as edge artifacts and set to NaN")
    lines.append(f"  additional center-based edge halo exclusion: {args.segment_edge_exclusion_m:g} m")
    lines.append(f"  short valid-run cleanup: min_points={args.min_valid_run_points}, min_depth_span_m={args.min_valid_run_depth_m:g}")
    lines.append("")
    lines.append("Physics families:")
    lines.append("  V_bubble_volume_proxy: relative sum(area_mm2^1.5), not absolute volume")
    lines.append("  customer sphere-equivalent volume proxy: pi/6 * d_eq^3, still not measured porosity")
    lines.append("  size/elongation/volume/spectral distributions: p25, median, p75, p90")
    lines.append("  orientation angle: axial degrees clockwise from East; 0=East-West; +/-90=North-South; strength 0..1")
    lines.append("  window pixels: 0-based half-open absolute full-sample AOI rectangle")
    lines.append("  O_bubble_orientation: circular statistics on 2*theta")
    lines.append("  S_bubble_center_spectrum: existing component spectral summaries, saturation-aware")
    lines.append("  S_background_spectrum_proxy: component local background-correction summaries")
    lines.append("")
    lines.append(f"object rows: {len(obj)}")
    if not obj.empty:
        lines.append("objects by DataID:")
        lines.append(obj["DataID"].value_counts().sort_index().to_string())
        lines.append("")
        for c in ["rc3_valid_bubble_object", "rc3_valid_for_narrow_physics", "rc3_valid_for_orientation"]:
            if c in obj.columns:
                lines.append(f"{c}: {int(obj[c].fillna(False).astype(bool).sum())}")
    lines.append("")
    lines.append(f"profile rows: {len(prof)}")
    if not prof.empty:
        lines.append(f"profile segments: {prof['profile_segment_id'].nunique() if 'profile_segment_id' in prof.columns else 0}")
        lines.append(f"depth range: {prof['depth_center_m'].min():.4f} to {prof['depth_center_m'].max():.4f} m")
        lines.append("")
        lines.append("Valid profile values:")
        for col in [
            "bubble_count_per_cm_depth_edge_safe_raw",
            "bubble_area_fraction_edge_safe",
            "bubble_volume_proxy_per_cm_edge_safe",
            "O_orientation_strength",
            "rc3_window_excluded_edge_artifact",
            "rc3_window_excluded_edge_halo",
            "rc3_short_run_cleanup_removed_any",
            "S_bubble_center_red_blue_contrast_ratio_median",
            "S_background_proxy_background_corr_red_blue_ratio_median",
        ]:
            lines.append(f"  {col}: {valid_count(prof, col)}")
        lines.append("")
        key_cols = [
            "bubble_count_per_cm_depth_edge_safe_raw",
            "bubble_area_fraction_edge_safe",
            "bubble_volume_proxy_per_cm_edge_safe",
            "O_orientation_strength",
            "S_bubble_center_saturation_fraction",
        ]
        present = [c for c in key_cols if c in prof.columns]
        if present:
            lines.append("profile numeric summary:")
            lines.append(prof[present].describe().to_string())
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description="Build RC3_gapaware_v4cc bubble object table and physical profiles.")
    ap.add_argument("--v10-root", type=Path, required=True)
    ap.add_argument("--depth-map-csv", type=Path, required=True)
    ap.add_argument("--out-object-csv", type=Path, required=True)
    ap.add_argument("--out-profile-csv", type=Path, required=True)
    ap.add_argument("--out-summary", type=Path, required=True)

    ap.add_argument("--window-m", type=float, default=0.05)
    ap.add_argument("--step-m", type=float, default=0.0125)
    ap.add_argument("--smooth-m", type=float, default=0.75)
    ap.add_argument("--edge-margin-m", type=float, default=0.05)
    ap.add_argument(
        "--segment-edge-exclusion-m",
        type=float,
        default=0.20,
        help=(
            "Exclude any depth-window whose center lies closer than this distance "
            "to the start/end of a DataID/core-column segment. This removes the "
            "remaining edge-halo tails."
        ),
    )
    ap.add_argument(
        "--min-valid-run-points",
        type=int,
        default=5,
        help="After edge filtering, convert finite runs shorter than this many adjacent windows to NaN.",
    )
    ap.add_argument(
        "--min-valid-run-depth-m",
        type=float,
        default=0.05,
        help="After edge filtering, convert finite runs with smaller depth span to NaN.",
    )
    ap.add_argument("--side-edge-margin-px", type=float, default=8.0)
    ap.add_argument("--pixel-size-um", type=float, default=100.0)

    ap.add_argument("--min-component-area-px", type=float, default=3.0)
    ap.add_argument("--min-window-valid-fraction", type=float, default=0.80)
    ap.add_argument("--min-window-bubbles", type=int, default=20)
    ap.add_argument("--min-area-bubbles", type=int, default=10)
    ap.add_argument("--min-volume-bubbles", type=int, default=10)
    ap.add_argument("--min-orientation-elongation", type=float, default=1.20)
    ap.add_argument("--min-orientation-count", type=int, default=10)
    ap.add_argument("--min-spectral-bubbles", type=int, default=10)
    args = ap.parse_args()

    dm = pd.read_csv(args.depth_map_csv)
    if "DataID" not in dm.columns:
        raise ValueError("depth-map CSV must contain DataID")

    obj = build_object_table(args, dm)
    args.out_object_csv.parent.mkdir(parents=True, exist_ok=True)
    obj.to_csv(args.out_object_csv, index=False)

    prof = build_profiles(obj, dm, args)
    args.out_profile_csv.parent.mkdir(parents=True, exist_ok=True)
    prof.to_csv(args.out_profile_csv, index=False)

    write_summary(args.out_summary, obj, prof, args)

    print(f"Wrote object table:  {args.out_object_csv}")
    print(f"Wrote profile table: {args.out_profile_csv}")
    print(f"Wrote summary:       {args.out_summary}")
    print("")
    print(f"objects:  {len(obj)}")
    print(f"profiles: {len(prof)}")
    if not prof.empty:
        print(f"segments: {prof['profile_segment_id'].nunique() if 'profile_segment_id' in prof.columns else 0}")
        print(f"depth:    {prof['depth_center_m'].min():.3f}–{prof['depth_center_m'].max():.3f} m")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
