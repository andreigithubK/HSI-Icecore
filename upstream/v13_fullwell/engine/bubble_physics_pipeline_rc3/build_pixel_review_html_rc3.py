#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
build_pixel_review_html_rc3.py

RC3 pixel-matched HTML preview, v1b.

Per-section layout:
  external layers | bubble overlay | Telea inpaint | analytics-matched RC3 physics profiles

Key RC3 rules:
  * section depth interval comes from the audited strict depth map;
  * every panel in one composite uses the same ROI pixel-row y-axis;
  * profile x-scales are global across the whole profile CSV, not local per core;
  * external age/anomaly layers are projected to the same pixel-row y-axis;
  * top bubble density parameter uses raw density, not smoothed density;
  * profile lines are split at NaNs and row gaps; nothing is connected through missing data.

Typical run from F:\icecores\statng\hsi_icecores_rc2:

python rc3\build_pixel_review_html_rc3.py ^
  --v10-root F:\icecores\output_bottom_rc2\shape_background_v10g_depthmap_E1E2_final_nonoverlap ^
  --profile-csv F:\icecores\output_bottom_rc3\physics_profiles_E1E2_final_nonoverlap\ALHIC2302_RC3_depth_window_physics_profiles_v4c.csv ^
  --depth-map-csv F:\icecores\output_bottom_rc3\detector_E1E2_final_nonoverlap\ALHIC2302_detector_image_depth_map_RC3_STRICT.csv ^
  --external-layers-csv F:\icecores\ALHIC2302_Ages.csv ^
  --output-html F:\icecores\output_bottom_rc3\physics_profiles_E1E2_final_nonoverlap\ALHIC2302_RC3_preview_PIXELS_v1c.html ^
  --background-kind smooth ^
  --embed-images
"""
from __future__ import annotations

import argparse
import base64
import html
import math
import re
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image


DEFAULT_RC3_PARAMS = [
    "bubble_count_per_cm_depth_edge_safe_raw",
    "bubble_area_fraction_edge_safe",
    "bubble_sphere_eq_volume_per_cm_edge_safe",
    "bubble_eq_diameter_mm_median",
    "bubble_elongation_median",
    "O_orientation_angle_deg_from_east_clockwise",
    "O_orientation_strength",
    "S_bubble_center_red_blue_contrast_ratio_median",
]

ORIENTATION_ANGLE_ALIASES = {
    "O_orientation_angle_deg_from_east_clockwise",
    "O_orientation_dominant_deg",
    "O_orientation_angle_deg_from_vertical",
}

PARAM_LABELS = {
    "bubble_count_per_cm_depth_edge_safe_raw": "bubble\ndensity",
    "bubble_count_per_cm_depth_raw": "bubble\ndensity",
    "bubble_area_fraction_edge_safe": "area\nfraction",
    "bubble_volume_proxy_per_cm_edge_safe": "volume\nproxy",
    "bubble_sphere_eq_volume_per_cm_edge_safe": "volume\nproxy",
    "bubble_eq_diameter_mm_median": "median\ndiameter",
    "bubble_elongation_median": "median\nelongation",
    "O_orientation_strength": "orientation\nstrength",
    "O_orientation_angle_deg_from_east_clockwise": "orientation\nfeather",
    "O_orientation_dominant_deg": "orientation\nfeather",
    "O_orientation_angle_deg_from_vertical": "orientation\nfeather",
    "S_bubble_center_red_blue_contrast_ratio_median": "bubble\nspectral",
    "S_bubble_center_nir_red_contrast_ratio_median": "bubble\nNIR/red",
    "S_bubble_center_spectral_contrast_abs_mean_median": "bubble\ncontrast",
    "S_background_proxy_background_corr_red_blue_ratio_median": "background\nspectral",
}

BACKGROUND_SPECTRAL_COL = "S_background_proxy_background_corr_red_blue_ratio_median"

IMAGE_PATTERNS = {
    "bubbles": [
        "*_bubble_shapes_overlay.png",
        "*bubble_shapes_overlay.png",
        "*_bubble_overlay.png",
    ],
    "background_telea": [
        "*_background_holes_removed_inpainted_telea.png",
        "*background_holes_removed_inpainted_telea.png",
    ],
}


# -----------------------------------------------------------------------------
# CLI
# -----------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="RC3 pixel-matched preview with global physics-profile x-scales.")

    ap.add_argument("--v10-root", type=Path, required=True,
                    help="Root with per-DataID image products, usually RC2/v10g or RC3 background root.")
    ap.add_argument("--profile-csv", type=Path, required=True,
                    help="RC3 depth-window physics profile CSV.")
    ap.add_argument("--depth-map-csv", type=Path, required=True,
                    help="Audited strict RC3 detector-image depth map CSV.")
    ap.add_argument("--external-layers-csv", type=Path,
                    help="ALHIC2302_Ages.csv or converted external layer/anomaly CSV.")
    ap.add_argument("--output-html", type=Path, required=True)
    ap.add_argument("--assets-dir", type=Path)
    ap.add_argument("--embed-images", action="store_true")

    ap.add_argument("--params", nargs="+", default=DEFAULT_RC3_PARAMS,
                    help="RC3 profile columns to plot in this order.")
    ap.add_argument("--show-background-spectral", action="store_true",
                    help=f"Append {BACKGROUND_SPECTRAL_COL} if present.")
    ap.add_argument("--section-name", default="",
                    help="Human-readable Tube_Section label used in headings and asset filenames.")
    ap.add_argument("--elongation-plot-max", type=float, default=2.0,
                    help="Display cap for median elongation; underlying values are unchanged.")
    ap.add_argument("--orientation-feather-length-scale", type=float, default=5.0,
                    help="Multiplier applied to vertical orientation-feather glyph length.")
    ap.add_argument("--background-kind", choices=["smooth"], default="smooth",
                    help=argparse.SUPPRESS)
    ap.add_argument("--section-filter", nargs="*", default=None,
                    help="Optional list of DataID values to include.")
    ap.add_argument("--max-sections", type=int, default=0)
    ap.add_argument("--sort-by", choices=["depth", "DataID"], default="depth")

    ap.add_argument("--x-scale-mode", choices=["full", "robust"], default="full",
                    help="full = global min/max across whole profile CSV; robust = global quantiles.")
    ap.add_argument("--x-quantile-low", type=float, default=0.01)
    ap.add_argument("--x-quantile-high", type=float, default=0.99)
    ap.add_argument("--x-pad-frac", type=float, default=0.06)

    ap.add_argument("--y-unit", choices=["pixel", "meter"], default="pixel",
                    help="pixel: y tick labels are ROI rows. meter: y tick labels are depth; coordinates remain ROI rows.")
    ap.add_argument("--dpi", type=int, default=110)
    ap.add_argument("--display-scale", type=float, default=0.68,
                    help="Composite PNG height as fraction of native ROI-image pixel height.")
    ap.add_argument("--age-track-width-px", type=float, default=125.0)
    ap.add_argument("--image-width-px", type=float, default=330.0,
                    help="Displayed width of bubble/background image panels.")
    ap.add_argument("--plot-panel-width-px", type=float, default=120.0)
    ap.add_argument("--line-width", type=float, default=1.0)
    ap.add_argument("--marker-size", type=float, default=1.5)
    ap.add_argument("--max-profile-gap-rows", type=float, default=80.0,
                    help="Split profile lines when adjacent finite windows are farther apart in displayed pixel rows.")
    ap.add_argument("--display-depth-mode", choices=["valid-profile-range", "full-section"], default="valid-profile-range",
                    help=("valid-profile-range crops each core/background image to the depth interval where selected "
                          "RC3 profile parameters are finite, so the parameter tracks fill the panel height. "
                          "full-section preserves the complete strict depth-map section interval."))
    ap.add_argument("--display-depth-pad-m", type=float, default=0.02,
                    help="Padding added above/below the valid profile depth interval when --display-depth-mode valid-profile-range.")
    ap.add_argument("--include-external-in-display-range", action="store_true", default=True,
                    help="When cropping to valid profile range, expand the display interval to include overlapping external layers.")
    ap.add_argument("--do-not-include-external-in-display-range", dest="include_external_in_display_range", action="store_false",
                    help="Do not expand display crop to include external layers.")

    ap.add_argument("--external-color", default="gray")
    ap.add_argument("--external-alpha", type=float, default=0.22)
    ap.add_argument("--external-line-alpha", type=float, default=0.55)
    ap.add_argument("--external-linewidth", type=float, default=1.1)
    ap.add_argument("--show-external-labels", action="store_true")
    ap.add_argument("--hide-empty-external-track", action="store_true")

    ap.add_argument("--external-left-col")
    ap.add_argument("--external-right-col")
    ap.add_argument("--external-depth-col")
    ap.add_argument("--out-external-debug-csv", type=Path)

    return ap.parse_args()


# -----------------------------------------------------------------------------
# General helpers
# -----------------------------------------------------------------------------

def read_csv_flexible(path: Path) -> pd.DataFrame:
    for kwargs in [
        {"sep": None, "engine": "python"},
        {},
        {"sep": ";"},
        {"sep": "\t"},
        {"sep": ","},
    ]:
        try:
            df = pd.read_csv(path, **kwargs)
            if len(df.columns) > 1:
                return df
        except Exception:
            pass
    return pd.read_csv(path)


def norm_colmap(df: pd.DataFrame) -> Dict[str, str]:
    return {str(c).lower().replace(" ", "_"): c for c in df.columns}


def first_col(df: pd.DataFrame, names: Sequence[str]) -> Optional[str]:
    cmap = norm_colmap(df)
    for n in names:
        if n in df.columns:
            return n
        key = n.lower().replace(" ", "_")
        if key in cmap:
            return cmap[key]
    return None


def first_contains(df: pd.DataFrame, must: Sequence[str], any_of: Sequence[str] = (), reject: Sequence[str] = ()) -> Optional[str]:
    for c in df.columns:
        s = str(c).lower().replace(" ", "_")
        if any(r in s for r in reject):
            continue
        if all(m in s for m in must) and (not any_of or any(a in s for a in any_of)):
            return c
    return None


def numeric(df: pd.DataFrame, col: Optional[str]) -> pd.Series:
    if col is None:
        return pd.Series(np.nan, index=df.index)
    return pd.to_numeric(df[col], errors="coerce")


def safe_float(x, default=np.nan) -> float:
    try:
        if pd.isna(x):
            return default
        return float(x)
    except Exception:
        return default


def slug(s: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s))
    return s.strip("_") or "section"


def html_img(path: Path, embed: bool) -> str:
    if embed:
        data = base64.b64encode(path.read_bytes()).decode("ascii")
        return f"data:image/png;base64,{data}"
    return html.escape(path.name)


# -----------------------------------------------------------------------------
# Depth map and image finding
# -----------------------------------------------------------------------------

def load_depth_map(path: Path) -> pd.DataFrame:
    dm = pd.read_csv(path)
    if "DataID" not in dm.columns:
        raise ValueError("depth map must contain DataID")

    rename = {}
    candidates = {
        "image_depth_top_m": ["image_depth_top_m", "TopDepth", "top_depth_m", "depth_top_m"],
        "image_depth_bottom_m": ["image_depth_bottom_m", "BottomDepth", "bottom_depth_m", "depth_bottom_m"],
        "image_height_px": ["image_height_px", "image_h_px", "height_px", "roi_height_px"],
        "image_width_px": ["image_width_px", "image_w_px", "width_px", "roi_width_px"],
        "mapping_source": ["mapping_source", "rc3_depth_mapping_source"],
    }
    for canonical, names in candidates.items():
        if canonical not in dm.columns:
            c = first_col(dm, names)
            if c:
                rename[c] = canonical
    if rename:
        dm = dm.rename(columns=rename)

    required = ["image_depth_top_m", "image_depth_bottom_m", "image_height_px"]
    for c in required:
        if c not in dm.columns:
            raise ValueError(f"depth map missing required column: {c}")
        dm[c] = pd.to_numeric(dm[c], errors="coerce")

    if "image_width_px" not in dm.columns:
        dm["image_width_px"] = np.nan
    dm["image_width_px"] = pd.to_numeric(dm["image_width_px"], errors="coerce")

    if "mapping_source" not in dm.columns:
        dm["mapping_source"] = ""

    dm["DataID"] = dm["DataID"].astype(str)
    dm = dm.dropna(subset=["image_depth_top_m", "image_depth_bottom_m", "image_height_px"])
    dm = dm[dm["image_depth_bottom_m"] > dm["image_depth_top_m"]].copy()
    dm["mid_depth_m"] = 0.5 * (dm["image_depth_top_m"] + dm["image_depth_bottom_m"])
    return dm


def depth_to_row(depth_m, top_m: float, bottom_m: float, image_h_px: float) -> np.ndarray:
    return (np.asarray(depth_m, dtype=float) - top_m) / (bottom_m - top_m) * image_h_px


def row_to_depth(row_px, top_m: float, bottom_m: float, image_h_px: float) -> np.ndarray:
    return top_m + np.asarray(row_px, dtype=float) / image_h_px * (bottom_m - top_m)


def find_data_dir(root: Path, data_id: str) -> Optional[Path]:
    direct = root / data_id
    if direct.exists() and direct.is_dir():
        return direct

    for pat in [f"{data_id}*_bubble_shapes_overlay.png", f"{data_id}*bubble_shapes_overlay.png"]:
        hits = sorted(root.rglob(pat))
        if hits:
            return hits[0].parent

    hits = [p for p in root.rglob(data_id) if p.is_dir()]
    if hits:
        return hits[0]
    return None


def find_image_file(root: Path, data_id: str, image_kind: str) -> Optional[Path]:
    data_dir = find_data_dir(root, data_id)
    search_roots = []
    if data_dir is not None:
        search_roots.append(data_dir)
    search_roots.append(root)

    for r in search_roots:
        for pat in IMAGE_PATTERNS[image_kind]:
            hits = sorted(r.glob(pat))
            # Prefer exact DataID prefix when available.
            hits2 = [h for h in hits if h.name.startswith(data_id)]
            if hits2:
                return hits2[0]
            if hits:
                return hits[0]

    # Last resort: recursive DataID-specific search.
    for pat in IMAGE_PATTERNS[image_kind]:
        suffix = pat.replace("*", "")
        hits = sorted(root.rglob(f"{data_id}*{suffix}"))
        if hits:
            return hits[0]
    return None


def load_image_array(path: Optional[Path], fallback_h: int, fallback_w: int, label: str) -> Tuple[np.ndarray, str]:
    if path is None or not path.exists():
        arr = np.full((max(1, fallback_h), max(1, fallback_w), 3), 245, dtype=np.uint8)
        return arr, f"missing {label}"
    im = Image.open(path).convert("RGB")
    return np.asarray(im), str(path)


# -----------------------------------------------------------------------------
# External age/anomaly layers
# -----------------------------------------------------------------------------

def score_depth_column(df: pd.DataFrame, col: str, profile_min: float, profile_max: float) -> float:
    vals = pd.to_numeric(df[col], errors="coerce").dropna()
    if vals.empty:
        return -1e9

    s = str(col).lower().replace(" ", "_")
    score = 0.0
    if "depth" in s:
        score += 150
    if s in ["depth", "depth_m"]:
        score += 100
    if any(k in s for k in ["top", "bottom", "start", "end", "mid", "center"]):
        score += 30
    if any(k in s for k in ["age", "year", "_yr", "ka", "date", "time"]):
        score -= 250

    lo = profile_min - 2
    hi = profile_max + 2
    in_range = ((vals >= lo) & (vals <= hi)).mean()
    score += 220 * float(in_range)

    med = float(vals.median())
    if lo <= med <= hi:
        score += 50
    if med > hi + 100:
        score -= 250
    return score


def best_depth_col(df: pd.DataFrame, profile_min: float, profile_max: float, role: str) -> Optional[str]:
    if role == "top":
        c = first_col(df, [
            "left_m", "interval_left_m", "start_m", "start_depth_m", "depth_left_m",
            "top_depth_m", "TopDepth", "topdepth", "depth_top_m", "top_m",
            "StartDepth", "StartDepth_m", "start_depth", "depth_start_m",
        ])
        if c:
            return c
        c = first_contains(df, ["depth"], any_of=["top", "start", "left"], reject=["age", "year", "ka"])
        if c:
            return c
    elif role == "bottom":
        c = first_col(df, [
            "right_m", "interval_right_m", "end_m", "end_depth_m", "depth_right_m",
            "bottom_depth_m", "BottomDepth", "bottomdepth", "depth_bottom_m", "bottom_m",
            "EndDepth", "EndDepth_m", "end_depth", "depth_end_m",
        ])
        if c:
            return c
        c = first_contains(df, ["depth"], any_of=["bottom", "end", "right"], reject=["age", "year", "ka"])
        if c:
            return c
    else:
        c = first_col(df, [
            "depth_m", "Depth_m", "depth", "Depth",
            "depth_center_m", "center_m", "mid_depth_m", "mid_m",
            "MidDepth", "MidDepth_m", "middepth", "median_depth_m",
        ])
        if c:
            return c
        c = first_contains(df, ["depth"], any_of=["mid", "center"], reject=["age", "year", "ka"])
        if c:
            return c

    scored = [(score_depth_column(df, c, profile_min, profile_max), c) for c in df.columns]
    scored = [x for x in scored if x[0] > 50]
    scored.sort(reverse=True)
    return scored[0][1] if scored else None


def make_external_labels(df: pd.DataFrame) -> pd.Series:
    c = first_col(df, ["label", "Label", "name", "Name", "description", "Description"])
    if c:
        return df[c].astype(str)

    label_cols = []
    for names in [
        ["event", "Event"],
        ["marker", "Marker"],
        ["comment", "Comment", "comments", "Comments"],
        ["type", "Type"],
        ["horizon", "Horizon"],
        ["age", "Age", "age_yr_bp", "Age_yr_BP", "age_ka", "Age_ka"],
    ]:
        c = first_col(df, names)
        if c and c not in label_cols:
            label_cols.append(c)

    labels = []
    for i, row in df.iterrows():
        parts = []
        for c in label_cols:
            v = row.get(c)
            if pd.notna(v) and str(v).strip() and str(v).strip().lower() != "nan":
                parts.append(f"{c}={str(v).strip()}")
        labels.append("; ".join(parts) if parts else f"external_{i}")
    return pd.Series(labels, index=df.index)


def load_external_layers(
    path: Optional[Path],
    profile_min: float,
    profile_max: float,
    explicit_left_col: Optional[str] = None,
    explicit_right_col: Optional[str] = None,
    explicit_depth_col: Optional[str] = None,
) -> pd.DataFrame:
    if path is None:
        return pd.DataFrame(columns=["kind", "label", "left_m", "right_m", "depth_m"])

    if not path.exists():
        print(f"WARNING: external-layers CSV not found: {path}")
        return pd.DataFrame(columns=["kind", "label", "left_m", "right_m", "depth_m"])

    raw = read_csv_flexible(path)
    print(f"External layers source: {path}")
    print("External layers source columns:", ", ".join(map(str, raw.columns)))

    if raw.empty:
        return pd.DataFrame(columns=["kind", "label", "left_m", "right_m", "depth_m"])

    left_col = explicit_left_col or best_depth_col(raw, profile_min, profile_max, "top")
    right_col = explicit_right_col or best_depth_col(raw, profile_min, profile_max, "bottom")
    point_col = explicit_depth_col or best_depth_col(raw, profile_min, profile_max, "point")

    left = numeric(raw, left_col)
    right = numeric(raw, right_col)
    point = numeric(raw, point_col)

    out = pd.DataFrame(index=raw.index)
    out["label"] = make_external_labels(raw)
    out["left_m"] = left
    out["right_m"] = right
    out["depth_m"] = point
    out["kind"] = ""

    interval_mask = out["left_m"].notna() & out["right_m"].notna()
    point_mask = out["depth_m"].notna() & ~interval_mask

    out.loc[interval_mask, "kind"] = "interval"
    out.loc[point_mask, "kind"] = "point"

    usable = (
        (out["kind"].eq("interval") & out["left_m"].notna() & out["right_m"].notna())
        |
        (out["kind"].eq("point") & out["depth_m"].notna())
    )
    out = out.loc[usable, ["kind", "label", "left_m", "right_m", "depth_m"]].copy()

    swap = out["kind"].eq("interval") & (out["right_m"] < out["left_m"])
    if swap.any():
        tmp = out.loc[swap, "left_m"].copy()
        out.loc[swap, "left_m"] = out.loc[swap, "right_m"]
        out.loc[swap, "right_m"] = tmp

    print(f"Detected external geometry columns: left={left_col}, right={right_col}, point={point_col}")
    print(f"Loaded external layers: intervals={int(out['kind'].eq('interval').sum())}, points={int(out['kind'].eq('point').sum())}")

    return out


# -----------------------------------------------------------------------------
# X limits and profile plotting
# -----------------------------------------------------------------------------

def choose_params(profile: pd.DataFrame, args: argparse.Namespace) -> List[str]:
    params = list(args.params)
    if args.show_background_spectral and BACKGROUND_SPECTRAL_COL in profile.columns and BACKGROUND_SPECTRAL_COL not in params:
        params.append(BACKGROUND_SPECTRAL_COL)

    # Keep requested missing params as placeholders, but print warning.
    for p in params:
        if p not in profile.columns:
            print(f"WARNING: requested profile parameter missing: {p}")
    return params


def compute_global_xlim(profile: pd.DataFrame, params: Sequence[str], args: argparse.Namespace) -> Dict[str, Tuple[float, float]]:
    xlims = {}
    for p in params:
        if p == "O_orientation_strength":
            xlims[p] = (0.0, 1.0)
            continue
        if p in ORIENTATION_ANGLE_ALIASES:
            xlims[p] = (-1.0, 1.0)
            continue
        if p == "bubble_elongation_median":
            xlims[p] = (1.0, float(args.elongation_plot_max))
            continue
        if p not in profile.columns:
            xlims[p] = (0.0, 1.0)
            continue

        vals = pd.to_numeric(profile[p], errors="coerce").replace([np.inf, -np.inf], np.nan).dropna()
        if vals.empty:
            xlims[p] = (0.0, 1.0)
            continue

        if args.x_scale_mode == "robust" and len(vals) > 8:
            lo = float(vals.quantile(args.x_quantile_low))
            hi = float(vals.quantile(args.x_quantile_high))
        else:
            lo = float(vals.min())
            hi = float(vals.max())

        if not np.isfinite(lo) or not np.isfinite(hi):
            lo, hi = 0.0, 1.0
        if hi == lo:
            pad = max(abs(hi) * 0.1, 1e-6)
            lo -= pad
            hi += pad
        else:
            pad = (hi - lo) * args.x_pad_frac
            lo -= pad
            hi += pad

        # Area fraction should not go below 0 visually.
        if "fraction" in p and lo < 0:
            lo = 0.0
        xlims[p] = (lo, hi)
    return xlims


def finite_runs_by_row(y: np.ndarray, x: np.ndarray, max_gap_rows: float) -> List[np.ndarray]:
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    ok = np.isfinite(y) & np.isfinite(x)
    idx = np.where(ok)[0]
    if idx.size == 0:
        return []
    runs = []
    cur = [idx[0]]
    prev = idx[0]
    for i in idx[1:]:
        gap = abs(y[i] - y[prev]) if np.isfinite(y[i]) and np.isfinite(y[prev]) else np.inf
        if i == prev + 1 and (max_gap_rows <= 0 or gap <= max_gap_rows):
            cur.append(i)
        else:
            runs.append(np.asarray(cur, dtype=int))
            cur = [i]
        prev = i
    runs.append(np.asarray(cur, dtype=int))
    return runs


def plot_param_track(ax, section_prof: pd.DataFrame, param: str, top_m: float, bottom_m: float, h_px: float,
                     xlim: Tuple[float, float], args: argparse.Namespace):
    ax.set_ylim(h_px, 0)
    ax.set_xlim(*xlim)
    ax.grid(True, axis="x", color="0.85", lw=0.5)
    ax.grid(True, axis="y", color="0.92", lw=0.35)
    ax.axvline(0, color="0.72", lw=0.6, ls=":")

    label = PARAM_LABELS.get(param, param)
    ax.set_title(label, fontsize=7, pad=2)

    if param not in section_prof.columns or section_prof.empty:
        ax.text(0.5, 0.5, "missing", ha="center", va="center", fontsize=7, transform=ax.transAxes)
        ax.set_yticklabels([])
        ax.tick_params(axis="x", labelsize=6)
        return

    g = section_prof.copy()
    g["depth_center_m"] = pd.to_numeric(g["depth_center_m"], errors="coerce")
    g[param] = pd.to_numeric(g[param], errors="coerce")
    g = g.sort_values("depth_center_m")

    rows = depth_to_row(g["depth_center_m"].to_numpy(), top_m, bottom_m, h_px)
    vals = g[param].to_numpy(dtype=float)

    if param in ORIENTATION_ANGLE_ALIASES:
        if param == "O_orientation_angle_deg_from_vertical":
            vals = ((vals + 180.0) % 180.0) - 90.0
        elif param == "O_orientation_dominant_deg":
            ref = g.get("O_orientation_angle_reference", pd.Series("", index=g.index)).astype(str)
            explicit_vertical = (
                ref.str.contains("vertical", case=False, regex=False, na=False)
                & ~ref.str.contains(r"East|\+column|clockwise", case=False, regex=True, na=False)
            ).to_numpy(dtype=bool)
            vals = np.where(explicit_vertical, vals + 90.0, vals)
            vals = ((vals + 90.0) % 180.0) - 90.0
        strength_source = g["O_orientation_strength"] if "O_orientation_strength" in g.columns else pd.Series(np.nan, index=g.index)
        strength = pd.to_numeric(strength_source, errors="coerce").to_numpy(dtype=float)
        ok = np.isfinite(rows) & np.isfinite(vals) & np.isfinite(strength) & (strength >= 0.20)
        for y, theta, r in zip(rows[ok], vals[ok], strength[ok]):
            marker_rotation = -float(theta) - 90.0
            ax.plot(
                0.0, y, marker=(2, 0, marker_rotation),
                ms=max(0.1, float(args.orientation_feather_length_scale)) * (2.5 + 6.0 * float(np.clip(r, 0, 1))),
                markeredgewidth=0.8 + 0.6 * float(np.clip(r, 0, 1)),
                ls="None", color="tab:blue", alpha=0.25 + 0.75 * float(np.clip(r, 0, 1)),
            )
        ax.set_xticks([])
        ax.tick_params(axis="y", left=False, labelleft=False)
        return

    plot_vals = vals.copy()
    if param == "bubble_elongation_median":
        plot_vals = np.clip(plot_vals, 1.0, float(args.elongation_plot_max))

    for ri in finite_runs_by_row(rows, plot_vals, args.max_profile_gap_rows):
        if len(ri) == 1:
            ax.plot(plot_vals[ri], rows[ri], marker="o", ms=args.marker_size, ls="None", color="tab:blue")
        else:
            ax.plot(plot_vals[ri], rows[ri], lw=args.line_width, color="tab:blue")

    if param == "bubble_elongation_median":
        clipped = np.isfinite(rows) & np.isfinite(vals) & (vals > float(args.elongation_plot_max))
        if clipped.any():
            marker_x = float(args.elongation_plot_max) - 0.01 * max(float(args.elongation_plot_max) - 1.0, 1.0)
            ax.plot(np.full(int(clipped.sum()), marker_x), rows[clipped], marker=">", ms=3.2,
                    ls="None", color="tab:blue", markeredgecolor="black", markeredgewidth=0.25)

    ax.tick_params(axis="x", labelsize=6, length=2)
    ax.tick_params(axis="y", left=False, labelleft=False)
    # Small x labels only at bottom to avoid clutter; they still show global scales.
    try:
        ax.set_xticks([xlim[0], xlim[1]])
        ax.set_xticklabels([f"{xlim[0]:.3g}", f"{xlim[1]:.3g}"], fontsize=6)
    except Exception:
        pass



def selected_profile_depth_range(sec_prof: pd.DataFrame, params: Sequence[str]) -> Tuple[float, float]:
    """Depth interval where at least one selected parameter is finite."""
    if sec_prof.empty or "depth_center_m" not in sec_prof.columns:
        return np.nan, np.nan
    mask = pd.Series(False, index=sec_prof.index)
    for p in params:
        if p in sec_prof.columns:
            mask = mask | pd.to_numeric(sec_prof[p], errors="coerce").notna()
    if not mask.any():
        return np.nan, np.nan
    d = pd.to_numeric(sec_prof.loc[mask, "depth_center_m"], errors="coerce").dropna()
    if d.empty:
        return np.nan, np.nan
    return float(d.min()), float(d.max())


def crop_image_to_depth(arr: np.ndarray, section_top_m: float, section_bottom_m: float,
                        display_top_m: float, display_bottom_m: float) -> Tuple[np.ndarray, int, int]:
    """Crop an image array vertically to display depth interval using strict section depth mapping."""
    h = arr.shape[0]
    if not (np.isfinite(display_top_m) and np.isfinite(display_bottom_m) and display_bottom_m > display_top_m):
        return arr, 0, h
    if not (np.isfinite(section_top_m) and np.isfinite(section_bottom_m) and section_bottom_m > section_top_m):
        return arr, 0, h

    y0 = int(np.floor((display_top_m - section_top_m) / (section_bottom_m - section_top_m) * h))
    y1 = int(np.ceil((display_bottom_m - section_top_m) / (section_bottom_m - section_top_m) * h))
    y0 = max(0, min(h - 1, y0))
    y1 = max(y0 + 1, min(h, y1))
    return arr[y0:y1, :, :], y0, y1


# -----------------------------------------------------------------------------
# Section rendering
# -----------------------------------------------------------------------------

def set_y_ticks(ax, h_px: float, top_m: float, bottom_m: float, y_unit: str, show_labels: bool):
    ticks = np.linspace(0, h_px, 5)
    ax.set_yticks(ticks)
    if show_labels:
        if y_unit == "meter":
            depths = row_to_depth(ticks, top_m, bottom_m, h_px)
            ax.set_yticklabels([f"{d:.2f}" for d in depths], fontsize=7)
            ax.set_ylabel("depth (m)", fontsize=7)
        else:
            ax.set_yticklabels([f"{t:.0f}" for t in ticks], fontsize=7)
            ax.set_ylabel("ROI pixel row", fontsize=7)
    else:
        ax.set_yticklabels([])
        ax.tick_params(axis="y", left=False)


def external_overlap_depth_range(external: pd.DataFrame, section_top_m: float, section_bottom_m: float) -> Tuple[float, float, int]:
    """Return min/max depths of external layers overlapping a depth interval."""
    if external.empty:
        return np.nan, np.nan, 0
    vals = []
    count = 0
    for _, r in external.iterrows():
        kind = str(r.get("kind", ""))
        if kind == "interval":
            left = safe_float(r.get("left_m"))
            right = safe_float(r.get("right_m"))
            if not np.isfinite(left) or not np.isfinite(right):
                continue
            if right < section_top_m or left > section_bottom_m:
                continue
            vals.extend([max(left, section_top_m), min(right, section_bottom_m)])
            count += 1
        elif kind == "point":
            d = safe_float(r.get("depth_m"))
            if not np.isfinite(d) or d < section_top_m or d > section_bottom_m:
                continue
            vals.append(d)
            count += 1
    if not vals:
        return np.nan, np.nan, 0
    return float(min(vals)), float(max(vals)), count


def draw_external_track(ax, external: pd.DataFrame, top_m: float, bottom_m: float, h_px: float, args: argparse.Namespace) -> int:
    ax.set_ylim(h_px, 0)
    ax.set_xlim(0, 1)
    ax.set_title("external\nlayers", fontsize=7, pad=2)
    ax.set_xticks([])
    ax.grid(True, axis="y", color="0.9", lw=0.4)

    if external.empty:
        return 0

    n = 0
    for _, r in external.iterrows():
        kind = str(r.get("kind", ""))
        label = str(r.get("label", ""))
        if kind == "interval":
            left = safe_float(r.get("left_m"))
            right = safe_float(r.get("right_m"))
            if not np.isfinite(left) or not np.isfinite(right):
                continue
            if right < top_m or left > bottom_m:
                continue
            y1 = depth_to_row([max(left, top_m)], top_m, bottom_m, h_px)[0]
            y2 = depth_to_row([min(right, bottom_m)], top_m, bottom_m, h_px)[0]
            ax.axhspan(y1, y2, color=args.external_color, alpha=args.external_alpha, lw=0)
            ax.axhline(y1, color=args.external_color, alpha=args.external_line_alpha, lw=args.external_linewidth)
            ax.axhline(y2, color=args.external_color, alpha=args.external_line_alpha, lw=args.external_linewidth)
            if args.show_external_labels:
                ax.text(0.5, 0.5 * (y1 + y2), label, ha="center", va="center", fontsize=5,
                        rotation=90, clip_on=True)
            n += 1
        elif kind == "point":
            d = safe_float(r.get("depth_m"))
            if not np.isfinite(d) or d < top_m or d > bottom_m:
                continue
            y = depth_to_row([d], top_m, bottom_m, h_px)[0]
            ax.axhline(y, color=args.external_color, alpha=args.external_line_alpha, lw=args.external_linewidth, ls="--")
            if args.show_external_labels:
                ax.text(0.5, y, label, ha="center", va="center", fontsize=5, rotation=90, clip_on=True)
            n += 1
    return n


def draw_image_panel(ax, arr: np.ndarray, h_px: float, title: str):
    ax.imshow(arr, extent=[0, 1, h_px, 0], aspect="auto", interpolation="nearest")
    ax.set_xlim(0, 1)
    ax.set_ylim(h_px, 0)
    ax.set_xticks([])
    ax.set_yticklabels([])
    ax.tick_params(axis="y", left=False)
    ax.set_title(title, fontsize=7, pad=2)


def render_section(
    data_id: str,
    dm_row: pd.Series,
    profile: pd.DataFrame,
    external: pd.DataFrame,
    params: Sequence[str],
    xlims: Dict[str, Tuple[float, float]],
    args: argparse.Namespace,
    assets_dir: Path,
    section_index: int,
) -> Tuple[Path, Dict[str, object]]:
    section_top_m = float(dm_row["image_depth_top_m"])
    section_bottom_m = float(dm_row["image_depth_bottom_m"])
    section_h_px = float(dm_row["image_height_px"])
    w_px = float(dm_row.get("image_width_px", np.nan))
    mapping_source = str(dm_row.get("mapping_source", ""))

    h_int = max(20, int(round(section_h_px)))
    w_int = int(round(w_px)) if np.isfinite(w_px) and w_px > 0 else 300

    # Section profile restricted by DataID and by the strict depth-map section interval.
    sec_prof = profile[profile["DataID"].astype(str) == data_id].copy() if "DataID" in profile.columns else pd.DataFrame()
    if not sec_prof.empty:
        d = pd.to_numeric(sec_prof["depth_center_m"], errors="coerce")
        sec_prof = sec_prof[(d >= section_top_m) & (d <= section_bottom_m)].copy()

    # Display interval. The default crops to the finite selected-profile interval so
    # the new physical tracks fill the panel height. In v1c, the crop is expanded
    # to include any external/age layer overlapping the strict section interval.
    display_top_m = section_top_m
    display_bottom_m = section_bottom_m
    external_min_m, external_max_m, external_section_count = external_overlap_depth_range(
        external, section_top_m, section_bottom_m
    )

    if args.display_depth_mode == "valid-profile-range" and not sec_prof.empty:
        vmin, vmax = selected_profile_depth_range(sec_prof, params)
        if np.isfinite(vmin) and np.isfinite(vmax) and vmax > vmin:
            display_top_m = vmin
            display_bottom_m = vmax

            if args.include_external_in_display_range and external_section_count > 0:
                if np.isfinite(external_min_m):
                    display_top_m = min(display_top_m, external_min_m)
                if np.isfinite(external_max_m):
                    display_bottom_m = max(display_bottom_m, external_max_m)

            display_top_m = max(section_top_m, display_top_m - args.display_depth_pad_m)
            display_bottom_m = min(section_bottom_m, display_bottom_m + args.display_depth_pad_m)

    bubble_path = find_image_file(args.v10_root, data_id, "bubbles")
    telea_path = find_image_file(args.v10_root, data_id, "background_telea")
    bubble_arr_full, bubble_src = load_image_array(bubble_path, h_int, w_int, "bubble overlay")
    telea_arr_full, telea_src = load_image_array(telea_path, h_int, w_int, "Telea inpaint")

    bubble_arr, crop_y0, crop_y1 = crop_image_to_depth(
        bubble_arr_full, section_top_m, section_bottom_m, display_top_m, display_bottom_m
    )
    telea_arr, _, _ = crop_image_to_depth(
        telea_arr_full, section_top_m, section_bottom_m, display_top_m, display_bottom_m
    )

    # From here downward, top_m/bottom_m/h_px are DISPLAY coordinates.
    top_m = display_top_m
    bottom_m = display_bottom_m
    h_px = float(bubble_arr.shape[0])

    if not sec_prof.empty:
        d = pd.to_numeric(sec_prof["depth_center_m"], errors="coerce")
        sec_prof = sec_prof[(d >= top_m) & (d <= bottom_m)].copy()

    # Count external overlaps in the actual displayed interval.
    _, _, ext_count = external_overlap_depth_range(external, top_m, bottom_m)
    show_external = not (args.hide_empty_external_track and ext_count == 0)
    n_track_cols = len(params)

    width_ratios = []
    if show_external:
        width_ratios.append(args.age_track_width_px)
    width_ratios += [args.image_width_px, args.image_width_px]
    width_ratios += [args.plot_panel_width_px] * n_track_cols

    fig_w_in = sum(width_ratios) * args.display_scale / args.dpi
    fig_h_in = max(2.0, h_px * args.display_scale / args.dpi)

    fig = plt.figure(figsize=(fig_w_in, fig_h_in), dpi=args.dpi)
    gs = fig.add_gridspec(
        1, len(width_ratios),
        width_ratios=width_ratios,
        left=0.025, right=0.995, top=0.965, bottom=0.035,
        wspace=0.08,
    )

    col = 0
    axes = []

    if show_external:
        ax = fig.add_subplot(gs[0, col])
        draw_external_track(ax, external, top_m, bottom_m, h_px, args)
        set_y_ticks(ax, h_px, top_m, bottom_m, args.y_unit, show_labels=True)
        axes.append(ax)
        col += 1

    ax_bub = fig.add_subplot(gs[0, col])
    draw_image_panel(ax_bub, bubble_arr, h_px, "bubble overlay")
    set_y_ticks(ax_bub, h_px, top_m, bottom_m, args.y_unit, show_labels=not show_external)
    axes.append(ax_bub)
    col += 1

    ax_telea = fig.add_subplot(gs[0, col])
    draw_image_panel(ax_telea, telea_arr, h_px, "Telea\ninpaint")
    set_y_ticks(ax_telea, h_px, top_m, bottom_m, args.y_unit, show_labels=False)
    axes.append(ax_telea)
    col += 1

    for p in params:
        ax = fig.add_subplot(gs[0, col])
        plot_param_track(ax, sec_prof, p, top_m, bottom_m, h_px, xlims[p], args)
        set_y_ticks(ax, h_px, top_m, bottom_m, args.y_unit, show_labels=False)
        axes.append(ax)
        col += 1

    section_part = slug(args.section_name) if str(args.section_name).strip() else "section"
    out_png = assets_dir / f"{section_index:03d}_{slug(data_id)}_{section_part}_rc3_preview.png"
    fig.savefig(out_png, dpi=args.dpi)
    plt.close(fig)

    meta = {
        "DataID": data_id,
        "Tube_Section": str(args.section_name).strip(),
        "top_m": top_m,
        "bottom_m": bottom_m,
        "section_top_m": section_top_m,
        "section_bottom_m": section_bottom_m,
        "height_px": h_px,
        "section_height_px": section_h_px,
        "crop_y0_px": crop_y0,
        "crop_y1_px": crop_y1,
        "width_px": w_px,
        "mapping_source": mapping_source,
        "profile_rows": len(sec_prof),
        "external_overlaps": ext_count,
        "external_section_overlaps": external_section_count,
        "external_min_m": external_min_m,
        "external_max_m": external_max_m,
        "bubble_src": bubble_src,
        "telea_src": telea_src,
        "png": out_png,
    }
    return out_png, meta


# -----------------------------------------------------------------------------
# HTML
# -----------------------------------------------------------------------------

def write_html(output_html: Path, assets_dir: Path, section_meta: List[Dict[str, object]],
               params: Sequence[str], xlims: Dict[str, Tuple[float, float]], args: argparse.Namespace):
    rows = []
    rows.append("<!doctype html>")
    rows.append("<html><head><meta charset='utf-8'>")
    rows.append("<title>RC3 section physics preview</title>")
    rows.append("""
<style>
body { font-family: Arial, sans-serif; margin: 16px; background: #fafafa; color: #222; }
h1 { font-size: 20px; margin-bottom: 4px; }
.note { font-size: 12px; color: #444; margin: 4px 0 12px 0; }
.section { background: white; border: 1px solid #ddd; border-radius: 8px; padding: 12px; margin: 12px 0 18px 0; }
.section h2 { font-size: 15px; margin: 0 0 4px 0; }
.meta { font-size: 11px; color: #444; margin: 2px 0 8px 0; }
img.preview { max-width: 100%; height: auto; border: 1px solid #aaa; background: white; }
table { border-collapse: collapse; font-size: 11px; margin: 8px 0; }
td, th { border: 1px solid #ccc; padding: 3px 6px; }
code { background: #eee; padding: 1px 3px; }
</style>
""")
    rows.append("</head><body>")
    rows.append("<h1>RC3 section physics preview</h1>")
    rows.append("<div class='note'>Layout: external layers | bubble overlay | Telea inpaint | analytics-matched RC3 physical parameters. "
                "All panels in a section share displayed ROI pixel-row y. By default sections are cropped to the finite selected-profile depth interval and expanded to include overlapping external layers, so the new physical tracks fill height but external layers remain visible. RC3 profile x-scales are global across the whole profile CSV.</div>")
    rows.append(f"<div class='note'>Profile CSV: <code>{html.escape(str(args.profile_csv))}</code><br>"
                f"Depth map: <code>{html.escape(str(args.depth_map_csv))}</code><br>"
                f"External layers: <code>{html.escape(str(args.external_layers_csv))}</code></div>")

    rows.append("<h2>Global parameter x-scales</h2>")
    rows.append("<table><tr><th>parameter</th><th>label</th><th>x-min</th><th>x-max</th></tr>")
    for p in params:
        lo, hi = xlims[p]
        rows.append(f"<tr><td><code>{html.escape(p)}</code></td><td>{html.escape(PARAM_LABELS.get(p, p)).replace(chr(10), '<br>')}</td>"
                    f"<td>{lo:.6g}</td><td>{hi:.6g}</td></tr>")
    rows.append("</table>")

    for m in section_meta:
        png_path = Path(m["png"])
        img_src = html_img(png_path, args.embed_images)
        rows.append("<div class='section'>")
        section_label = str(m.get("Tube_Section", "")).strip()
        heading = html.escape(str(m["DataID"])) + (" — " + html.escape(section_label) if section_label else "")
        rows.append(f"<h2>{heading} &nbsp; display {float(m['top_m']):.3f}–{float(m['bottom_m']):.3f} m "
                    f"<span style='font-weight:normal;color:#666'>(section {float(m['section_top_m']):.3f}–{float(m['section_bottom_m']):.3f} m)</span></h2>")
        rows.append("<div class='meta'>"
                    f"display_height={float(m['height_px']):.0f}px | crop_rows={int(m['crop_y0_px'])}:{int(m['crop_y1_px'])} of {float(m['section_height_px']):.0f}px | "
                    f"mapping={html.escape(str(m['mapping_source']))} | "
                    f"profile rows={int(m['profile_rows'])} | "
                    f"external displayed={int(m['external_overlaps'])} / section={int(m['external_section_overlaps'])} | "
                    f"bubble={html.escape(Path(str(m['bubble_src'])).name)} | "
                    f"Telea={html.escape(Path(str(m['telea_src'])).name)}"
                    "</div>")
        rows.append(f"<img class='preview' src='{img_src}'>")
        rows.append("</div>")

    rows.append("</body></html>")

    output_html.parent.mkdir(parents=True, exist_ok=True)
    output_html.write_text("\n".join(rows), encoding="utf-8")


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------

def main() -> int:
    args = parse_args()

    dm = load_depth_map(args.depth_map_csv)
    profile = pd.read_csv(args.profile_csv)
    if "DataID" not in profile.columns:
        raise ValueError("profile CSV must contain DataID")
    if "depth_center_m" not in profile.columns:
        raise ValueError("profile CSV must contain depth_center_m")
    profile["DataID"] = profile["DataID"].astype(str)
    profile["depth_center_m"] = pd.to_numeric(profile["depth_center_m"], errors="coerce")

    profile_min = float(np.nanmin(profile["depth_center_m"].to_numpy(dtype=float)))
    profile_max = float(np.nanmax(profile["depth_center_m"].to_numpy(dtype=float)))

    external = load_external_layers(
        args.external_layers_csv,
        profile_min,
        profile_max,
        explicit_left_col=args.external_left_col,
        explicit_right_col=args.external_right_col,
        explicit_depth_col=args.external_depth_col,
    )

    if args.out_external_debug_csv:
        args.out_external_debug_csv.parent.mkdir(parents=True, exist_ok=True)
        external.to_csv(args.out_external_debug_csv, index=False)
        print(f"Wrote external debug CSV: {args.out_external_debug_csv}")

    params = choose_params(profile, args)
    xlims = compute_global_xlim(profile, params, args)

    # Keep only DataIDs that are in depth map and usually in the profile.
    dm = dm.copy()
    if args.section_filter:
        keep = {str(x) for x in args.section_filter}
        dm = dm[dm["DataID"].astype(str).isin(keep)].copy()

    if args.sort_by == "depth":
        dm = dm.sort_values(["image_depth_top_m", "DataID"]).copy()
    else:
        dm = dm.sort_values("DataID").copy()

    if args.max_sections and args.max_sections > 0:
        dm = dm.head(args.max_sections).copy()

    assets_dir = args.assets_dir
    if assets_dir is None:
        assets_dir = args.output_html.parent / (args.output_html.stem + "_assets")
    assets_dir.mkdir(parents=True, exist_ok=True)

    section_meta = []
    for i, (_, row) in enumerate(dm.iterrows(), start=1):
        data_id = str(row["DataID"])
        print(f"[{i}/{len(dm)}] rendering {data_id} {row['image_depth_top_m']:.3f}-{row['image_depth_bottom_m']:.3f} m")
        try:
            _, meta = render_section(data_id, row, profile, external, params, xlims, args, assets_dir, i)
            section_meta.append(meta)
        except Exception as e:
            print(f"WARNING: failed to render {data_id}: {e}")

    write_html(args.output_html, assets_dir, section_meta, params, xlims, args)

    # If not embedding, keep relative image links valid by copying nothing: assets dir is sibling.
    # HTML uses only image file names, so place HTML in same folder as assets? Instead embed mode is safest.
    # For non-embed, also write a small redirect-friendly note; most runs here use --embed-images.
    print(f"Wrote HTML: {args.output_html}")
    print(f"Wrote assets: {assets_dir}")
    print(f"Sections rendered: {len(section_meta)}")
    print("")
    print("Global x-limits:")
    for p in params:
        print(f"  {p}: {xlims[p][0]:.6g} .. {xlims[p][1]:.6g}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
