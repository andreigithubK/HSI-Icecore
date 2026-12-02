#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_bubble_physics_overview_rc3.py

Gap-aware RC3 overview plots with robust external age/anomaly overlay.

v4e restores the working behavior: external anomalies are drawn as visible
vertical lines/spans. It can read either:
  1) converted overlay CSV: kind,label,left_m,right_m,depth_m
  2) ALHIC2302_Ages.csv directly, using robust depth-column autodetection.

The anomaly reader prints what it found and can write a debug CSV.
"""

from __future__ import annotations

import argparse
import html
from pathlib import Path
from typing import Optional, List, Tuple

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# -----------------------------------------------------------------------------
# Basic helpers
# -----------------------------------------------------------------------------

def first_col(df: pd.DataFrame, names: List[str]) -> Optional[str]:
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


def read_csv_flexible(path: Path) -> pd.DataFrame:
    # sep=None is slow but robust for comma/semicolon/tab.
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


def numeric_series(df: pd.DataFrame, col: Optional[str]) -> pd.Series:
    if col is None:
        return pd.Series(np.nan, index=df.index)
    return pd.to_numeric(df[col], errors="coerce")


def detect_exact_or_lower(df: pd.DataFrame, names: List[str]) -> Optional[str]:
    lower = {str(c).lower(): c for c in df.columns}
    for n in names:
        if n in df.columns:
            return n
        if n.lower() in lower:
            return lower[n.lower()]
    return None


def detect_contains(df: pd.DataFrame, must: List[str], any_of: Optional[List[str]] = None, reject: Optional[List[str]] = None) -> Optional[str]:
    any_of = any_of or []
    reject = reject or []
    for c in df.columns:
        s = str(c).lower().replace(" ", "_")
        if any(r in s for r in reject):
            continue
        if all(m in s for m in must) and (not any_of or any(a in s for a in any_of)):
            return c
    return None


# -----------------------------------------------------------------------------
# Gap-aware line plotting
# -----------------------------------------------------------------------------

def contiguous_valid_runs(x: np.ndarray, y: np.ndarray, max_gap_m: float) -> List[np.ndarray]:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    valid = np.isfinite(x) & np.isfinite(y)
    idx = np.where(valid)[0]
    if idx.size == 0:
        return []

    runs = []
    cur = [idx[0]]
    prev = idx[0]
    for i in idx[1:]:
        gap = abs(x[i] - x[prev]) if np.isfinite(x[i]) and np.isfinite(x[prev]) else np.inf
        if i == prev + 1 and (max_gap_m <= 0 or gap <= max_gap_m):
            cur.append(i)
        else:
            runs.append(np.asarray(cur, dtype=int))
            cur = [i]
        prev = i
    runs.append(np.asarray(cur, dtype=int))
    return runs


def plot_gapaware_series(
    ax,
    df: pd.DataFrame,
    y_col: str,
    label: str,
    x_col: str = "depth_center_m",
    max_plot_gap_m: float = 0.10,
    linewidth: float = 1.2,
):
    if y_col not in df.columns:
        ax.text(0.5, 0.5, f"missing: {y_col}", ha="center", va="center", transform=ax.transAxes)
        return 0

    seg_col = "profile_segment_id" if "profile_segment_id" in df.columns else ("DataID" if "DataID" in df.columns else None)
    cols = [x_col, y_col] + ([seg_col] if seg_col else [])
    sub = df[cols].copy()
    sub[x_col] = pd.to_numeric(sub[x_col], errors="coerce")
    sub[y_col] = pd.to_numeric(sub[y_col], errors="coerce")

    plotted = 0
    groups = sub.groupby(seg_col, sort=False) if seg_col else [(0, sub)]
    for _, g in groups:
        g = g.sort_values(x_col)
        x = g[x_col].to_numpy(dtype=float)
        y = g[y_col].to_numpy(dtype=float)
        for ri in contiguous_valid_runs(x, y, max_plot_gap_m):
            if len(ri) == 1:
                ax.plot(x[ri], y[ri], marker="o", linestyle="None", markersize=2.5)
                plotted += 1
            elif len(ri) >= 2:
                ax.plot(x[ri], y[ri], linewidth=linewidth)
                plotted += 1

    if plotted:
        ax.plot([], [], linewidth=linewidth, label=label)
        ax.legend(loc="best", fontsize=8)
    else:
        ax.text(0.5, 0.5, f"no finite values: {y_col}", ha="center", va="center", transform=ax.transAxes)
    return plotted



def contiguous_runs(x: np.ndarray, y: np.ndarray, max_gap_m: float) -> List[np.ndarray]:
    ok = np.isfinite(x) & np.isfinite(y)
    idx = np.where(ok)[0]
    if idx.size == 0:
        return []
    runs: List[np.ndarray] = []
    cur = [int(idx[0])]
    prev = int(idx[0])
    for raw_i in idx[1:]:
        i = int(raw_i)
        gap = abs(float(x[i]) - float(x[prev]))
        if i == prev + 1 and (max_gap_m <= 0 or gap <= max_gap_m):
            cur.append(i)
        else:
            runs.append(np.asarray(cur, dtype=int))
            cur = [i]
        prev = i
    runs.append(np.asarray(cur, dtype=int))
    return runs


def plot_profile(
    ax,
    df: pd.DataFrame,
    col: Optional[str],
    label: str,
    ylabel: str,
    max_gap_m: float,
    ylim: Optional[Tuple[float, float]] = None,
    clip_high_marker: Optional[float] = None,
) -> None:
    if col is None or col not in df.columns:
        ax.text(0.5, 0.5, f"missing: {label}", ha="center", va="center", transform=ax.transAxes)
        ax.set_ylabel(ylabel)
        ax.grid(True, linewidth=0.3)
        return

    seg_col = "profile_segment_id" if "profile_segment_id" in df.columns else "DataID"
    any_clipped = False
    for _, g in df.groupby(seg_col, sort=False, dropna=False):
        g = g.copy()
        g["depth_center_m"] = pd.to_numeric(g["depth_center_m"], errors="coerce")
        g[col] = pd.to_numeric(g[col], errors="coerce")
        g = g.sort_values("depth_center_m")
        x = g["depth_center_m"].to_numpy(float)
        y_raw = g[col].to_numpy(float)
        y_plot = y_raw.copy()
        if clip_high_marker is not None:
            y_plot = np.minimum(y_plot, clip_high_marker)
        color = ax._get_lines.get_next_color()
        for run in contiguous_runs(x, y_plot, max_gap_m):
            if len(run) == 1:
                ax.plot(x[run], y_plot[run], marker="o", linestyle="None", markersize=2.0, color=color)
            else:
                ax.plot(x[run], y_plot[run], linewidth=1.15, color=color)
        if clip_high_marker is not None:
            clipped = np.isfinite(x) & np.isfinite(y_raw) & (y_raw > clip_high_marker)
            if clipped.any():
                any_clipped = True
                marker_y = np.full(int(clipped.sum()), clip_high_marker * 0.995)
                ax.plot(x[clipped], marker_y, marker="^", linestyle="None", markersize=3.6,
                        color=color, markeredgecolor="black", markeredgewidth=0.25, clip_on=True)
    ax.plot([], [], linewidth=1.15, label=label)
    if any_clipped and clip_high_marker is not None:
        ax.plot([], [], marker="^", linestyle="None", markersize=4, color="0.25",
                label=f"> {clip_high_marker:g} clipped")
    ax.legend(loc="best", fontsize=8)
    ax.set_ylabel(ylabel)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.grid(True, linewidth=0.3)


def _weighted_axial_reduce(g: pd.DataFrame, angle_col: str, strength_col: str,
                           step_m: float, count_col: Optional[str]) -> pd.DataFrame:
    d = pd.to_numeric(g["depth_center_m"], errors="coerce")
    theta_deg = pd.to_numeric(g[angle_col], errors="coerce")
    strength = pd.to_numeric(g[strength_col], errors="coerce")
    if count_col is not None and count_col in g.columns:
        weights = pd.to_numeric(g[count_col], errors="coerce").fillna(1.0).clip(lower=1.0)
    else:
        weights = pd.Series(1.0, index=g.index)
    ok = d.notna() & theta_deg.notna() & strength.notna() & (strength >= 0)
    if not ok.any():
        return pd.DataFrame(columns=["depth_center_m", "angle_deg", "strength"])
    d = d[ok].astype(float)
    theta = np.deg2rad(theta_deg[ok].astype(float))
    r = strength[ok].astype(float).clip(0, 1)
    w = weights[ok].astype(float)
    q = r * np.cos(2.0 * theta)
    u = r * np.sin(2.0 * theta)
    step_m = step_m if step_m > 0 else 0.05
    bin_id = np.floor(d / step_m).astype(np.int64)
    tmp = pd.DataFrame({"depth": d, "q": q, "u": u, "w": w, "bin": bin_id})
    rows = []
    for _, b in tmp.groupby("bin", sort=True):
        ww = b["w"].to_numpy(float)
        den = float(np.nansum(ww))
        if den <= 0:
            continue
        qbar = float(np.nansum(ww * b["q"].to_numpy(float)) / den)
        ubar = float(np.nansum(ww * b["u"].to_numpy(float)) / den)
        rows.append({
            "depth_center_m": float(np.nansum(ww * b["depth"].to_numpy(float)) / den),
            "angle_deg": float(np.rad2deg(0.5 * np.arctan2(ubar, qbar))),
            "strength": float(np.hypot(qbar, ubar)),
        })
    return pd.DataFrame(rows)


def plot_orientation_feather(ax, df: pd.DataFrame, angle_col: Optional[str], strength_col: Optional[str],
                             feather_step_m: float, min_strength: float, feather_length_scale: float) -> None:
    if angle_col is None or strength_col is None or angle_col not in df.columns or strength_col not in df.columns:
        ax.text(0.5, 0.5, "missing: orientation feather", ha="center", va="center", transform=ax.transAxes)
        ax.set_ylabel("orientation\nfeather")
        ax.grid(True, linewidth=0.3)
        return
    seg_col = "profile_segment_id" if "profile_segment_id" in df.columns else "DataID"
    count_col = first_col(df, ["O_orientation_bubble_count", "orientation_valid_bubble_count"])
    n_plotted = 0
    for _, g in df.groupby(seg_col, sort=False, dropna=False):
        reduced = _weighted_axial_reduce(g.sort_values("depth_center_m"), angle_col, strength_col,
                                         feather_step_m, count_col)
        if reduced.empty:
            continue
        color = ax._get_lines.get_next_color()
        for _, r in reduced.iterrows():
            x = float(r["depth_center_m"]); theta = float(r["angle_deg"]); strength = float(r["strength"])
            if not (np.isfinite(x) and np.isfinite(theta) and np.isfinite(strength)) or strength < min_strength:
                continue
            ax.plot(x, 0.0, marker=(2, 0, -theta), linestyle="None",
                    markersize=max(0.1, feather_length_scale) * (3.0 + 8.0 * strength),
                    markeredgewidth=1.0 + 0.7 * strength, color=color,
                    alpha=0.25 + 0.75 * strength, clip_on=True)
            n_plotted += 1
    ax.axhline(0.0, color="0.82", linewidth=0.5, zorder=0)
    ax.set_ylim(-1.0, 1.0)
    ax.set_yticks([])
    ax.set_ylabel("orientation\nfeather")
    ax.grid(True, axis="x", linewidth=0.3)
    if n_plotted:
        ax.plot([], [], marker=(2, 0, 0), linestyle="None",
                markersize=max(0.1, feather_length_scale) * 9.0, color="0.25",
                label=f"axial orientation feather; R ≥ {min_strength:g}")
        ax.legend(loc="best", fontsize=8)


# -----------------------------------------------------------------------------
# External anomalies
# -----------------------------------------------------------------------------

def score_depth_column(df: pd.DataFrame, col: str, profile_min: float, profile_max: float) -> float:
    vals = pd.to_numeric(df[col], errors="coerce").dropna()
    if vals.empty:
        return -1e9

    name = str(col).lower().replace(" ", "_")
    score = 0.0

    if "depth" in name:
        score += 150
    if name in ["depth", "depth_m", "depthmeter", "depthmeters"]:
        score += 100
    if any(k in name for k in ["top", "bottom", "start", "end", "mid", "center"]):
        score += 25
    if any(k in name for k in ["age", "year", "_yr", "ka", "date", "time"]):
        score -= 200

    lo = profile_min - 2.0
    hi = profile_max + 2.0
    in_range = ((vals >= lo) & (vals <= hi)).mean()
    score += 200 * float(in_range)

    med = float(vals.median())
    mn = float(vals.min())
    mx = float(vals.max())
    if lo <= med <= hi:
        score += 50
    if mx > hi + 100 or med > hi + 100:
        score -= 200
    if mn < -5:
        score -= 50
    return score


def best_depth_column(df: pd.DataFrame, profile_min: float, profile_max: float, role: str) -> Optional[str]:
    """Pick a likely depth column. role can be point/top/bottom."""
    # Exact/common names first.
    if role == "top":
        exact = detect_exact_or_lower(df, [
            "left_m", "interval_left_m", "start_m", "start_depth_m", "depth_left_m",
            "top_depth_m", "TopDepth", "topdepth", "depth_top_m", "top_m",
            "StartDepth", "StartDepth_m", "start_depth", "depth_start_m"
        ])
        if exact:
            return exact
        c = detect_contains(df, ["depth"], any_of=["top", "start", "left"], reject=["age", "year", "ka"])
        if c:
            return c
    elif role == "bottom":
        exact = detect_exact_or_lower(df, [
            "right_m", "interval_right_m", "end_m", "end_depth_m", "depth_right_m",
            "bottom_depth_m", "BottomDepth", "bottomdepth", "depth_bottom_m", "bottom_m",
            "EndDepth", "EndDepth_m", "end_depth", "depth_end_m"
        ])
        if exact:
            return exact
        c = detect_contains(df, ["depth"], any_of=["bottom", "end", "right"], reject=["age", "year", "ka"])
        if c:
            return c
    else:
        exact = detect_exact_or_lower(df, [
            "depth_m", "Depth_m", "depth", "Depth",
            "depth_center_m", "center_m", "mid_depth_m", "mid_m",
            "MidDepth", "MidDepth_m", "middepth", "median_depth_m"
        ])
        if exact:
            return exact
        c = detect_contains(df, ["depth"], any_of=["mid", "center"], reject=["age", "year", "ka"])
        if c:
            return c

    # Fallback: score all numeric columns by name + overlap with profile depth range.
    scored = []
    for c in df.columns:
        s = score_depth_column(df, c, profile_min, profile_max)
        if s > -1e8:
            scored.append((s, c))
    scored.sort(reverse=True)
    if scored and scored[0][0] > 50:
        return scored[0][1]
    return None


def make_labels(df: pd.DataFrame) -> pd.Series:
    label_col = detect_exact_or_lower(df, ["label", "Label", "name", "Name", "description", "Description"])
    if label_col:
        return df[label_col].astype(str)

    cols = []
    for names in [
        ["event", "Event"],
        ["marker", "Marker"],
        ["comment", "Comment", "comments", "Comments"],
        ["type", "Type"],
        ["horizon", "Horizon"],
        ["age", "Age", "age_yr_bp", "Age_yr_BP", "age_ka", "Age_ka"],
    ]:
        c = detect_exact_or_lower(df, names)
        if c and c not in cols:
            cols.append(c)

    labels = []
    for i, row in df.iterrows():
        parts = []
        for c in cols:
            v = row.get(c)
            if pd.notna(v) and str(v).strip() and str(v).strip().lower() != "nan":
                parts.append(f"{c}={str(v).strip()}")
        labels.append("; ".join(parts) if parts else f"age_row_{i}")
    return pd.Series(labels, index=df.index)


def load_external_anomalies(
    path: Optional[Path],
    profile_min: float,
    profile_max: float,
    explicit_left_col: Optional[str] = None,
    explicit_right_col: Optional[str] = None,
    explicit_depth_col: Optional[str] = None,
) -> pd.DataFrame:
    if path is None:
        return pd.DataFrame()
    if not path.exists():
        print(f"WARNING: external anomalies file not found, continuing without overlay: {path}")
        return pd.DataFrame()

    df = read_csv_flexible(path)
    print(f"External anomaly source: {path}")
    print("External anomaly source columns:", ", ".join(map(str, df.columns)))

    if df.empty:
        return pd.DataFrame()

    # Converted overlay schema is allowed.
    left_col = explicit_left_col or best_depth_column(df, profile_min, profile_max, "top")
    right_col = explicit_right_col or best_depth_column(df, profile_min, profile_max, "bottom")
    point_col = explicit_depth_col or best_depth_column(df, profile_min, profile_max, "point")

    left = numeric_series(df, left_col)
    right = numeric_series(df, right_col)
    point = numeric_series(df, point_col)

    labels = make_labels(df)

    out = pd.DataFrame(index=df.index)
    out["label"] = labels
    out["left_m"] = left
    out["right_m"] = right
    out["depth_m"] = point
    out["kind"] = ""

    interval_mask = out["left_m"].notna() & out["right_m"].notna()
    point_mask = out["depth_m"].notna() & ~interval_mask

    out.loc[interval_mask, "kind"] = "interval"
    out.loc[point_mask, "kind"] = "point"

    # If a file has only a single depth column, draw point anomalies.
    usable = (
        (out["kind"].eq("interval") & out["left_m"].notna() & out["right_m"].notna())
        |
        (out["kind"].eq("point") & out["depth_m"].notna())
    )
    out = out.loc[usable, ["kind", "label", "left_m", "right_m", "depth_m"]].copy()

    # Normalize interval direction.
    swap = out["kind"].eq("interval") & (out["right_m"] < out["left_m"])
    if swap.any():
        tmp = out.loc[swap, "left_m"].copy()
        out.loc[swap, "left_m"] = out.loc[swap, "right_m"]
        out.loc[swap, "right_m"] = tmp

    print(f"Detected anomaly geometry columns: left={left_col}, right={right_col}, point={point_col}")
    print(f"Loaded external anomalies: intervals={int(out['kind'].eq('interval').sum())}, points={int(out['kind'].eq('point').sum())}")
    if out.empty:
        print("WARNING: no usable external anomalies were detected.")
    else:
        print(out.head(20).to_string(index=False))
    return out


def overlay_anomalies(
    axes,
    anomalies: pd.DataFrame,
    span_alpha: float = 0.25,
    line_alpha: float = 0.95,
    draw_labels: bool = False,
    anomaly_color: str = "dodgerblue",
    anomaly_linewidth: float = 2.2,
):
    if anomalies is None or anomalies.empty:
        return {"interval": 0, "point": 0}

    counts = {"interval": 0, "point": 0}
    for _, r in anomalies.iterrows():
        kind = str(r.get("kind", "")).lower()
        left = fnum(r.get("left_m"))
        right = fnum(r.get("right_m"))
        depth = fnum(r.get("depth_m"))
        label = str(r.get("label", ""))

        if kind.startswith("interval") and np.isfinite(left) and np.isfinite(right):
            if right < left:
                left, right = right, left
            for ax in axes:
                ax.axvspan(left, right, alpha=span_alpha, color=anomaly_color, linewidth=0, zorder=20)
                ax.axvline(left, linestyle="-", linewidth=0.8, alpha=line_alpha, color=anomaly_color, zorder=21)
                ax.axvline(right, linestyle="-", linewidth=0.8, alpha=line_alpha, color=anomaly_color, zorder=21)
            if draw_labels and label:
                axes[0].text(0.5 * (left + right), 0.98, label,
                             transform=axes[0].get_xaxis_transform(),
                             ha="center", va="top", rotation=90, fontsize=7, zorder=30)
            counts["interval"] += 1

        elif kind.startswith("point") and np.isfinite(depth):
            for ax in axes:
                ax.axvline(depth, linestyle="--", linewidth=anomaly_linewidth,
                           alpha=line_alpha, color=anomaly_color, zorder=30)
            if draw_labels and label:
                axes[0].text(depth, 0.98, label,
                             transform=axes[0].get_xaxis_transform(),
                             ha="center", va="top", rotation=90, fontsize=7, zorder=30)
            counts["point"] += 1

    return counts


# -----------------------------------------------------------------------------
# Main plot
# -----------------------------------------------------------------------------

SPECTRAL_OVERVIEW_PRIORITY = [
    "S_bubble_center_red_blue_contrast_ratio_median",
    "S_bubble_center_nir_red_contrast_ratio_median",
    "S_bubble_center_spectral_contrast_abs_mean_median",
    "S_background_proxy_background_corr_red_blue_ratio_median",
]

SPECTRAL_OVERVIEW_REASON = {
    "S_bubble_center_red_blue_contrast_ratio_median": (
        "preferred compact overview proxy: median red/blue ratio of bubble-center local contrast spectra"
    ),
    "S_bubble_center_nir_red_contrast_ratio_median": (
        "fallback compact overview proxy: median NIR/red ratio of bubble-center local contrast spectra"
    ),
    "S_bubble_center_spectral_contrast_abs_mean_median": (
        "fallback compact overview proxy: median absolute contrast magnitude"
    ),
    "S_background_proxy_background_corr_red_blue_ratio_median": (
        "final fallback compact overview proxy: local annulus red/blue background ratio"
    ),
}


def choose_spectral_col(df: pd.DataFrame) -> Optional[str]:
    return first_col(df, SPECTRAL_OVERVIEW_PRIORITY)


def main():
    ap = argparse.ArgumentParser(description="Plot RC3_gapaware_v4e physical profiles.")
    ap.add_argument("--profile-csv", type=Path, required=True)
    ap.add_argument("--out-png", type=Path, required=True)
    ap.add_argument("--out-html", type=Path)
    ap.add_argument("--title", default="ALHIC2302 RC3 bubble physics profiles, gap-aware v4e")
    ap.add_argument("--max-plot-gap-m", type=float, default=0.10)
    ap.add_argument("--elongation-plot-max", type=float, default=2.0)
    ap.add_argument("--orientation-feather-step-m", type=float, default=0.05)
    ap.add_argument("--orientation-min-strength", type=float, default=0.20)
    ap.add_argument("--orientation-feather-length-scale", type=float, default=5.0)

    ap.add_argument("--external-anomalies-csv", type=Path)
    ap.add_argument("--external-anomaly-left-col")
    ap.add_argument("--external-anomaly-right-col")
    ap.add_argument("--external-anomaly-depth-col")
    ap.add_argument("--out-anomalies-debug-csv", type=Path)

    ap.add_argument("--anomaly-span-alpha", type=float, default=0.25)
    ap.add_argument("--anomaly-line-alpha", type=float, default=0.95)
    ap.add_argument("--anomaly-color", default="dodgerblue")
    ap.add_argument("--anomaly-linewidth", type=float, default=2.2)
    ap.add_argument("--draw-anomaly-labels", action="store_true")
    args = ap.parse_args()

    df = pd.read_csv(args.profile_csv)
    if "depth_center_m" not in df.columns:
        raise ValueError("profile CSV must contain depth_center_m")

    depth = pd.to_numeric(df["depth_center_m"], errors="coerce")
    profile_min = float(depth.min())
    profile_max = float(depth.max())

    anomalies = load_external_anomalies(
        args.external_anomalies_csv,
        profile_min,
        profile_max,
        explicit_left_col=args.external_anomaly_left_col,
        explicit_right_col=args.external_anomaly_right_col,
        explicit_depth_col=args.external_anomaly_depth_col,
    ) if args.external_anomalies_csv else pd.DataFrame()

    if args.out_anomalies_debug_csv:
        args.out_anomalies_debug_csv.parent.mkdir(parents=True, exist_ok=True)
        anomalies.to_csv(args.out_anomalies_debug_csv, index=False)
        print(f"Wrote anomaly debug CSV: {args.out_anomalies_debug_csv}")

    density_col = first_col(df, [
        "bubble_count_per_cm_depth_edge_safe_raw", "bubble_count_per_cm_depth_raw",
        "bubble_count_per_cm_depth_edge_safe", "bubble_count_per_cm_depth",
    ])
    area_col = first_col(df, ["bubble_area_fraction_edge_safe", "bubble_area_fraction"])
    volume_col = first_col(df, [
        "bubble_sphere_eq_volume_per_cm_edge_safe", "bubble_volume_proxy_per_cm_edge_safe",
        "bubble_sphere_eq_volume_per_cm", "bubble_volume_proxy_per_cm",
    ])
    diameter_col = first_col(df, ["bubble_eq_diameter_mm_median"])
    elongation_col = first_col(df, ["bubble_elongation_median"])
    angle_col = first_col(df, [
        "O_orientation_angle_deg_from_east_clockwise", "O_orientation_dominant_deg",
        "O_orientation_angle_deg_from_vertical",
    ])
    orient_col = first_col(df, ["O_orientation_strength"])
    spectral_col = choose_spectral_col(df)
    if spectral_col:
        print(f"Selected overview spectral proxy: {spectral_col} — {SPECTRAL_OVERVIEW_REASON.get(spectral_col, 'priority-list selection')}")
    else:
        print("Selected overview spectral proxy: none")

    args.out_png.parent.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(8, 1, figsize=(14, 19), sharex=True, constrained_layout=True)
    axes[0].set_title(args.title)
    plot_profile(axes[0], df, density_col, "bubble count density, raw", "bubbles / cm", args.max_plot_gap_m)
    plot_profile(axes[1], df, area_col, "bubble area fraction", "area fraction", args.max_plot_gap_m)
    plot_profile(axes[2], df, volume_col, "sphere-equivalent volume per cm", "mm³ / cm", args.max_plot_gap_m)
    plot_profile(axes[3], df, diameter_col, "median watershed equivalent diameter", "mm", args.max_plot_gap_m)
    plot_profile(axes[4], df, elongation_col, "median watershed elongation", "major / minor",
                 args.max_plot_gap_m, (1.0, args.elongation_plot_max), args.elongation_plot_max)
    plot_orientation_feather(axes[5], df, angle_col, orient_col,
                             args.orientation_feather_step_m, args.orientation_min_strength,
                             args.orientation_feather_length_scale)
    plot_profile(axes[6], df, orient_col, "orientation strength", "0–1", args.max_plot_gap_m, (0.0, 1.0))
    plot_profile(axes[7], df, spectral_col, spectral_col or "bubble spectral", "spectral contrast",
                 args.max_plot_gap_m)
    axes[7].set_xlabel("depth (m)")

    # Draw overlay after profile lines so anomalies are visible.
    overlay_counts = overlay_anomalies(
        axes,
        anomalies,
        span_alpha=args.anomaly_span_alpha,
        line_alpha=args.anomaly_line_alpha,
        draw_labels=args.draw_anomaly_labels,
        anomaly_color=args.anomaly_color,
        anomaly_linewidth=args.anomaly_linewidth,
    )

    # Include anomalies in x-limits, but preserve the complete profile depth range.
    xvals = [profile_min, profile_max]
    if not anomalies.empty:
        for col in ["left_m", "right_m", "depth_m"]:
            vals = pd.to_numeric(anomalies[col], errors="coerce").dropna()
            if not vals.empty:
                xvals.extend([float(vals.min()), float(vals.max())])
    xmin = min(xvals)
    xmax = max(xvals)
    pad = max(0.1, 0.01 * (xmax - xmin))
    axes[-1].set_xlim(xmin - pad, xmax + pad)

    fig.savefig(args.out_png, dpi=170)
    plt.close(fig)

    print(f"Wrote: {args.out_png}")
    print(f"External anomalies drawn: intervals={overlay_counts['interval']}, points={overlay_counts['point']}")

    if args.out_html:
        args.out_html.parent.mkdir(parents=True, exist_ok=True)
        external_line = ""
        spectral_line = ""
        if spectral_col:
            spectral_line = (
                f"<p>Spectral overview panel: <code>{html.escape(spectral_col)}</code>. "
                f"Selection rule: first available column from the fixed priority list "
                f"<code>{html.escape(', '.join(SPECTRAL_OVERVIEW_PRIORITY))}</code>. "
                f"Reason: {html.escape(SPECTRAL_OVERVIEW_REASON.get(spectral_col, 'priority-list selection'))}. "
                f"The full profile CSV contains the remaining spectral proxies.</p>"
            )
        else:
            spectral_line = "<p>Spectral overview panel: no priority-list spectral column was found.</p>"
        if args.external_anomalies_csv:
            external_line = (
                f"<p>External anomalies: {overlay_counts['interval']} interval(s), "
                f"{overlay_counts['point']} point(s), from <code>{html.escape(str(args.external_anomalies_csv))}</code>.</p>"
            )
        txt = f"""<!doctype html>
<html>
<head><meta charset="utf-8"><title>{html.escape(args.title)}</title></head>
<body style="font-family:Arial,sans-serif;margin:20px">
<h1>{html.escape(args.title)}</h1>
<p>The eight operational panels match analytics: bubble density, area fraction, sphere-equivalent volume, median diameter, median elongation, orientation feather, orientation strength, and bubble spectral contrast.</p>
<p>The elongation display is capped at {args.elongation_plot_max:g}; triangle markers indicate values above the display cap. Underlying CSV values are unchanged.</p>
<p>All panels are split by profile segment / DataID and by NaN or depth gaps. No line is drawn through missing core.</p>
<p>External anomalies are drawn after profile lines so they remain visible.</p>
{spectral_line}
{external_line}
<img src="{html.escape(args.out_png.name)}" style="max-width:100%;height:auto;border:1px solid #888">
</body>
</html>
"""
        args.out_html.write_text(txt, encoding="utf-8")
        print(f"Wrote: {args.out_html}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
