from __future__ import annotations

"""Automatic ice-core AOI detection for operational RC3 scans.

The original RC3 delivery used metadata PxDimensions to crop the detector image to
core-only pixels.  July 2026 lab metadata does not provide those fields, so this
module estimates a rectangular core AOI directly from the HSI cube/source image.

The output is intentionally conservative and auditable: it returns a rectangle in
full-frame pixel coordinates plus QA metrics/masks.  Physical depth mapping is
still handled downstream by assigning the detected core-rectangle top/bottom to
metadata TopDepth/BottomDepth; the detector does not infer new depths.
"""

from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np
from scipy import ndimage as ndi
from PIL import Image, ImageDraw

from hsi_bubble_detector_rc3.hsi_bubble_detector_core_rc3 import (
    BottomDetectorConfig,
    choose_bands,
    make_source_image,
    robust_scale01,
)

try:  # scikit-image is already an RC3 requirement; keep graceful fallback.
    from skimage.filters import threshold_otsu  # type: ignore
except Exception:  # pragma: no cover
    threshold_otsu = None


@dataclass
class CoreAOIConfig:
    mode: str = "auto-if-missing"  # auto-if-missing | auto | metadata | full-frame
    margin_rows_px: int = 10
    margin_cols_px: int = 8
    min_height_frac: float = 0.20
    min_width_frac: float = 0.05
    max_width_frac: float = 0.90
    min_area_frac: float = 0.02
    max_area_frac: float = 0.95
    smooth_sigma_px: float = 2.0
    texture_enabled: bool = True
    texture_low_sigma_px: float = 25.0
    texture_smooth_sigma_px: float = 3.0
    texture_projection_enabled: bool = True
    texture_projection_top_ignore_frac: float = 0.32
    texture_projection_bottom_ignore_frac: float = 0.02
    texture_projection_min_col_width_frac: float = 0.12
    texture_projection_target_width_frac: float = 0.45
    close_iters: int = 4
    open_iters: int = 1
    projection_presence_frac: float = 0.08
    max_gap_frac: float = 0.015
    prefer_vertical: bool = True
    save_qa: bool = True


def _as_bool_array(x: np.ndarray) -> np.ndarray:
    return np.asarray(x, dtype=bool)


def _largest_1d_run(mask: np.ndarray) -> Tuple[int, int, int]:
    """Return inclusive/exclusive start/end and run length for largest True run."""
    m = np.asarray(mask, dtype=bool)
    if m.size == 0 or not m.any():
        return 0, int(m.size), 0
    padded = np.r_[False, m, False]
    starts = np.where(~padded[:-1] & padded[1:])[0]
    ends = np.where(padded[:-1] & ~padded[1:])[0]
    lengths = ends - starts
    i = int(np.argmax(lengths))
    return int(starts[i]), int(ends[i]), int(lengths[i])


def _close_1d(mask: np.ndarray, max_gap: int) -> np.ndarray:
    m = np.asarray(mask, dtype=bool)
    if max_gap <= 0 or m.size == 0:
        return m
    # Binary closing with a 1-D struct fills gaps shorter than the struct length.
    return ndi.binary_closing(m, structure=np.ones(max_gap + 1, dtype=bool))


def _component_bbox(component: np.ndarray) -> Optional[Tuple[int, int, int, int]]:
    ys, xs = np.where(component)
    if ys.size == 0:
        return None
    return int(ys.min()), int(ys.max()) + 1, int(xs.min()), int(xs.max()) + 1


def _candidate_thresholds(x: np.ndarray, finite: np.ndarray, *, bright_only: bool = False, quantiles: tuple[float, ...] | None = None) -> list[tuple[str, np.ndarray, float]]:
    vals = x[finite]
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return []
    sample = vals
    if sample.size > 250_000:
        # Deterministic sampling keeps Otsu fast for very long scan frames.
        step = int(np.ceil(sample.size / 250_000))
        sample = sample[::step]
    thrs: list[float] = []
    if threshold_otsu is not None:
        try:
            t = float(threshold_otsu(sample.astype(np.float32)))
            if np.isfinite(t):
                thrs.append(t)
        except Exception:
            pass
    # Percentile fallbacks cover both low-contrast and overexposed frames.
    qs = quantiles if quantiles is not None else (0.35, 0.45, 0.55, 0.65)
    for q in qs:
        try:
            t = float(np.nanquantile(sample, q))
            if np.isfinite(t):
                thrs.append(t)
        except Exception:
            pass
    # De-duplicate approximately.
    uniq: list[float] = []
    for t in thrs:
        if 0.02 <= t <= 0.98 and all(abs(t - u) > 0.025 for u in uniq):
            uniq.append(t)
    out: list[tuple[str, np.ndarray, float]] = []
    for t in uniq:
        out.append(("bright", finite & (x >= t), t))
        if not bright_only:
            out.append(("dark", finite & (x <= t), t))
    return out


def _score_component(cm: np.ndarray, x: np.ndarray, polarity: str, bbox: Tuple[int, int, int, int], cfg: CoreAOIConfig, feature_kind: str = "intensity") -> Tuple[float, Dict[str, Any]]:
    h, w = x.shape
    r0, r1, c0, c1 = bbox
    bh = max(1, r1 - r0)
    bw = max(1, c1 - c0)
    area = int(cm.sum())
    area_frac = area / float(h * w)
    height_frac = bh / float(h)
    width_frac = bw / float(w)

    # Exclude obviously non-core components.
    if height_frac < cfg.min_height_frac or width_frac < cfg.min_width_frac:
        return -1e9, {"reject_reason": "too_small_extent"}
    if width_frac > cfg.max_width_frac or area_frac < cfg.min_area_frac or area_frac > cfg.max_area_frac:
        return -1e9, {"reject_reason": "bad_area_or_width"}

    cy = (r0 + r1) / 2.0 / max(h, 1)
    cx = (c0 + c1) / 2.0 / max(w, 1)
    center_penalty = abs(cx - 0.5) + 0.3 * abs(cy - 0.5)
    aspect = bh / max(bw, 1)
    aspect_score = np.log1p(aspect) if cfg.prefer_vertical else 0.0

    inside = x[cm]
    outside = x[np.isfinite(x) & ~cm]
    if inside.size and outside.size:
        contrast = float(abs(np.nanmedian(inside) - np.nanmedian(outside)))
    else:
        contrast = 0.0

    fill = area / float(bh * bw)
    # Large height is important because depth mapping assumes top-bottom core span.
    # July-2026 scans contain a broad illuminated lane/tray that is much wider than
    # the actual core.  Penalize over-wide candidates even if they are tall.
    target_width = 0.34
    width_score = max(0.0, 1.0 - abs(width_frac - target_width) / max(target_width, 1e-6))
    broad_penalty = max(0.0, width_frac - 0.55) * 5.0
    narrow_penalty = max(0.0, 0.10 - width_frac) * 3.0
    feature_bonus = 0.75 if feature_kind == "texture" else 0.0
    score = (
        4.0 * height_frac
        + 1.8 * width_score
        + aspect_score
        + 2.5 * contrast
        + 0.7 * fill
        + feature_bonus
        - 2.0 * center_penalty
        - broad_penalty
        - narrow_penalty
    )
    info = {
        "candidate_feature": feature_kind,
        "candidate_polarity": polarity,
        "candidate_area_px": area,
        "candidate_area_frac": area_frac,
        "candidate_height_frac": height_frac,
        "candidate_width_frac": width_frac,
        "candidate_bbox_row0": r0,
        "candidate_bbox_row1": r1,
        "candidate_bbox_col0": c0,
        "candidate_bbox_col1": c1,
        "candidate_fill_frac": fill,
        "candidate_contrast": contrast,
        "candidate_aspect_h_over_w": aspect,
        "candidate_center_x_frac": cx,
        "candidate_center_y_frac": cy,
        "candidate_score": float(score),
    }
    return float(score), info


def _clean_mask(mask: np.ndarray, cfg: CoreAOIConfig) -> np.ndarray:
    cm = np.asarray(mask, dtype=bool)
    if cfg.open_iters > 0:
        cm = ndi.binary_opening(cm, iterations=int(cfg.open_iters))
    if cfg.close_iters > 0:
        cm = ndi.binary_closing(cm, iterations=int(cfg.close_iters))
    cm = ndi.binary_fill_holes(cm)
    return np.asarray(cm, dtype=bool)


def _texture_image(x: np.ndarray, finite: np.ndarray, cfg: CoreAOIConfig) -> np.ndarray:
    """Return a smooth high-frequency texture map scaled to 0..1.

    The July lab frames show the core body as a bubble-rich textured rectangle,
    while the tray, labels, and illumination bands are smoother or over-wide.
    This texture candidate is evaluated before intensity candidates.
    """
    med = float(np.nanmedian(x[finite])) if np.any(finite) else 0.0
    fill = np.where(np.isfinite(x), x, med).astype(np.float32)
    low_sigma = max(3.0, float(cfg.texture_low_sigma_px))
    smooth_sigma = max(0.0, float(cfg.texture_smooth_sigma_px))
    low = ndi.gaussian_filter(fill, sigma=low_sigma)
    hp = np.abs(fill - low)
    if smooth_sigma > 0:
        hp = ndi.gaussian_filter(hp, sigma=smooth_sigma)
    tex = robust_scale01(hp, 1, 99.7)
    tex[~finite] = np.nan
    return tex.astype(np.float32)


def _mad_threshold_1d(v: np.ndarray, *, q: float = 0.70, k: float = 2.5) -> float:
    vals = np.asarray(v, dtype=float)
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return float("nan")
    med = float(np.nanmedian(vals))
    mad = float(np.nanmedian(np.abs(vals - med))) * 1.4826
    qt = float(np.nanquantile(vals, q))
    if not np.isfinite(mad) or mad <= 1e-9:
        return qt
    return max(qt, med + k * mad)


def _runs_1d(mask: np.ndarray) -> list[tuple[int, int, int]]:
    m = np.asarray(mask, dtype=bool)
    if m.size == 0 or not m.any():
        return []
    padded = np.r_[False, m, False]
    starts = np.where(~padded[:-1] & padded[1:])[0]
    ends = np.where(padded[:-1] & ~padded[1:])[0]
    return [(int(a), int(b), int(b - a)) for a, b in zip(starts, ends)]


def _best_projection_run(score: np.ndarray, *, min_len: int, max_len: int | None, target_len: int | None = None) -> tuple[int, int] | None:
    """Return best contiguous high-score run, with cumulative-sum fallback.

    Connected-component AOI failed on July scans because bubble texture is
    disconnected.  Projection AOI deliberately aggregates texture along rows and
    columns; it can find one textured rectangle even when the pixel mask itself
    is sparse and fragmented.
    """
    sc = np.asarray(score, dtype=float)
    if sc.size == 0 or not np.isfinite(sc).any():
        return None
    sc = np.where(np.isfinite(sc), sc, np.nanmedian(sc[np.isfinite(sc)]))
    sc = ndi.gaussian_filter1d(sc.astype(np.float32), sigma=max(1.0, sc.size / 250.0))
    thr = _mad_threshold_1d(sc, q=0.68, k=2.0)
    if not np.isfinite(thr):
        return None
    max_gap = max(2, int(round(0.015 * sc.size)))
    mask = _close_1d(sc >= thr, max_gap)
    runs = []
    for a, b, n in _runs_1d(mask):
        if n < min_len:
            continue
        if max_len is not None and n > max_len:
            # Split an over-long textured interval by sliding a target-size window.
            continue
        mean = float(np.nanmean(sc[a:b])) if b > a else -np.inf
        runs.append((mean, a, b))
    if runs:
        runs.sort(reverse=True)
        return int(runs[0][1]), int(runs[0][2])

    # Fallback: choose the best target-size window.  This is deterministic and
    # still constrained by realistic core width/height limits.
    if target_len is None:
        target_len = min_len
    target_len = int(max(min_len, min(sc.size, target_len)))
    if max_len is not None:
        target_len = min(target_len, int(max_len))
    if target_len <= 1 or target_len > sc.size:
        return None
    cs = np.r_[0.0, np.cumsum(sc)]
    sums = cs[target_len:] - cs[:-target_len]
    if sums.size == 0 or not np.isfinite(sums).any():
        return None
    a = int(np.nanargmax(sums))
    b = int(a + target_len)
    if float(np.nanmean(sc[a:b])) < float(np.nanquantile(sc, 0.55)):
        return None
    return a, b





def _row_max_run_widths(xs: np.ndarray, threshold: float, close_w: int) -> np.ndarray:
    """Maximum bright-foreground run width for each row.

    The operational scanner places a full-width bright calibration stripe below
    the core.  Core tails may narrow, but the calibration stripe expands again
    toward most of the frame width.  This profile lets the AOI end at the stripe
    onset without truncating a long core tail.
    """
    h, _ = xs.shape
    widths = np.zeros(h, dtype=np.float32)
    structure = np.ones(max(1, int(close_w)), dtype=bool)
    for r in range(h):
        row = xs[r]
        m = np.isfinite(row) & (row >= float(threshold))
        if close_w > 1:
            m = ndi.binary_closing(m, structure=structure)
        rr = _runs_1d(m)
        if rr:
            widths[r] = float(max(n for _, _, n in rr))
    return widths


def _find_bottom_calibration_stripe_start(
    row_widths: np.ndarray,
    r0: int,
    r1: int,
    core_width_px: float,
    frame_width_px: int,
) -> tuple[int | None, dict[str, Any]]:
    """Find the first row of the bright horizontal stripe below the core.

    Two scanner geometries are handled:
      * short/curved core: foreground width narrows at the tail and then rebounds
        sharply when the calibration stripe begins;
      * long core: foreground width remains core-sized and then jumps directly
        to a much wider stripe.

    Returns an exclusive core bottom row (stripe start) when the evidence is
    sustained.  It never shortens the AOI merely because the core tail narrows.
    """
    rw = np.asarray(row_widths, dtype=np.float32)
    h = int(rw.size)
    info: dict[str, Any] = {
        "bottom_stripe_status": "not_found",
        "bottom_stripe_core_width_px": float(core_width_px),
    }
    if h < 20 or not np.isfinite(core_width_px) or core_width_px <= 5:
        return None, info

    # Median filtering preserves a sharp stripe onset but removes one-row noise.
    smooth_n = max(3, int(round(h * 0.004)))
    if smooth_n % 2 == 0:
        smooth_n += 1
    rws = ndi.median_filter(rw, size=smooth_n, mode="nearest")

    search0 = int(max(r0 + 0.55 * max(1, r1 - r0), r0 + 20))
    search1 = int(min(h, max(r1 + int(0.12 * h), int(0.995 * h))))
    if search1 <= search0 + 5:
        return None, info

    sustain = max(3, int(round(0.004 * h)))
    narrow_thr = max(4.0, 0.24 * float(core_width_px))
    rebound_thr = max(8.0, 0.44 * float(core_width_px))
    broad_thr = min(0.86 * float(frame_width_px), max(1.24 * float(core_width_px), float(core_width_px) + 0.10 * float(frame_width_px)))

    def first_sustained(mask: np.ndarray, start: int, stop: int) -> int | None:
        m = np.asarray(mask[start:stop], dtype=bool)
        for a, b, n in _runs_1d(m):
            if n >= sustain:
                return int(start + a)
        return None

    # Direct broadening: typical for a long core ending immediately above the
    # calibration target.
    broad_start = first_sustained(rws >= broad_thr, search0, search1)

    # Narrow-tail then rebound: typical for a short core with a curved/broken end.
    narrow_start = first_sustained(rws <= narrow_thr, search0, search1)
    rebound_start = None
    if narrow_start is not None:
        rebound_start = first_sustained(rws >= rebound_thr, narrow_start + sustain, search1)
        if rebound_start is not None:
            # A genuine calibration rebound should lead to a broad stripe soon
            # afterwards.  This avoids clipping a core that naturally widens.
            look1 = min(search1, rebound_start + max(20, int(0.06 * h)))
            if not np.any(rws[rebound_start:look1] >= broad_thr):
                rebound_start = None

    candidates = [x for x in (rebound_start, broad_start) if x is not None]
    if not candidates:
        info.update({
            "bottom_stripe_narrow_threshold_px": float(narrow_thr),
            "bottom_stripe_rebound_threshold_px": float(rebound_thr),
            "bottom_stripe_broad_threshold_px": float(broad_thr),
        })
        return None, info

    start = int(min(candidates))
    # Back up by half the smoothing support so the returned row is at the first
    # bright-stripe transition, not inside it.
    start = max(search0, start - smooth_n // 2)
    info.update({
        "bottom_stripe_status": "found",
        "bottom_stripe_start_row": int(start),
        "bottom_stripe_narrow_start_row": int(narrow_start) if narrow_start is not None else None,
        "bottom_stripe_rebound_start_row": int(rebound_start) if rebound_start is not None else None,
        "bottom_stripe_broad_start_row": int(broad_start) if broad_start is not None else None,
        "bottom_stripe_narrow_threshold_px": float(narrow_thr),
        "bottom_stripe_rebound_threshold_px": float(rebound_thr),
        "bottom_stripe_broad_threshold_px": float(broad_thr),
        "bottom_stripe_profile_smooth_rows": int(smooth_n),
    })
    return start, info



def _find_top_core_start_after_wide_holder(
    row_widths: np.ndarray,
    r0: int,
    r1: int,
    core_width_px: float,
    frame_width_px: int,
) -> tuple[int | None, dict[str, Any]]:
    """Trim a wide scanner holder/reference slab above a narrower ice core.

    Some July frames contain a long, bright rectangular holder immediately above
    the physical core.  Row-run detection can connect that holder to the core
    because both are vertically persistent foreground objects.  The holder is
    characteristically much wider than the median core body, followed by a
    sustained transition to core-width rows.  This cue is used only when the
    wide interval is long and begins near the top of the candidate, so a short
    flared/angled core end is not removed.
    """
    rw = np.asarray(row_widths, dtype=np.float32)
    h = int(rw.size)
    info: dict[str, Any] = {
        "top_holder_status": "not_found",
        "top_holder_core_width_px": float(core_width_px),
    }
    if h < 50 or not np.isfinite(core_width_px) or core_width_px <= 5:
        return None, info

    a0 = int(max(0, r0))
    a1 = int(min(h, r1))
    span = max(1, a1 - a0)
    if span < 80:
        return None, info

    smooth_n = max(3, int(round(h * 0.004)))
    if smooth_n % 2 == 0:
        smooth_n += 1
    rws = ndi.median_filter(rw, size=smooth_n, mode="nearest")

    # Search only the upper part of the candidate.  A holder is a pre-core
    # structure; width changes deep inside the core must not move the AOI top.
    search1 = int(min(a1, a0 + max(100, round(0.45 * span))))
    if search1 <= a0 + 30:
        return None, info

    broad_thr = min(
        0.93 * float(frame_width_px),
        max(1.30 * float(core_width_px), float(core_width_px) + 0.12 * float(frame_width_px)),
    )
    core_lo = max(4.0, 0.65 * float(core_width_px))
    core_hi = min(0.92 * float(frame_width_px), 1.35 * float(core_width_px))

    holder_min = max(20, int(round(0.06 * h)), int(round(0.08 * span)))
    core_min = max(12, int(round(0.015 * h)))
    latest_holder_start = int(a0 + 0.12 * span)

    broad_runs = []
    for a, b, n in _runs_1d(rws[a0:search1] >= broad_thr):
        aa, bb = int(a0 + a), int(a0 + b)
        if n >= holder_min and aa <= latest_holder_start:
            broad_runs.append((int(n), aa, bb))
    if not broad_runs:
        info.update({
            "top_holder_broad_threshold_px": float(broad_thr),
            "top_holder_core_low_px": float(core_lo),
            "top_holder_core_high_px": float(core_hi),
        })
        return None, info

    # Prefer the longest early wide slab.  Then locate the first sustained
    # core-width interval after it, allowing a short dark gap at the boundary.
    broad_runs.sort(reverse=True)
    _, broad_start, broad_end = broad_runs[0]
    core_mask = (rws >= core_lo) & (rws <= core_hi)
    core_start = None
    core_end = None
    for a, b, n in _runs_1d(core_mask[broad_end:search1]):
        if n >= core_min:
            core_start = int(broad_end + a)
            core_end = int(broad_end + b)
            break
    if core_start is None or core_end is None:
        return None, info

    broad_med = float(np.nanmedian(rws[broad_start:broad_end]))
    core_med = float(np.nanmedian(rws[core_start:core_end]))
    width_drop = broad_med - core_med
    transition_gap = int(core_start - broad_end)

    # Require a decisive width change and a reasonably local transition.
    decisive = (
        broad_med >= 1.22 * max(core_med, 1.0)
        and width_drop >= 0.08 * float(frame_width_px)
        and transition_gap <= max(20, int(round(0.10 * h)))
    )
    if not decisive:
        info.update({
            "top_holder_status": "rejected_weak_transition",
            "top_holder_broad_start_row": int(broad_start),
            "top_holder_broad_end_row": int(broad_end),
            "top_holder_candidate_core_start_row": int(core_start),
            "top_holder_broad_median_width_px": float(broad_med),
            "top_holder_candidate_core_median_width_px": float(core_med),
            "top_holder_transition_gap_rows": int(transition_gap),
        })
        return None, info

    info.update({
        "top_holder_status": "found",
        "top_holder_core_start_row": int(core_start),
        "top_holder_broad_start_row": int(broad_start),
        "top_holder_broad_end_row": int(broad_end),
        "top_holder_broad_median_width_px": float(broad_med),
        "top_holder_core_median_width_px": float(core_med),
        "top_holder_transition_gap_rows": int(transition_gap),
        "top_holder_broad_threshold_px": float(broad_thr),
        "top_holder_core_low_px": float(core_lo),
        "top_holder_core_high_px": float(core_hi),
        "top_holder_profile_smooth_rows": int(smooth_n),
    })
    return int(core_start), info



def _detect_by_reference_bounded_foreground(x: np.ndarray, finite: np.ndarray, cfg: CoreAOIConfig) -> tuple[tuple[int, int, int, int], np.ndarray, dict[str, Any]] | None:
    """Detect the physical core using scanner reference bars as vertical bounds.

    July-2026 operational scans have a stable scanner geometry: a bright/white
    reference or holder band lies above the core and, in many scans, another
    bright band lies below it.  Earlier AOI versions tried to infer the core only
    from foreground row-runs or texture.  That failed in two ways: the upper
    white band was merged into the AOI, or a dark low-texture core was reduced to
    a narrow textured strip.  This detector first finds wide bright horizontal
    reference bands, searches only the interval below the upper reference, then
    uses a permissive foreground+texture mask to recover the whole core body.
    """
    h, w = x.shape
    if h < 80 or w < 50 or not np.any(finite):
        return None

    med = float(np.nanmedian(x[finite])) if np.any(finite) else 0.0
    fill = np.where(np.isfinite(x), x, med).astype(np.float32)
    xs = ndi.gaussian_filter(fill, sigma=(1.0, 1.5))
    xs = np.where(finite, xs, np.nan)
    vals = xs[np.isfinite(xs)]
    if vals.size < 100:
        return None

    # Wide, bright horizontal bands are scanner/reference structures.  Use a
    # high but adaptive threshold so this works for both dark and bright cores.
    try:
        white_thr = max(0.70, float(np.nanquantile(vals, 0.96)))
    except Exception:
        return None
    close_w = max(3, int(round(0.018 * w)))
    row_bright_widths = _row_max_run_widths(xs, white_thr, close_w)
    wide_thr = max(0.42 * float(w), min(0.70 * float(w), 0.50 * float(w)))
    wide_rows = row_bright_widths >= wide_thr
    wide_rows = ndi.binary_closing(wide_rows, structure=np.ones(max(5, int(round(0.006 * h))), dtype=bool))
    wide_runs = _runs_1d(wide_rows)

    # The relevant upper reference is the lowest sustained wide bright band in
    # the upper half of the frame.  It may not be the first bright band because
    # the ruler/illuminator can appear above it.
    min_band_len = max(8, int(round(0.010 * h)))
    top_bands = [(a, b, n) for a, b, n in wide_runs if n >= min_band_len and a < 0.50 * h]
    if not top_bands:
        return None
    top_band = max(top_bands, key=lambda z: z[1])
    search0 = int(min(h - 1, top_band[1]))

    # Bottom bright band is helpful but optional; dark cores can extend almost
    # to the bottom of the frame.  Use the first sustained wide band after the
    # core-length region, otherwise keep the lower frame available.
    bottom_bands = [(a, b, n) for a, b, n in wide_runs if n >= max(3, int(round(0.004 * h))) and a > 0.58 * h]
    search1 = int(bottom_bands[0][0]) if bottom_bands else int(round(0.985 * h))
    if search1 <= search0 + max(80, int(cfg.min_height_frac * h)):
        search1 = int(round(0.985 * h))
    if search1 <= search0 + max(80, int(cfg.min_height_frac * h)):
        return None

    # Foreground evidence: low-intensity threshold above black rails/background
    # plus high-frequency texture.  This keeps very dark bubble-poor cores from
    # collapsing to only their brightest internal streaks.
    region = xs[search0:search1, :]
    rvals = region[np.isfinite(region)]
    if rvals.size < 100:
        return None
    try:
        q05, q50 = [float(v) for v in np.nanquantile(rvals, [0.05, 0.50])]
    except Exception:
        return None
    bg_thr = max(0.030, min(0.35, q05 + 0.35 * max(0.02, q50 - q05)))

    tex = _texture_image(x, finite, cfg)
    tex = np.where(np.isfinite(tex), tex, 0.0).astype(np.float32)
    tvals = tex[search0:search1, :][np.isfinite(tex[search0:search1, :])]
    try:
        tex_thr = float(np.nanquantile(tvals, 0.68)) if tvals.size else 1.0
    except Exception:
        tex_thr = 1.0

    fg = finite & ((xs >= bg_thr) | (tex >= tex_thr))
    # Do not allow the bright reference bands themselves to drive the rectangle.
    fg[wide_rows, :] = False
    # One-pixel colored QA overlays do not exist in production source images,
    # but this closing also stabilizes ragged core outlines in real data.
    fg = ndi.binary_closing(fg, structure=np.ones((5, 5), dtype=bool))

    band = fg[search0:search1, :]
    if band.size == 0:
        return None
    col_frac = band.mean(axis=0)
    col_s = ndi.gaussian_filter1d(col_frac.astype(np.float32), sigma=max(2.0, w / 120.0))
    try:
        cthr = max(0.045, float(np.nanquantile(col_s, 0.55)))
    except Exception:
        cthr = 0.045
    cm = col_s >= cthr
    cm = ndi.binary_closing(cm, structure=np.ones(max(3, int(round(0.025 * w))), dtype=bool))
    min_cw = int(max(cfg.min_width_frac * w, 0.16 * w, 24))
    max_cw = int(min(cfg.max_width_frac * w, 0.88 * w))
    cruns = [(a, b, n) for a, b, n in _runs_1d(cm) if n >= min_cw and n <= max_cw]
    if not cruns:
        # Fallback to active-column quantiles only if they imply a plausible
        # broad object; otherwise let the older detectors try.
        active = np.where(col_s >= max(0.035, float(np.nanquantile(col_s, 0.65))))[0]
        if active.size < min_cw:
            return None
        c0_raw = int(np.floor(np.nanquantile(active, 0.02)))
        c1_raw = int(np.ceil(np.nanquantile(active, 0.98))) + 1
        if c1_raw - c0_raw < min_cw or c1_raw - c0_raw > max_cw:
            return None
    else:
        # Prefer the longest physically plausible run, with a weak bonus for
        # high evidence.  This prevents a narrow internal streak from winning.
        target = 0.50 * float(w)
        def cscore(run: tuple[int, int, int]) -> float:
            a, b, n = run
            mean = float(np.nanmean(col_s[a:b])) if b > a else 0.0
            width_bonus = 1.0 - abs(float(n) - target) / max(target, 1.0)
            return 3.0 * float(n) / max(w, 1) + mean + 0.25 * width_bonus
        c0_raw, c1_raw, _ = max(cruns, key=cscore)

    if c1_raw <= c0_raw + 5:
        return None

    row_frac = fg[:, c0_raw:c1_raw].mean(axis=1)
    row_s = ndi.gaussian_filter1d(row_frac.astype(np.float32), sigma=max(2.0, h / 300.0))
    rseg = row_s[search0:search1]
    if rseg.size < 10 or not np.isfinite(rseg).any():
        return None
    try:
        rthr = max(0.035, min(0.18, float(np.nanquantile(rseg, 0.35))))
    except Exception:
        rthr = 0.05
    rm = np.zeros(h, dtype=bool)
    rm[search0:search1] = row_s[search0:search1] >= rthr
    rm = ndi.binary_closing(rm, structure=np.ones(max(7, int(round(0.020 * h))), dtype=bool))
    rruns = [(a, b, n) for a, b, n in _runs_1d(rm) if n >= max(80, int(cfg.min_height_frac * h))]
    if not rruns:
        return None
    # Prefer the longest run below the upper reference, not the strongest short
    # streak.  This is the core body in this acquisition geometry.
    r0_raw, r1_raw, _ = max(rruns, key=lambda z: z[2])

    # Keep the top at or below the reference-band bottom.  For diagonal cuts the
    # first rows can occupy only part of the width; the permissive row threshold
    # above intentionally includes those partial rows.
    row0 = max(search0, int(r0_raw) - int(cfg.margin_rows_px))
    row1 = min(search1, int(r1_raw) + int(cfg.margin_rows_px))
    col0 = max(0, int(c0_raw) - int(cfg.margin_cols_px))
    col1 = min(w, int(c1_raw) + int(cfg.margin_cols_px))

    bh = row1 - row0
    bw = col1 - col0
    if bh < cfg.min_height_frac * h or bw < cfg.min_width_frac * w or bw > cfg.max_width_frac * w:
        return None
    if row1 <= row0 or col1 <= col0:
        return None

    mask = np.zeros((h, w), dtype=bool)
    mask[row0:row1, col0:col1] = True
    inside = xs[row0:row1, col0:col1]
    info = {
        "candidate_feature": "reference_bounded_foreground",
        "candidate_polarity": "foreground_or_texture_between_reference_bands",
        "candidate_score": float(np.nanmean(row_s[row0:row1]) + np.nanmean(col_s[col0:col1])),
        "candidate_bbox_row0": int(r0_raw),
        "candidate_bbox_row1": int(r1_raw),
        "candidate_bbox_col0": int(c0_raw),
        "candidate_bbox_col1": int(c1_raw),
        "candidate_height_frac": float(bh / max(h, 1)),
        "candidate_width_frac": float(bw / max(w, 1)),
        "candidate_area_frac": float((bh * bw) / max(h * w, 1)),
        "candidate_dark_threshold": float(bg_thr),
        "candidate_texture_threshold": float(tex_thr),
        "candidate_col_threshold": float(cthr),
        "candidate_row_threshold": float(rthr),
        "reference_white_threshold": float(white_thr),
        "reference_upper_band_row0": int(top_band[0]),
        "reference_upper_band_row1": int(top_band[1]),
        "reference_search_row0": int(search0),
        "reference_search_row1": int(search1),
        "reference_wide_row_count": int(np.count_nonzero(wide_rows)),
        "candidate_intensity_median_inside": float(np.nanmedian(inside)) if inside.size else 0.0,
    }
    return (row0, row1, col0, col1), mask, info

def _detect_by_foreground_row_runs(x: np.ndarray, finite: np.ndarray, cfg: CoreAOIConfig) -> tuple[tuple[int, int, int, int], np.ndarray, dict[str, Any]] | None:
    """Detect the core from row-wise foreground/background edges.

    July scanner frames have a stable geometry: the ice core is the longest
    vertical block of rows where a non-background run has a realistic core
    width.  Bright calibration/holder stripes are rejected because their
    foreground run is too wide, while black side rails/background are rejected
    because they stay below the dark-background threshold.  This is deliberately
    used before texture projection: bubble texture is useful inside the core,
    but it can shift the AOI toward a textured edge or include bright horizontal
    stripes.
    """
    h, w = x.shape
    if h < 50 or w < 50 or not np.any(finite):
        return None

    # Use a lightly smoothed intensity image for stable left/right edges, not
    # the high-pass texture image.  Keep NaNs outside finite pixels.
    med = float(np.nanmedian(x[finite])) if np.any(finite) else 0.0
    fill = np.where(np.isfinite(x), x, med).astype(np.float32)
    xs = ndi.gaussian_filter(fill, sigma=(1.0, 2.0))
    xs = np.where(finite, xs, np.nan)

    # Edge-run detection can reject full-width calibration bands by width, so it
    # should not ignore as much of the top frame as the texture-projection
    # fallback. Some July sections have the core starting high in the frame.
    edge_top_ignore_frac = min(max(0.0, cfg.texture_projection_top_ignore_frac), 0.12)
    rt0 = int(round(edge_top_ignore_frac * h))
    rt1 = int(round((1.0 - max(0.0, min(0.40, cfg.texture_projection_bottom_ignore_frac))) * h))
    if rt1 <= rt0 + max(50, int(cfg.min_height_frac * h)):
        rt0, rt1 = 0, h
    region = xs[rt0:rt1, :]
    vals = region[np.isfinite(region)]
    if vals.size < 100:
        return None

    # Background is the dark tray/air around the core.  A low, robust threshold
    # separates that background from ice/holder foreground without relying on
    # absolute exposure.  The clamp avoids being pulled into bright white bands.
    try:
        q05, q20, q50 = [float(v) for v in np.nanquantile(vals, [0.05, 0.20, 0.50])]
    except Exception:
        return None
    dark_thr = max(0.055, min(0.30, q20 + 0.08 * max(0.5, q50 - q05 + 0.5)))

    min_w = int(max(cfg.min_width_frac * w, 0.12 * w, 20))
    # Some lab frames place the physical core across roughly 70-75% of the image.
    # The older 0.65/0.67 cap made the true silhouette ineligible and forced the
    # texture fallback to select a narrow internal strip.  Keep only near-full-
    # frame holder/calibration bands outside the plausible core-width range.
    max_w = int(max(min_w + 1, min(cfg.max_width_frac * w, 0.90 * w)))
    target_w = int(max(min_w, min(max_w, 0.58 * w)))
    close_w = max(3, int(round(0.018 * w)))
    all_row_run_widths = _row_max_run_widths(xs, dark_thr, close_w)
    row_has = np.zeros(h, dtype=bool)
    chosen_rows: list[int] = []
    chosen_lefts: list[int] = []
    chosen_rights: list[int] = []
    chosen_scores: list[float] = []

    for r in range(rt0, rt1):
        row = xs[r, :]
        if not np.isfinite(row).any():
            continue
        m = np.isfinite(row) & (row >= dark_thr)
        if close_w > 1:
            m = ndi.binary_closing(m, structure=np.ones(close_w, dtype=bool))
        runs = _runs_1d(m)
        candidates: list[tuple[float, int, int, int]] = []
        for a, b, n in runs:
            if n < min_w or n > max_w:
                continue
            # Prefer realistic core width, dark side margins, and non-central
            # penalties only weakly; cores can be offset in the scanner lane.
            inside = row[a:b]
            mean_inside = float(np.nanmean(inside)) if inside.size else 0.0
            left = row[max(0, a - max(8, int(0.04 * w))):a]
            right = row[b:min(w, b + max(8, int(0.04 * w)))]
            left_med = float(np.nanmedian(left)) if left.size and np.isfinite(left).any() else 0.0
            right_med = float(np.nanmedian(right)) if right.size and np.isfinite(right).any() else 0.0
            width_score = 1.0 - abs(n - target_w) / max(target_w, 1)
            width_score = max(-1.0, min(1.0, width_score))
            # Calibration/holder bands are smooth and often too bright; the row
            # must have some within-run texture/contrast to be core-like.
            local_std = float(np.nanstd(inside)) if inside.size else 0.0
            edge_dark = max(0.0, mean_inside - 0.5 * (left_med + right_med))
            score = 1.8 * width_score + 1.2 * edge_dark + 0.8 * local_std + 0.15 * mean_inside
            candidates.append((float(score), int(a), int(b), int(n)))
        if candidates:
            candidates.sort(reverse=True)
            score, a, b, n = candidates[0]
            row_has[r] = True
            chosen_rows.append(int(r)); chosen_lefts.append(int(a)); chosen_rights.append(int(b)); chosen_scores.append(float(score))

    if not chosen_rows:
        return None

    # Close only modest vertical gaps so the top/bottom calibration bars do not
    # get bridged into the core interval.
    close_h = max(5, int(round(0.015 * h)))
    row_closed = ndi.binary_closing(row_has, structure=np.ones(close_h, dtype=bool))
    row_runs = []
    min_h = int(max(cfg.min_height_frac * h, 80))
    for a, b, n in _runs_1d(row_closed):
        if n < min_h:
            continue
        # Count actual valid core-like rows within the closed interval.
        count = int(row_has[a:b].sum())
        if count < max(20, int(0.35 * n)):
            continue
        row_runs.append((count, n, int(a), int(b)))
    if not row_runs:
        return None
    row_runs.sort(reverse=True)
    _, _, r0_raw, r1_raw = row_runs[0]

    row_arr = np.asarray(chosen_rows, dtype=int)
    left_arr = np.asarray(chosen_lefts, dtype=float)
    right_arr = np.asarray(chosen_rights, dtype=float)
    score_arr = np.asarray(chosen_scores, dtype=float)
    keep = (row_arr >= r0_raw) & (row_arr < r1_raw)
    if keep.sum() < 10:
        return None

    # Remove per-row edge outliers by width and center before summarizing the
    # final rectangle.  Quantiles make the result insensitive to ragged core ends.
    widths = right_arr[keep] - left_arr[keep]
    centers = 0.5 * (right_arr[keep] + left_arr[keep])
    med_w = float(np.nanmedian(widths))
    med_c = float(np.nanmedian(centers))
    good = keep.copy()
    idx = np.where(keep)[0]
    good_idx = (np.abs(widths - med_w) <= max(30.0, 0.25 * med_w)) & (np.abs(centers - med_c) <= max(30.0, 0.20 * w))
    if good_idx.sum() >= 10:
        good[:] = False
        good[idx[good_idx]] = True
    else:
        good = keep

    lvals = left_arr[good]
    rvals = right_arr[good]
    if lvals.size < 10 or rvals.size < 10:
        return None
    c0_raw = int(np.floor(np.nanquantile(lvals, 0.08)))
    c1_raw = int(np.ceil(np.nanquantile(rvals, 0.92)))

    # Detect the bright horizontal calibration target below the core from the
    # full-row foreground-width profile.  This may either trim a short-core AOI
    # that included the stripe or extend a long-core AOI that stopped before its
    # tail.
    stripe_start, stripe_info = _find_bottom_calibration_stripe_start(
        all_row_run_widths, r0_raw, r1_raw, med_w, w
    )
    top_core_start, top_holder_info = _find_top_core_start_after_wide_holder(
        all_row_run_widths, r0_raw, r1_raw, med_w, w
    )

    # Trim smooth full-width holder/illumination stripes at the top/bottom of
    # the candidate using a very permissive texture-in-column test.  This is not
    # used to find columns (to avoid left/right texture bias); it only trims the
    # vertical interval after edge columns have been established.
    trim_r0, trim_r1 = int(r0_raw), int(r1_raw)
    try:
        tex = _texture_image(x, finite, cfg)
        if c1_raw > c0_raw + 5 and r1_raw > r0_raw + 20:
            row_tex = np.nanpercentile(tex[:, max(0, c0_raw):min(w, c1_raw)], 60, axis=1)
            row_tex = ndi.gaussian_filter1d(row_tex.astype(np.float32), sigma=max(5.0, h / 250.0))
            seg = row_tex[r0_raw:r1_raw]
            if seg.size and np.isfinite(seg).any():
                thr_tex = float(np.nanquantile(seg[np.isfinite(seg)], 0.10))
                tm = np.zeros(h, dtype=bool)
                tm[r0_raw:r1_raw] = np.isfinite(row_tex[r0_raw:r1_raw]) & (row_tex[r0_raw:r1_raw] >= thr_tex)
                # Core texture may have small gaps, but holder stripes should
                # not be bridged across large vertical intervals.
                tm = _close_1d(tm, max(5, int(round(0.08 * h))))
                best_trim: tuple[int, int, int] | None = None
                for a, b, n in _runs_1d(tm):
                    ov = max(0, min(b, r1_raw) - max(a, r0_raw))
                    if ov <= 0:
                        continue
                    if n < max(min_h, int(0.45 * (r1_raw - r0_raw))):
                        continue
                    if best_trim is None or ov > best_trim[2]:
                        best_trim = (int(a), int(b), int(ov))
                if best_trim is not None:
                    trim_r0 = max(r0_raw, best_trim[0])
                    trim_r1 = min(r1_raw, best_trim[1])
    except Exception:
        trim_r0, trim_r1 = int(r0_raw), int(r1_raw)

    if top_core_start is not None:
        # A sustained wide-holder -> core-width transition is a stronger cue
        # than texture continuity, which can bridge an illuminated holder into
        # the bubble-rich core.  Preserve enough height for a valid core AOI.
        if int(top_core_start) < trim_r1 - min_h:
            trim_r0 = max(int(trim_r0), int(top_core_start))

    if stripe_start is not None:
        # The calibration stripe is a stronger scanner-geometry cue than the
        # texture trim.  It can move the bottom both upward (remove stripe) and
        # downward (recover a long tail missed by row-run acceptance).
        min_bottom = trim_r0 + max(min_h, int(0.30 * h))
        if int(stripe_start) > min_bottom:
            trim_r1 = int(stripe_start)

    # For this edge-based AOI, avoid the large texture margin.  The goal is
    # core-only AOI; metadata/manual PxDimensions can add padding explicitly.
    edge_margin_rows = max(0, min(int(cfg.margin_rows_px), 3))
    edge_margin_cols = max(0, min(int(cfg.margin_cols_px), 5))
    row0 = max(0, trim_r0 - edge_margin_rows)
    # Do not pad into a detected calibration stripe.  When no stripe was found,
    # retain the small conservative bottom margin used by the original AOI path.
    row1 = min(h, trim_r1 if stripe_start is not None else trim_r1 + edge_margin_rows)
    col0 = max(0, c0_raw - edge_margin_cols)
    col1 = min(w, c1_raw + edge_margin_cols)

    bh = row1 - row0
    bw = col1 - col0
    if bh < cfg.min_height_frac * h or bw < cfg.min_width_frac * w or bw > cfg.max_width_frac * w:
        return None
    if row1 <= row0 or col1 <= col0:
        return None

    mask = np.zeros((h, w), dtype=bool)
    mask[row0:row1, col0:col1] = True
    inside = xs[row0:row1, col0:col1]
    info = {
        "candidate_feature": "foreground_row_runs",
        "candidate_polarity": "bright_over_dark_background",
        "candidate_score": float(np.nanmedian(score_arr[good])) if np.any(good) else 0.0,
        "candidate_bbox_row0": int(r0_raw),
        "candidate_bbox_row1": int(r1_raw),
        "candidate_bbox_col0": int(c0_raw),
        "candidate_bbox_col1": int(c1_raw),
        "candidate_height_frac": float(bh / max(h, 1)),
        "candidate_width_frac": float(bw / max(w, 1)),
        "candidate_area_frac": float((bh * bw) / max(h * w, 1)),
        "candidate_dark_threshold": float(dark_thr),
        "candidate_valid_row_count": int(row_has[r0_raw:r1_raw].sum()),
        "candidate_edge_median_width_px": float(med_w),
        "candidate_edge_median_center_px": float(med_c),
        "candidate_trimmed_row0": int(trim_r0),
        "candidate_trimmed_row1": int(trim_r1),
        "candidate_intensity_median_inside": float(np.nanmedian(inside)) if inside.size else 0.0,
        **top_holder_info,
        **stripe_info,
    }
    return (row0, row1, col0, col1), mask, info


def _detect_by_texture_projection(x: np.ndarray, finite: np.ndarray, cfg: CoreAOIConfig) -> tuple[tuple[int, int, int, int], np.ndarray, dict[str, Any]] | None:
    """Detect the core rectangle from texture projections.

    The scanner frame has smooth tray/label regions and a bubble-rich core body.
    This method is intentionally different from connected components: it
    collapses high-frequency texture to column/row profiles and finds the
    dominant vertical textured rectangle.  It is meant for missing-PxDimensions
    lab operation; metadata/manual AOI still take precedence.
    """
    h, w = x.shape
    if h < 20 or w < 20 or not np.any(finite):
        return None
    tex = _texture_image(x, finite, cfg)
    tex = np.where(np.isfinite(tex), tex, 0.0).astype(np.float32)

    rt0 = int(round(max(0.0, min(0.80, cfg.texture_projection_top_ignore_frac)) * h))
    rt1 = int(round((1.0 - max(0.0, min(0.40, cfg.texture_projection_bottom_ignore_frac))) * h))
    if rt1 <= rt0 + max(20, int(cfg.min_height_frac * h)):
        rt0, rt1 = 0, h
    search = tex[rt0:rt1, :]
    if search.size == 0:
        return None

    # Column score: robust high percentile keeps sparse bright bubbles while
    # rejecting broad smooth illumination bands.
    col_score = np.nanpercentile(search, 78, axis=0)
    col_score = ndi.gaussian_filter1d(col_score.astype(np.float32), sigma=max(2.0, w / 180.0))
    min_cw = int(max(cfg.texture_projection_min_col_width_frac * w, cfg.min_width_frac * w, 20))
    max_cw = int(max(min_cw, min(cfg.max_width_frac * w, 0.80 * w)))
    target_cw = int(max(min_cw, min(max_cw, cfg.texture_projection_target_width_frac * w)))
    crun = _best_projection_run(col_score, min_len=min_cw, max_len=max_cw, target_len=target_cw)
    if crun is None:
        return None
    c0, c1 = crun

    # Row score only inside the selected core-width columns.  This removes the
    # ruler/white calibration bands because they do not share the same vertical
    # textured-column footprint as the core body.
    row_band = tex[:, c0:c1]
    if row_band.size == 0:
        return None
    row_score = np.nanpercentile(row_band, 78, axis=1)
    row_score = ndi.gaussian_filter1d(row_score.astype(np.float32), sigma=max(3.0, h / 220.0))
    # Restrict to below the top label/ruler area only for automatic selection;
    # the returned row coordinate is still full-frame.
    row_search = row_score[rt0:rt1]
    min_rh = int(max(cfg.min_height_frac * h, 50))
    max_rh = int(max(min_rh, min(0.95 * h, rt1 - rt0)))
    target_rh = int(max(min_rh, min(max_rh, 0.65 * h)))
    rrun_local = _best_projection_run(row_search, min_len=min_rh, max_len=max_rh, target_len=target_rh)
    if rrun_local is None:
        return None
    r0, r1 = int(rt0 + rrun_local[0]), int(rt0 + rrun_local[1])

    # Clamp and sanity check.
    bh = r1 - r0
    bw = c1 - c0
    if bh < cfg.min_height_frac * h or bw < cfg.min_width_frac * w or bw > cfg.max_width_frac * w:
        return None
    # Require the selected rectangle to be texture-enriched compared with the
    # full frame.  This avoids silently taking a smooth tray slab.
    inside = tex[r0:r1, c0:c1]
    med_in = float(np.nanmedian(inside)) if inside.size else 0.0
    med_all = float(np.nanmedian(tex[finite])) if np.any(finite) else 0.0
    q_in = float(np.nanquantile(inside, 0.80)) if inside.size else 0.0
    q_all = float(np.nanquantile(tex[finite], 0.80)) if np.any(finite) else 0.0
    if (q_in < q_all * 0.95) and (med_in < med_all * 1.05):
        return None

    mask = np.zeros((h, w), dtype=bool)
    mask[r0:r1, c0:c1] = True
    info = {
        "candidate_feature": "texture_projection",
        "candidate_polarity": "bright",
        "candidate_score": float(q_in - q_all + med_in - med_all),
        "candidate_bbox_row0": int(r0),
        "candidate_bbox_row1": int(r1),
        "candidate_bbox_col0": int(c0),
        "candidate_bbox_col1": int(c1),
        "candidate_height_frac": float(bh / max(h, 1)),
        "candidate_width_frac": float(bw / max(w, 1)),
        "candidate_area_frac": float((bh * bw) / max(h * w, 1)),
        "candidate_texture_median_inside": med_in,
        "candidate_texture_median_full": med_all,
        "candidate_texture_q80_inside": q_in,
        "candidate_texture_q80_full": q_all,
    }
    return (r0, r1, c0, c1), mask, info


def detect_core_aoi_from_source(src: np.ndarray, cfg: CoreAOIConfig | None = None) -> Tuple[Tuple[str, str], np.ndarray, Dict[str, Any]]:
    """Detect a rectangular core AOI from a 2-D source image.

    Returns ((roi_rows, roi_cols), mask, info), where ROI strings use Python slice
    syntax in full-frame coordinates: "row0:row1", "col0:col1".
    """
    cfg = cfg or CoreAOIConfig()
    src = np.asarray(src, dtype=np.float32)
    h, w = src.shape
    finite = np.isfinite(src)
    info: Dict[str, Any] = {"core_aoi_algorithm": "reference_bounded_foreground_rc9", "image_height_px": int(h), "image_width_px": int(w), "config": asdict(cfg)}
    if h < 2 or w < 2 or not finite.any():
        mask = finite
        info.update({"status": "fallback_full_frame", "reason": "empty_or_too_small_source"})
        return (f"0:{h}", f"0:{w}"), mask, info

    x = robust_scale01(src, 1, 99.7)
    x[~finite] = np.nan
    if cfg.smooth_sigma_px and cfg.smooth_sigma_px > 0:
        fill = np.where(np.isfinite(x), x, np.nanmedian(x[finite]))
        x_s = ndi.gaussian_filter(fill.astype(np.float32), sigma=float(cfg.smooth_sigma_px))
        x = np.where(finite, x_s, np.nan)

    ref_proj = _detect_by_reference_bounded_foreground(x, finite, cfg)
    if ref_proj is not None:
        (er0, er1, ec0, ec1), emask, einfo = ref_proj
        rect_mask = np.zeros((h, w), dtype=bool)
        rect_mask[er0:er1, ec0:ec1] = True
        info.update(einfo)
        info.update({
            "status": "ok",
            "roi_rows": f"{er0}:{er1}",
            "roi_cols": f"{ec0}:{ec1}",
            "core_row0_full": int(er0),
            "core_row1_full": int(er1),
            "core_col0_full": int(ec0),
            "core_col1_full": int(ec1),
            "core_height_px": int(er1 - er0),
            "core_width_px": int(ec1 - ec0),
            "core_area_rect_px": int((er1 - er0) * (ec1 - ec0)),
            "component_bbox_row0": int(einfo.get("candidate_bbox_row0", er0)),
            "component_bbox_row1": int(einfo.get("candidate_bbox_row1", er1)),
            "component_bbox_col0": int(einfo.get("candidate_bbox_col0", ec0)),
            "component_bbox_col1": int(einfo.get("candidate_bbox_col1", ec1)),
            "projection_detector": "reference_bounded_foreground",
        })
        return (f"{er0}:{er1}", f"{ec0}:{ec1}"), rect_mask, info

    edge_proj = _detect_by_foreground_row_runs(x, finite, cfg)
    if edge_proj is not None:
        (er0, er1, ec0, ec1), emask, einfo = edge_proj
        rect_mask = np.zeros((h, w), dtype=bool)
        rect_mask[er0:er1, ec0:ec1] = True
        info.update(einfo)
        info.update({
            "status": "ok",
            "roi_rows": f"{er0}:{er1}",
            "roi_cols": f"{ec0}:{ec1}",
            "core_row0_full": int(er0),
            "core_row1_full": int(er1),
            "core_col0_full": int(ec0),
            "core_col1_full": int(ec1),
            "core_height_px": int(er1 - er0),
            "core_width_px": int(ec1 - ec0),
            "core_area_rect_px": int((er1 - er0) * (ec1 - ec0)),
            "component_bbox_row0": int(einfo.get("candidate_bbox_row0", er0)),
            "component_bbox_row1": int(einfo.get("candidate_bbox_row1", er1)),
            "component_bbox_col0": int(einfo.get("candidate_bbox_col0", ec0)),
            "component_bbox_col1": int(einfo.get("candidate_bbox_col1", ec1)),
            "projection_detector": "foreground_row_runs",
        })
        return (f"{er0}:{er1}", f"{ec0}:{ec1}"), rect_mask, info

    if bool(cfg.texture_enabled) and bool(cfg.texture_projection_enabled):
        proj = _detect_by_texture_projection(x, finite, cfg)
        if proj is not None:
            (pr0, pr1, pc0, pc1), pmask, pinfo = proj
            row0 = max(0, int(pr0) - int(cfg.margin_rows_px))
            row1 = min(h, int(pr1) + int(cfg.margin_rows_px))
            col0 = max(0, int(pc0) - int(cfg.margin_cols_px))
            col1 = min(w, int(pc1) + int(cfg.margin_cols_px))
            rect_mask = np.zeros((h, w), dtype=bool)
            rect_mask[row0:row1, col0:col1] = True
            info.update(pinfo)
            info.update({
                "status": "ok",
                "roi_rows": f"{row0}:{row1}",
                "roi_cols": f"{col0}:{col1}",
                "core_row0_full": int(row0),
                "core_row1_full": int(row1),
                "core_col0_full": int(col0),
                "core_col1_full": int(col1),
                "core_height_px": int(row1 - row0),
                "core_width_px": int(col1 - col0),
                "core_area_rect_px": int((row1 - row0) * (col1 - col0)),
                "component_bbox_row0": int(pr0),
                "component_bbox_row1": int(pr1),
                "component_bbox_col0": int(pc0),
                "component_bbox_col1": int(pc1),
                "projection_detector": "texture_projection",
            })
            return (f"{row0}:{row1}", f"{col0}:{col1}"), rect_mask, info

    best: tuple[float, np.ndarray, Dict[str, Any]] | None = None

    feature_candidates: list[tuple[str, np.ndarray, bool, tuple[float, ...] | None]] = []
    if bool(cfg.texture_enabled):
        feature_candidates.append(("texture", _texture_image(x, finite, cfg), True, (0.55, 0.65, 0.75, 0.85)))
    feature_candidates.append(("intensity", x, False, None))

    for feature_kind, feat, bright_only, quantiles in feature_candidates:
        for polarity, raw, thr in _candidate_thresholds(feat, finite, bright_only=bright_only, quantiles=quantiles):
            cm0 = _clean_mask(raw, cfg)
            lab, n = ndi.label(cm0)
            if n <= 0:
                continue
            objs = ndi.find_objects(lab)
            sizes = ndi.sum(cm0, lab, index=np.arange(1, n + 1))
            # Evaluate the largest few objects only.
            order = np.argsort(np.asarray(sizes, dtype=float))[::-1][:12]
            for oi in order:
                label_id = int(oi) + 1
                slc = objs[int(oi)]
                if slc is None:
                    continue
                cm = lab == label_id
                bbox = _component_bbox(cm)
                if bbox is None:
                    continue
                score, ci = _score_component(cm, feat, polarity, bbox, cfg, feature_kind=feature_kind)
                if score <= -1e8:
                    continue
                ci["candidate_threshold"] = float(thr)
                if best is None or score > best[0]:
                    best = (score, cm, ci)

    if best is None:
        mask = finite
        info.update({"status": "fallback_full_frame", "reason": "no_acceptable_component"})
        return (f"0:{h}", f"0:{w}"), mask, info

    _, comp, ci = best
    bbox = _component_bbox(comp)
    assert bbox is not None
    br0, br1, bc0, bc1 = bbox

    # Refine rectangle from row/column projections of the selected component.
    sub = comp[br0:br1, bc0:bc1]
    row_frac = sub.mean(axis=1) if sub.size else np.zeros(0)
    col_frac = sub.mean(axis=0) if sub.size else np.zeros(0)
    row_thr = max(0.01, min(float(cfg.projection_presence_frac), float(np.nanmedian(row_frac[row_frac > 0])) * 0.35 if np.any(row_frac > 0) else cfg.projection_presence_frac))
    col_thr = max(0.01, min(float(cfg.projection_presence_frac), float(np.nanmedian(col_frac[col_frac > 0])) * 0.35 if np.any(col_frac > 0) else cfg.projection_presence_frac))
    max_gap_r = max(1, int(round(float(cfg.max_gap_frac) * max(1, br1 - br0))))
    max_gap_c = max(1, int(round(float(cfg.max_gap_frac) * max(1, bc1 - bc0))))
    rmask = _close_1d(row_frac >= row_thr, max_gap_r)
    cmask = _close_1d(col_frac >= col_thr, max_gap_c)
    rr0, rr1, _ = _largest_1d_run(rmask)
    cc0, cc1, _ = _largest_1d_run(cmask)
    row0 = br0 + rr0
    row1 = br0 + rr1
    col0 = bc0 + cc0
    col1 = bc0 + cc1

    # Add conservative margins, but keep inside frame.
    row0 = max(0, int(row0) - int(cfg.margin_rows_px))
    row1 = min(h, int(row1) + int(cfg.margin_rows_px))
    col0 = max(0, int(col0) - int(cfg.margin_cols_px))
    col1 = min(w, int(col1) + int(cfg.margin_cols_px))

    if row1 <= row0 or col1 <= col0:
        row0, row1, col0, col1 = br0, br1, bc0, bc1

    rect_mask = np.zeros((h, w), dtype=bool)
    rect_mask[row0:row1, col0:col1] = True
    info.update(ci)
    info.update({
        "status": "ok",
        "roi_rows": f"{row0}:{row1}",
        "roi_cols": f"{col0}:{col1}",
        "core_row0_full": int(row0),
        "core_row1_full": int(row1),
        "core_col0_full": int(col0),
        "core_col1_full": int(col1),
        "core_height_px": int(row1 - row0),
        "core_width_px": int(col1 - col0),
        "core_area_rect_px": int((row1 - row0) * (col1 - col0)),
        "projection_row_threshold": float(row_thr),
        "projection_col_threshold": float(col_thr),
        "component_bbox_row0": int(br0),
        "component_bbox_row1": int(br1),
        "component_bbox_col0": int(bc0),
        "component_bbox_col1": int(bc1),
    })
    return (f"{row0}:{row1}", f"{col0}:{col1}"), rect_mask, info


def detect_core_aoi_from_cube(cube: np.ndarray, wavelengths_nm: Optional[np.ndarray], det_cfg: BottomDetectorConfig, aoi_cfg: CoreAOIConfig | None = None) -> Tuple[Tuple[str, str], np.ndarray, np.ndarray, Dict[str, Any]]:
    """Build detector source image from cube and detect core AOI."""
    band_idx = choose_bands(cube, wavelengths_nm, det_cfg)
    src, _ = make_source_image(cube, band_idx, det_cfg)
    (roi_rows, roi_cols), mask, info = detect_core_aoi_from_source(src, aoi_cfg)
    info["aoi_selected_band_indices"] = [int(x) for x in band_idx]
    return (roi_rows, roi_cols), mask, src, info


def save_core_aoi_qa(src: np.ndarray, mask: np.ndarray, info: Dict[str, Any], out_png: str | Path) -> None:
    """Save a simple AOI QA image with detected rectangle overlay."""
    out_png = Path(out_png)
    x = robust_scale01(np.asarray(src, dtype=np.float32), 1, 99.7)
    img = Image.fromarray((255 * np.clip(x, 0, 1)).astype(np.uint8)).convert("RGB")
    dr = ImageDraw.Draw(img)
    try:
        r0 = int(info.get("core_row0_full")); r1 = int(info.get("core_row1_full"))
        c0 = int(info.get("core_col0_full")); c1 = int(info.get("core_col1_full"))
        dr.rectangle((c0, r0, c1 - 1, r1 - 1), outline=(255, 0, 0), width=3)
    except Exception:
        pass
    try:
        # Draw component bbox in yellow if available.
        br0 = int(info.get("component_bbox_row0")); br1 = int(info.get("component_bbox_row1"))
        bc0 = int(info.get("component_bbox_col0")); bc1 = int(info.get("component_bbox_col1"))
        dr.rectangle((bc0, br0, bc1 - 1, br1 - 1), outline=(255, 255, 0), width=1)
    except Exception:
        pass
    out_png.parent.mkdir(parents=True, exist_ok=True)
    img.save(out_png)


def parse_roi_slice(text: str | None, n: int) -> Tuple[int, int]:
    if not text:
        return 0, int(n)
    a, b = str(text).split(":", 1)
    start = int(a) if a.strip() else 0
    stop = int(b) if b.strip() else int(n)
    start = max(0, min(int(n), start))
    stop = max(start, min(int(n), stop))
    return start, stop
