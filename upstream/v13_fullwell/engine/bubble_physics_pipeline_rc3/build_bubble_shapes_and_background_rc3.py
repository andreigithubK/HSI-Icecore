#!/usr/bin/env python3
r"""
build_bubble_shapes_and_background_rc3.py

Center-attached bubble morphology plus RC3 Telea+smooth background products.

RC3 performance policy:
- compute the legacy smooth/background image;
- compute OpenCV Telea hole inpainting;
- do not compute other inpainting/background families in the normal workflow.
"""

from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path
from typing import Optional, Tuple

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import (
    gaussian_filter,
    binary_dilation,
    binary_erosion,
    label as nd_label,
)

try:
    import cv2  # type: ignore
    HAVE_CV2 = True
except Exception:
    cv2 = None
    HAVE_CV2 = False

FWHM_FACTOR = 2.354820045


def _now_s() -> float:
    return time.perf_counter()


def _log_shape(message: str) -> None:
    print(f"[shape {time.strftime('%H:%M:%S')}] {message}", flush=True)



# -----------------------------------------------------------------------------
# IO and coordinate utilities
# -----------------------------------------------------------------------------


def read_gray(path: Path) -> np.ndarray:
    return np.asarray(Image.open(path).convert("L"), dtype=np.float32)


def first_existing(df: pd.DataFrame, names) -> Optional[str]:
    lower = {c.lower(): c for c in df.columns}
    for n in names:
        if n in df.columns:
            return n
        if n.lower() in lower:
            return lower[n.lower()]
    return None


def resolve_center_columns(df: pd.DataFrame) -> Tuple[str, str]:
    row_names = [
        "centroid_row_px", "row_px", "peak_row_px", "spot_row_px",
        "center_row_px", "centroid_y_px", "y_px", "row", "y",
        "center_row", "centroid_y", "peak_row", "spot_row",
    ]
    col_names = [
        "centroid_col_px", "col_px", "peak_col_px", "spot_col_px",
        "center_col_px", "centroid_x_px", "x_px", "col", "column", "x",
        "center_col", "centroid_x", "peak_col", "spot_col",
    ]
    r = first_existing(df, row_names)
    c = first_existing(df, col_names)
    if r is None or c is None:
        raise ValueError("Could not resolve center columns. First columns: " + ", ".join(map(str, df.columns[:80])))
    return r, c


def parse_range(text: Optional[str]) -> Optional[Tuple[int, int]]:
    if not text:
        return None
    a, b = text.replace(",", ":").split(":", 1)
    return int(float(a)), int(float(b))


def parse_pxdimensions(value: str) -> Tuple[int, int, int, int]:
    txt = "" if value is None else str(value).strip()
    if not txt or txt.lower() == "nan":
        raise ValueError(f"Missing PxDimensions: {value!r}")
    vals = [int(float(v.strip())) for v in txt.replace(";", ",").split(",") if v.strip()]
    if len(vals) != 4:
        raise ValueError(f"Bad PxDimensions: {value!r}")
    return vals[0], vals[1], vals[2], vals[3]


def roi_from_metadata(metadata_csv: Path, data_id: str) -> Tuple[Tuple[int, int], Tuple[int, int]]:
    meta = pd.read_csv(metadata_csv)
    hit = meta[meta["DataID"].astype(str).eq(str(data_id))]
    if hit.empty:
        raise ValueError(f"DataID={data_id!r} not found in {metadata_csv}")
    r0, r1, c0, c1 = parse_pxdimensions(hit.iloc[0]["PxDimensions"])
    return (r0, r1), (c0, c1)


def in_image_fraction(row, col, h, w) -> float:
    m = np.isfinite(row) & np.isfinite(col)
    if m.sum() == 0:
        return 0.0
    inside = m & (row >= 0) & (row < h) & (col >= 0) & (col < w)
    return float(inside.sum() / m.sum())


def transform_centers(df: pd.DataFrame, row_col: str, col_col: str, h: int, w: int,
                      coord_mode: str, roi_rows=None, roi_cols=None):
    row = pd.to_numeric(df[row_col], errors="coerce").to_numpy(dtype=float)
    col = pd.to_numeric(df[col_col], errors="coerce").to_numpy(dtype=float)
    f_image = in_image_fraction(row, col, h, w)

    if roi_rows is not None and roi_cols is not None:
        rh = max(1, roi_rows[1] - roi_rows[0])
        cw = max(1, roi_cols[1] - roi_cols[0])
        sy = h / rh
        sx = w / cw
        row_full = (row - roi_rows[0]) * sy
        col_full = (col - roi_cols[0]) * sx
        f_full = in_image_fraction(row_full, col_full, h, w)
    else:
        row_full = row.copy()
        col_full = col.copy()
        sx = sy = 1.0
        f_full = f_image

    if coord_mode == "image":
        used, row_use, col_use = "image", row, col
    elif coord_mode == "full":
        used, row_use, col_use = "full", row_full, col_full
    else:
        if f_full > f_image + 0.05:
            used, row_use, col_use = "full", row_full, col_full
        else:
            used, row_use, col_use = "image", row, col

    diag = {"f_image": f_image, "f_full": f_full, "scale_x": sx, "scale_y": sy}
    return row_use, col_use, used, diag


# -----------------------------------------------------------------------------
# Image helpers
# -----------------------------------------------------------------------------


def disk_footprint(radius: int) -> np.ndarray:
    radius = int(max(1, radius))
    yy, xx = np.indices((2 * radius + 1, 2 * radius + 1))
    return (yy - radius) ** 2 + (xx - radius) ** 2 <= radius ** 2


def save_scaled_png(arr: np.ndarray, path: Path, p_lo=1, p_hi=99.7, nan_value=0):
    path.parent.mkdir(parents=True, exist_ok=True)
    x = np.asarray(arr, dtype=float).copy()
    finite = np.isfinite(x)
    if not finite.any():
        out = np.zeros(x.shape, dtype=np.uint8)
    else:
        lo, hi = np.nanpercentile(x[finite], [p_lo, p_hi])
        if hi <= lo:
            lo, hi = np.nanmin(x[finite]), np.nanmax(x[finite])
        if hi <= lo:
            out = np.zeros(x.shape, dtype=np.uint8)
        else:
            x[~finite] = nan_value
            y = np.clip((x - lo) / (hi - lo), 0, 1)
            out = (255 * y).astype(np.uint8)
    Image.fromarray(out).save(path)


def save_mask_png(mask: np.ndarray, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray((mask.astype(np.uint8) * 255)).save(path)


def scaled_uint8(arr: np.ndarray, p_lo=1, p_hi=99.7, nan_value=0) -> np.ndarray:
    x = np.asarray(arr, dtype=float).copy()
    finite = np.isfinite(x)
    if not finite.any():
        return np.zeros(x.shape, dtype=np.uint8)
    lo, hi = np.nanpercentile(x[finite], [p_lo, p_hi])
    if hi <= lo:
        lo, hi = np.nanmin(x[finite]), np.nanmax(x[finite])
    if hi <= lo:
        return np.zeros(x.shape, dtype=np.uint8)
    x[~finite] = nan_value
    y = np.clip((x - lo) / (hi - lo), 0, 1)
    return (255 * y).astype(np.uint8)


def binary_outline(mask_local: np.ndarray) -> np.ndarray:
    if mask_local.sum() == 0:
        return np.zeros_like(mask_local, dtype=bool)
    er = binary_erosion(mask_local, structure=np.ones((3, 3), dtype=bool), border_value=0)
    return mask_local & ~er


def save_overlay_png(base_image: np.ndarray, outline_mask: np.ndarray, path: Path,
                     p_lo: float = 1, p_hi: float = 99.7, rgb=(255, 0, 0)):
    path.parent.mkdir(parents=True, exist_ok=True)
    g = scaled_uint8(base_image, p_lo=p_lo, p_hi=p_hi)
    rgb_img = np.stack([g, g, g], axis=-1)
    m = outline_mask.astype(bool)
    rgb_img[m, 0] = rgb[0]
    rgb_img[m, 1] = rgb[1]
    rgb_img[m, 2] = rgb[2]
    Image.fromarray(rgb_img).save(path)


def ellipse_mask(shape, center_r, center_c, radius_r, radius_c, angle_deg=0.0):
    h, w = shape
    yy, xx = np.indices(shape)
    dx = xx - center_c
    dy = yy - center_r
    th = math.radians(angle_deg)
    ct, st = math.cos(th), math.sin(th)
    xr = ct * dx + st * dy
    yr = -st * dx + ct * dy
    return (xr / max(radius_c, 1e-6)) ** 2 + (yr / max(radius_r, 1e-6)) ** 2 <= 1


# -----------------------------------------------------------------------------
# Component selection and shape measurement
# -----------------------------------------------------------------------------


def robust_ring_threshold(resid: np.ndarray, pr: float, pc: float, inner: float, outer: float,
                          k: float, alpha_peak: float):
    yy, xx = np.indices(resid.shape)
    rr = np.sqrt((yy - pr) ** 2 + (xx - pc) ** 2)
    ring = (rr >= inner) & (rr <= outer) & np.isfinite(resid)
    vals = resid[ring]
    if vals.size < 20:
        vals = resid[np.isfinite(resid)]
    if vals.size == 0:
        return np.nan, np.nan, np.nan, np.nan
    med = float(np.median(vals))
    mad = float(np.median(np.abs(vals - med)))
    rstd = 1.4826 * mad if mad > 0 else float(np.nanstd(vals))
    r = int(np.clip(round(pr), 0, resid.shape[0] - 1))
    c = int(np.clip(round(pc), 0, resid.shape[1] - 1))
    local_peak = float(np.nanmax(resid[max(0, r - 1):min(resid.shape[0], r + 2),
                                      max(0, c - 1):min(resid.shape[1], c + 2)]))
    t_noise = med + k * max(rstd, 1e-6)
    t_peak = med + alpha_peak * max(0.0, local_peak - med)
    return max(t_noise, t_peak), med, rstd, local_peak


def fallback_radii_from_record(record: pd.Series, fallback_radius_px: float, fallback_scale: float):
    candidates = [
        ("photutils_fwhm_major_px", "photutils_fwhm_minor_px", "photutils_orientation_deg"),
        ("spot_moment_fwhm_major_px", "spot_moment_fwhm_minor_px", "spot_moment_orientation_deg"),
        ("spot_hessian_fwhm_major_px", "spot_hessian_fwhm_minor_px", "spot_hessian_orientation_deg"),
        ("major_axis_px", "minor_axis_px", "orientation_deg"),
    ]
    for maj, minr, ang in candidates:
        if maj in record.index and minr in record.index:
            a = pd.to_numeric(record.get(maj), errors="coerce")
            b = pd.to_numeric(record.get(minr), errors="coerce")
            if np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0:
                angle = pd.to_numeric(record.get(ang, 0.0), errors="coerce") if ang in record.index else 0.0
                if not np.isfinite(angle):
                    angle = 0.0
                return 0.5 * float(a) * fallback_scale, 0.5 * float(b) * fallback_scale, float(angle)
    return float(fallback_radius_px), float(fallback_radius_px), 0.0


def binary_perimeter(mask_local: np.ndarray) -> int:
    if mask_local.sum() == 0:
        return 0
    er = binary_erosion(mask_local, structure=np.ones((3, 3), dtype=bool), border_value=0)
    return int((mask_local & ~er).sum())


def measure_mask_shape(mask_local: np.ndarray, resid_patch: np.ndarray, global_r0: int, global_c0: int,
                       detector_row: float, detector_col: float, pixel_size_um: float,
                       status: str, threshold: float, local_bg_median: float, local_bg_std: float, local_peak: float):
    rows, cols = np.where(mask_local)
    area_px = int(mask_local.sum())
    p_mm = pixel_size_um / 1000.0

    base = {
        "component_status": status,
        "component_area_px": area_px,
        "component_area_mm2": area_px * p_mm * p_mm,
        "component_eq_diameter_px": 2.0 * math.sqrt(area_px / math.pi) if area_px > 0 else np.nan,
        "component_eq_diameter_mm": 2.0 * math.sqrt(area_px * p_mm * p_mm / math.pi) if area_px > 0 else np.nan,
        "component_threshold": threshold,
        "component_local_bg_median": local_bg_median,
        "component_local_bg_std": local_bg_std,
        "component_local_peak_residual": local_peak,
    }

    if area_px == 0:
        base.update({
            "component_centroid_row_px": np.nan,
            "component_centroid_col_px": np.nan,
            "component_center_shift_px": np.nan,
            "component_axis_major_px": np.nan,
            "component_axis_minor_px": np.nan,
            "component_axis_major_mm": np.nan,
            "component_axis_minor_mm": np.nan,
            "component_moment_fwhm_major_px": np.nan,
            "component_moment_fwhm_minor_px": np.nan,
            "component_elongation": np.nan,
            "component_orientation_deg": np.nan,
            "component_circularity": np.nan,
            "component_bbox_fill": np.nan,
            "component_integrated_residual": np.nan,
            "component_mean_residual": np.nan,
            "component_quality_class": "E_empty",
        })
        return base

    weights = np.clip(resid_patch[mask_local], 0.0, None).astype(float)
    if not np.isfinite(weights).all() or weights.sum() <= 0:
        weights = np.ones(area_px, dtype=float)
    sw = float(weights.sum())

    y = rows.astype(float)
    x = cols.astype(float)
    cy = float(np.sum(weights * y) / sw)
    cx = float(np.sum(weights * x) / sw)
    dy = y - cy
    dx = x - cx
    cov_xx = float(np.sum(weights * dx * dx) / sw)
    cov_yy = float(np.sum(weights * dy * dy) / sw)
    cov_xy = float(np.sum(weights * dx * dy) / sw)
    cov = np.array([[cov_xx, cov_xy], [cov_xy, cov_yy]], dtype=float)
    vals, vecs = np.linalg.eigh(cov)
    order = np.argsort(vals)[::-1]
    vals = np.maximum(vals[order], 0)
    vecs = vecs[:, order]
    sigma_major = math.sqrt(vals[0])
    sigma_minor = math.sqrt(vals[1])

    axis_major_px = 4.0 * sigma_major
    axis_minor_px = 4.0 * sigma_minor
    fwhm_major_px = FWHM_FACTOR * sigma_major
    fwhm_minor_px = FWHM_FACTOR * sigma_minor
    elong = axis_major_px / axis_minor_px if axis_minor_px > 0 else np.nan
    angle = math.degrees(math.atan2(vecs[1, 0], vecs[0, 0]))

    global_cy = global_r0 + cy
    global_cx = global_c0 + cx
    shift = math.hypot(global_cy - detector_row, global_cx - detector_col)

    per = binary_perimeter(mask_local)
    circularity = 4.0 * math.pi * area_px / (per * per) if per > 0 else np.nan
    bbox_h = int(rows.max() - rows.min() + 1)
    bbox_w = int(cols.max() - cols.min() + 1)
    bbox_fill = area_px / max(1, bbox_h * bbox_w)

    if status == "component" and shift <= 2.0 and (not np.isfinite(elong) or elong <= 4.0):
        q = "A_clean_component"
    elif status == "component" and shift <= 5.0:
        q = "B_attached_component"
    elif status.startswith("fallback"):
        q = "C_fallback_mask"
    elif status == "outside_image":
        q = "E_outside_image"
    else:
        q = "D_ambiguous_component"

    base.update({
        "component_centroid_row_px": global_cy,
        "component_centroid_col_px": global_cx,
        "component_center_shift_px": shift,
        "component_axis_major_px": axis_major_px,
        "component_axis_minor_px": axis_minor_px,
        "component_axis_major_mm": axis_major_px * p_mm,
        "component_axis_minor_mm": axis_minor_px * p_mm,
        "component_moment_fwhm_major_px": fwhm_major_px,
        "component_moment_fwhm_minor_px": fwhm_minor_px,
        "component_moment_fwhm_major_mm": fwhm_major_px * p_mm,
        "component_moment_fwhm_minor_mm": fwhm_minor_px * p_mm,
        "component_elongation": elong,
        "component_orientation_deg": angle,
        "component_circularity": circularity,
        "component_bbox_fill": bbox_fill,
        "component_integrated_residual": float(np.nansum(resid_patch[mask_local])),
        "component_mean_residual": float(np.nanmean(resid_patch[mask_local])),
        "component_quality_class": q,
    })
    return base


def process_one_bubble(global_mask: np.ndarray, global_outline: np.ndarray, image: np.ndarray, row: float, col: float, record: pd.Series, args):
    h, w = image.shape
    r = int(round(row))
    c = int(round(col))
    if not (0 <= r < h and 0 <= c < w):
        return measure_mask_shape(np.zeros((1, 1), dtype=bool), np.zeros((1, 1), dtype=float), 0, 0,
                                  row, col, args.pixel_size_um, "outside_image", np.nan, np.nan, np.nan, np.nan)

    r0 = max(0, r - args.patch_halfsize)
    r1 = min(h, r + args.patch_halfsize + 1)
    c0 = max(0, c - args.patch_halfsize)
    c1 = min(w, c + args.patch_halfsize + 1)
    patch = image[r0:r1, c0:c1]
    pr, pc = r - r0, c - c0

    bg = gaussian_filter(patch, sigma=args.local_bg_sigma, mode="nearest")
    resid = patch - bg
    thr, med, rstd, peak = robust_ring_threshold(resid, pr, pc, args.ring_inner, args.ring_outer, args.k_mad, args.alpha_peak)

    mask_local = None
    status = "fallback_no_component"
    if np.isfinite(thr) and np.isfinite(peak) and peak > thr:
        bw = resid > thr
        lab, nlab = nd_label(bw)
        lab_center = lab[pr, pc]
        if lab_center > 0:
            comp = lab == lab_center
            area = int(comp.sum())
            yy, xx = np.where(comp)
            if area > 0:
                maxrad = float(np.sqrt((yy - pr) ** 2 + (xx - pc) ** 2).max())
            else:
                maxrad = 0.0
            if args.min_component_area <= area <= args.max_component_area and maxrad <= args.max_component_radius_px:
                mask_local = comp
                status = "component"
            else:
                status = "fallback_bad_area_or_radius"
        else:
            status = "fallback_no_center_label"
    else:
        status = "fallback_no_peak"

    if mask_local is None:
        rr, cc, ang = fallback_radii_from_record(record, args.fallback_radius_px, args.fallback_scale)
        mask_local = ellipse_mask((r1 - r0, c1 - c0), pr, pc, rr, cc, ang)

    global_mask[r0:r1, c0:c1] |= mask_local
    global_outline[r0:r1, c0:c1] |= binary_outline(mask_local)
    return measure_mask_shape(mask_local, resid, r0, c0, row, col, args.pixel_size_um, status, thr, med, rstd, peak)


# -----------------------------------------------------------------------------
# Background estimation (legacy smooth output)
# -----------------------------------------------------------------------------


def masked_gaussian_background(image: np.ndarray, hole_mask: np.ndarray, sigma: float, min_weight: float):
    valid = (~hole_mask) & np.isfinite(image)
    v = valid.astype(np.float32)
    weighted = gaussian_filter(np.where(valid, image, 0.0).astype(np.float32), sigma=sigma, mode="nearest")
    weight = gaussian_filter(v, sigma=sigma, mode="nearest")
    bg = np.full(image.shape, np.nan, dtype=np.float32)
    ok = weight > min_weight
    bg[ok] = weighted[ok] / weight[ok]
    fill = bg.copy()
    global_med = float(np.nanmedian(image[valid])) if valid.any() else 0.0
    fill[~np.isfinite(fill)] = global_med
    fill = gaussian_filter(fill, sigma=max(1.0, sigma / 4.0), mode="nearest")
    masked_with_holes = fill.copy()
    masked_with_holes[hole_mask] = np.nan
    return masked_with_holes, fill, weight, valid


# -----------------------------------------------------------------------------
# New hole-only inpainting methods
# -----------------------------------------------------------------------------


def cv2_telea_inpaint(image: np.ndarray, hole_mask: np.ndarray, radius: float) -> np.ndarray:
    if not HAVE_CV2:
        raise RuntimeError("OpenCV (cv2) is not available; cannot run Telea inpainting.")
    img_u8 = np.clip(np.asarray(image, dtype=np.float32), 0, 255).astype(np.uint8)
    mask_u8 = (hole_mask.astype(np.uint8) * 255)
    out = cv2.inpaint(img_u8, mask_u8, float(radius), cv2.INPAINT_TELEA)
    return out.astype(np.float32)


# -----------------------------------------------------------------------------
# Comparison figure
# -----------------------------------------------------------------------------


def add_title_strip(panel: Image.Image, title: str, title_h: int = 44) -> Image.Image:
    panel = panel.convert("L")
    canvas = Image.new("L", (panel.width, panel.height + title_h), color=240)
    canvas.paste(panel, (0, title_h))
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.load_default()
    bbox = draw.textbbox((0, 0), title, font=font)
    tw = bbox[2] - bbox[0]
    th = bbox[3] - bbox[1]
    draw.text(((panel.width - tw) // 2, max(2, (title_h - th) // 2)), title, fill=0, font=font)
    return canvas


def save_method_compare(path: Path, panels: list[tuple[str, np.ndarray]], max_panel_height: int = 1600, gap: int = 20):
    rendered = []
    for title, arr in panels:
        g = scaled_uint8(arr, p_lo=1, p_hi=99.7)
        im = Image.fromarray(g)
        scale = min(1.0, max_panel_height / max(1, im.height))
        new_size = (max(1, int(round(im.width * scale))), max(1, int(round(im.height * scale))))
        if new_size != im.size:
            im = im.resize(new_size, Image.Resampling.BILINEAR)
        rendered.append(add_title_strip(im, title))

    total_w = sum(im.width for im in rendered) + gap * (len(rendered) - 1)
    max_h = max(im.height for im in rendered)
    canvas = Image.new("L", (total_w, max_h), color=255)
    x = 0
    for im in rendered:
        y = (max_h - im.height) // 2
        canvas.paste(im, (x, y))
        x += im.width + gap
    path.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(path)


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------


def main():
    p = argparse.ArgumentParser(description="Center-attached bubble shapes plus bubble-hole inpainting review outputs.")
    p.add_argument("--image", type=Path, required=True)
    p.add_argument("--bubbles", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--prefix", default=None)
    p.add_argument("--metadata", type=Path)
    p.add_argument("--data-id")
    p.add_argument("--roi-from-metadata", action="store_true")
    p.add_argument("--roi-rows")
    p.add_argument("--roi-cols")
    p.add_argument("--coord-mode", choices=["auto", "image", "full"], default="image")
    p.add_argument("--pixel-size-um", type=float, default=100.0)
    p.add_argument("--patch-halfsize", type=int, default=12)
    p.add_argument("--local-bg-sigma", type=float, default=5.0)
    p.add_argument("--ring-inner", type=float, default=4.0)
    p.add_argument("--ring-outer", type=float, default=11.0)
    p.add_argument("--k-mad", type=float, default=2.0)
    p.add_argument("--alpha-peak", type=float, default=0.35)
    p.add_argument("--min-component-area", type=int, default=1)
    p.add_argument("--max-component-area", type=int, default=80)
    p.add_argument("--max-component-radius-px", type=float, default=10.0)
    p.add_argument("--fallback-radius-px", type=float, default=2.2)
    p.add_argument("--fallback-scale", type=float, default=1.35)
    p.add_argument("--dilate-radius", type=int, default=3)
    p.add_argument("--background-sigma", type=float, default=18.0)
    p.add_argument("--min-weight", type=float, default=0.02)
    p.add_argument("--telea-radius", type=float, default=3.0)
    p.add_argument("--default-background-method", choices=["telea"], default="telea",
                   help="RC3 workflow builds only Telea hole inpaint plus smooth/background products.")
    p.add_argument("--image-depth-top-m", type=float, default=float("nan"),
                   help="Depth at row 0 of this processed image. Optional; written to summary when known.")
    p.add_argument("--image-depth-bottom-m", type=float, default=float("nan"),
                   help="Depth at last row of this processed image. Optional; written to summary when known.")
    p.add_argument("--source-row0", type=float, default=float("nan"), help="Processed image top row in source/full/ROI coordinates, if known.")
    p.add_argument("--source-row1", type=float, default=float("nan"), help="Processed image bottom row in source/full/ROI coordinates, if known.")
    p.add_argument("--source-col0", type=float, default=float("nan"), help="Processed image left column in source/full/ROI coordinates, if known.")
    p.add_argument("--source-col1", type=float, default=float("nan"), help="Processed image right column in source/full/ROI coordinates, if known.")
    p.add_argument("--depth-mapping-source", default="unspecified", help="Description of depth mapping source written to summary.")
    p.add_argument("--compare-max-height", type=int, default=1600)
    p.add_argument("--save-npy", action="store_true")
    p.add_argument("--shape-progress-every", type=int, default=5000,
                   help="Print progress every N bubbles during the per-bubble shape loop. Use 0 to disable.")
    args = p.parse_args()

    t_total = _now_s()
    stage_times = {}

    args.outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix or args.image.stem.replace("_source", "").replace("_raw_rgb_cropped", "")

    t = _now_s()
    image = read_gray(args.image)
    h, w = image.shape
    bubbles = pd.read_csv(args.bubbles).reset_index(drop=True)
    row_col, col_col = resolve_center_columns(bubbles)
    stage_times["read_inputs_s"] = _now_s() - t
    _log_shape(f"loaded image={h}x{w}, bubbles={len(bubbles):,}, coord columns=({row_col}, {col_col})")

    t = _now_s()
    roi_rows = parse_range(args.roi_rows)
    roi_cols = parse_range(args.roi_cols)
    if args.roi_from_metadata:
        if not args.metadata or not args.data_id:
            raise ValueError("--roi-from-metadata requires --metadata and --data-id")
        try:
            roi_rows, roi_cols = roi_from_metadata(args.metadata, args.data_id)
        except Exception as e:
            _log_shape(f"WARNING: ignoring --roi-from-metadata because PxDimensions are unavailable/unusable for {args.data_id}: {e}")
            roi_rows = roi_cols = None

    rows, cols, coord_used, coord_diag = transform_centers(bubbles, row_col, col_col, h, w, args.coord_mode, roi_rows, roi_cols)
    stage_times["coordinate_transform_s"] = _now_s() - t
    _log_shape(f"coord mode={coord_used}, frac_image={coord_diag['f_image']:.3f}, frac_full={coord_diag['f_full']:.3f}")

    t = _now_s()
    bubble_mask = np.zeros(image.shape, dtype=bool)
    bubble_outline = np.zeros(image.shape, dtype=bool)
    shape_records = []
    n_bubbles = len(bubbles)
    progress_every = int(max(0, args.shape_progress_every))
    _log_shape(f"per-bubble shape/component loop start: {n_bubbles:,} bubbles")
    t_loop0 = _now_s()
    last_progress_t = t_loop0
    for i, rec in bubbles.iterrows():
        shape_records.append(process_one_bubble(bubble_mask, bubble_outline, image, rows[i], cols[i], rec, args))
        done = i + 1
        if progress_every and (done % progress_every == 0 or done == n_bubbles):
            now = _now_s()
            elapsed = now - t_loop0
            recent = now - last_progress_t
            rate = done / elapsed if elapsed > 0 else float("nan")
            _log_shape(f"processed {done:,}/{n_bubbles:,} bubbles | +{recent:.2f}s | elapsed={elapsed:.2f}s | rate={rate:.1f}/s")
            last_progress_t = now
    shapes = pd.DataFrame(shape_records)
    shapes_out = pd.concat([bubbles, shapes], axis=1)
    shapes_out["shape_input_row_px"] = rows
    shapes_out["shape_input_col_px"] = cols
    stage_times["shape_loop_s"] = _now_s() - t

    t = _now_s()
    dilated_mask = binary_dilation(bubble_mask, structure=disk_footprint(args.dilate_radius))
    stage_times["mask_dilation_s"] = _now_s() - t
    _log_shape(f"mask dilation done: mask_px={int(bubble_mask.sum()):,}, dilated_px={int(dilated_mask.sum()):,}")

    # Legacy smooth background outputs for backward compatibility.
    t = _now_s()
    bg_holes, bg_inpainted_smooth, bg_weight, valid_background = masked_gaussian_background(
        image, dilated_mask, sigma=args.background_sigma, min_weight=args.min_weight
    )
    residual = image - bg_inpainted_smooth
    stage_times["smooth_background_s"] = _now_s() - t
    _log_shape(f"smooth/background done in {stage_times['smooth_background_s']:.2f}s")

    # RC3 performance path: build only Telea hole inpaint plus the legacy smooth/background.
    # Do not compute nearest, Poisson/harmonic, or Navier-Stokes backgrounds in the normal workflow.
    if not HAVE_CV2:
        raise RuntimeError(
            "OpenCV is required for RC3 Telea inpainting. Install with: "
            "python3 -m pip install opencv-python-headless"
        )
    t = _now_s()
    bg_telea = cv2_telea_inpaint(image, dilated_mask, args.telea_radius)
    default_method_actual = "telea"
    stage_times["telea_inpaint_s"] = _now_s() - t
    _log_shape(f"Telea inpaint done in {stage_times['telea_inpaint_s']:.2f}s")

    t = _now_s()
    shapes_out.to_csv(args.outdir / f"{prefix}_bubble_shapes_center_component.csv", index=False)
    shapes_out.to_csv(args.outdir / f"{prefix}_bubble_mask_status.csv", index=False)
    stage_times["write_shape_csv_s"] = _now_s() - t

    t = _now_s()
    save_mask_png(bubble_mask, args.outdir / f"{prefix}_bubble_mask.png")
    save_mask_png(dilated_mask, args.outdir / f"{prefix}_bubble_mask_dilated.png")
    save_mask_png(bubble_outline, args.outdir / f"{prefix}_bubble_shapes_outline.png")
    save_overlay_png(image, bubble_outline, args.outdir / f"{prefix}_bubble_shapes_overlay.png")

    save_scaled_png(bg_holes, args.outdir / f"{prefix}_background_masked_smooth_holes.png")
    save_scaled_png(bg_inpainted_smooth, args.outdir / f"{prefix}_background_inpainted_smooth.png")
    save_scaled_png(residual, args.outdir / f"{prefix}_background_residual.png", p_lo=1, p_hi=99)
    save_scaled_png(bg_weight, args.outdir / f"{prefix}_background_weight.png", p_lo=0, p_hi=100)

    # RC3 review outputs: Telea inpaint and smooth/background only.
    save_scaled_png(bg_telea, args.outdir / f"{prefix}_background_holes_removed_inpainted_telea.png")
    stage_times["write_image_products_s"] = _now_s() - t
    (args.outdir / f"{prefix}_background_holes_removed_inpainted_method.txt").write_text(
        f"requested={args.default_background_method}\n"
        f"actual={default_method_actual}\n"
        "computed_backgrounds=telea,smooth\n"
        "skipped_backgrounds=nearest,poisson,navier_stokes,default_mild\n",
        encoding="utf-8",
    )

    t = _now_s()
    compare_panels = [
        ("original", image),
        ("telea", bg_telea),
        ("smooth", bg_inpainted_smooth),
    ]
    save_method_compare(
        args.outdir / f"{prefix}_background_telea_smooth_compare.png",
        compare_panels,
        max_panel_height=args.compare_max_height,
    )
    stage_times["write_compare_png_s"] = _now_s() - t

    if args.save_npy:
        np.save(args.outdir / f"{prefix}_background_masked_smooth_holes.npy", bg_holes)
        np.save(args.outdir / f"{prefix}_background_inpainted_smooth.npy", bg_inpainted_smooth)
        np.save(args.outdir / f"{prefix}_background_residual.npy", residual)
        np.save(args.outdir / f"{prefix}_bubble_mask.npy", bubble_mask)
        np.save(args.outdir / f"{prefix}_bubble_mask_dilated.npy", dilated_mask)
        np.save(args.outdir / f"{prefix}_bubble_shapes_outline.npy", bubble_outline)
        np.save(args.outdir / f"{prefix}_background_holes_removed_inpainted_telea.npy", bg_telea)

    q_counts = shapes_out["component_quality_class"].value_counts(dropna=False).to_dict()
    status_counts = shapes_out["component_status"].value_counts(dropna=False).to_dict()
    summary = {
        "image": str(args.image),
        "bubbles": str(args.bubbles),
        "prefix": prefix,
        "image_height_px": h,
        "image_width_px": w,
        "n_bubbles_input": len(bubbles),
        "coord_mode_used": coord_used,
        "coord_fraction_image": coord_diag["f_image"],
        "coord_fraction_full": coord_diag["f_full"],
        "bubble_mask_area_px": int(bubble_mask.sum()),
        "bubble_mask_dilated_area_px": int(dilated_mask.sum()),
        "bubble_outline_area_px": int(bubble_outline.sum()),
        "background_valid_area_px": int((~dilated_mask).sum()),
        "bubble_mask_fraction": float(bubble_mask.mean()),
        "bubble_mask_dilated_fraction": float(dilated_mask.mean()),
        "background_sigma": args.background_sigma,
        "dilate_radius": args.dilate_radius,
        "computed_backgrounds": "telea,smooth",
        "skipped_backgrounds": "nearest,poisson,navier_stokes,default_mild",
        "telea_radius": float(args.telea_radius),
        "default_background_method_requested": str(args.default_background_method),
        "default_background_method_actual": str(default_method_actual),
        "image_depth_top_m": float(args.image_depth_top_m) if np.isfinite(args.image_depth_top_m) else np.nan,
        "image_depth_bottom_m": float(args.image_depth_bottom_m) if np.isfinite(args.image_depth_bottom_m) else np.nan,
        "depth_m_per_pixel": ((float(args.image_depth_bottom_m) - float(args.image_depth_top_m)) / max(1, h)) if np.isfinite(args.image_depth_top_m) and np.isfinite(args.image_depth_bottom_m) else np.nan,
        "source_row0": float(args.source_row0) if np.isfinite(args.source_row0) else np.nan,
        "source_row1": float(args.source_row1) if np.isfinite(args.source_row1) else np.nan,
        "source_col0": float(args.source_col0) if np.isfinite(args.source_col0) else np.nan,
        "source_col1": float(args.source_col1) if np.isfinite(args.source_col1) else np.nan,
        "depth_mapping_source": str(args.depth_mapping_source),
        "opencv_available": bool(HAVE_CV2),
        "shape_progress_every": int(args.shape_progress_every),
        **{f"timing_{k}": float(v) for k, v in stage_times.items()},
        "timing_total_s": float(_now_s() - t_total),
        "component_status_counts_json": json.dumps(status_counts),
        "component_quality_counts_json": json.dumps(q_counts),
    }
    pd.DataFrame([summary]).to_csv(args.outdir / f"{prefix}_background_summary.csv", index=False)

    print("DONE")
    print(f"  image: {args.image}")
    print(f"  bubbles: {args.bubbles}")
    print(f"  coord mode: {coord_used}  frac_image={coord_diag['f_image']:.3f} frac_full={coord_diag['f_full']:.3f}")
    print(f"  input bubbles: {len(bubbles)}")
    print(f"  mask area px: {bubble_mask.sum()}  dilated: {dilated_mask.sum()}")
    print(f"  component status: {status_counts}")
    print(f"  quality classes: {q_counts}")
    print(f"  opencv available: {HAVE_CV2}")
    print(f"  background outputs: telea + smooth only; requested={args.default_background_method} actual={default_method_actual}")
    print("  stage timings:")
    for k, v in stage_times.items():
        print(f"    {k}: {v:.3f}s")
    print(f"    total_wall_s: {_now_s() - t_total:.3f}s")
    if np.isfinite(args.image_depth_top_m) and np.isfinite(args.image_depth_bottom_m):
        print(f"  image depth mapping: {args.image_depth_top_m:.6f} -> {args.image_depth_bottom_m:.6f} m ({args.depth_mapping_source})")
    print(f"  outdir: {args.outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
