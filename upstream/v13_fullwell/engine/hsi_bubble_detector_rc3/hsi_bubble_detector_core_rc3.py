from __future__ import annotations

from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import time

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from scipy.signal import wiener

try:
    from skimage.feature import peak_local_max
except Exception:  # pragma: no cover
    peak_local_max = None


def _mem_mb() -> float:
    try:
        import psutil  # type: ignore
        return float(psutil.Process().memory_info().rss) / (1024.0 ** 2)
    except Exception:
        return float("nan")


def _log(verbose: bool, message: str, t0: float | None = None) -> None:
    if not verbose:
        return
    dt = "" if t0 is None else f" | +{time.perf_counter()-t0:.2f}s"
    mem = _mem_mb()
    mem_s = f" | RSS={mem:,.0f} MB" if np.isfinite(mem) else ""
    print(f"[detector {time.strftime('%H:%M:%S')}] {message}{dt}{mem_s}", flush=True)


@dataclass
class BottomDetectorConfig:
    pixel_size_um: float = 100.0
    max_bands: int = 24
    det_min_nm: float = 430.0
    det_max_nm: float = 960.0
    spec_min_nm: float = 430.0
    spec_max_nm: float = 960.0
    spectral_mode: str = "log_ratio"  # log_ratio | fractional | difference
    spectral_eps_frac: float = 1e-3
    source: str = "broadband"  # broadband | topk_mean
    wiener_size: int = 1
    median_size: int = 31
    threshold_mad: float = 0.7
    min_distance_px: int = 1
    max_spots: int = 0
    edge_margin_px: int = 25
    ignore_left_px: int = 25
    ignore_right_px: int = 10
    ignore_top_px: int = 0
    ignore_bottom_px: int = 20
    core_mask_auto: bool = True
    core_threshold_quantile: float = 0.15
    core_min_valid_fraction: float = 0.05
    shape_patch_radius_px: int = 4
    shape_weight_floor_frac: float = 0.20
    shape_min_weight_pixels: int = 4
    shape_resolved_fwhm_px: float = 1.5
    spectral_patch_radius_px: int = 1
    spectral_background_inner_px: int = 4
    spectral_background_outer_px: int = 8
    extreme_score_threshold: float = 50.0
    depth_bin_cm: float = 5.0
    export_review_crops: int = 0
    review_crop_radius_px: int = 24


def robust_scale01(x: np.ndarray, p_lo=1, p_hi=99.7) -> np.ndarray:
    x = np.asarray(x, dtype=np.float32)
    finite = np.isfinite(x)
    if not finite.any():
        return np.zeros_like(x, dtype=np.float32)
    lo, hi = np.nanpercentile(x[finite], [p_lo, p_hi])
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        lo, hi = np.nanmin(x[finite]), np.nanmax(x[finite])
    return np.clip((x - lo) / max(hi - lo, 1e-9), 0, 1).astype(np.float32)


def choose_bands(cube: np.ndarray, wavelengths_nm: Optional[np.ndarray], cfg: BottomDetectorConfig) -> np.ndarray:
    n_b = cube.shape[-1]
    max_bands = int(cfg.max_bands)
    if wavelengths_nm is not None and len(wavelengths_nm) == n_b:
        w = np.asarray(wavelengths_nm, dtype=float)
        mask = np.isfinite(w) & (w >= float(cfg.det_min_nm)) & (w <= float(cfg.det_max_nm))
        inds = np.where(mask)[0]
        if inds.size > 0:
            if max_bands <= 0 or max_bands >= inds.size:
                return inds.astype(int)
            return np.linspace(inds[0], inds[-1], max_bands).round().astype(int)
    if max_bands <= 0 or max_bands >= n_b:
        return np.arange(n_b, dtype=int)
    return np.linspace(0, n_b - 1, max_bands).round().astype(int)


def make_source_image(cube: np.ndarray, band_idx: np.ndarray, cfg: BottomDetectorConfig, external_invalid=None) -> Tuple[np.ndarray, np.ndarray]:
    sub = cube[:, :, band_idx].astype(np.float32)
    if external_invalid is not None: sub[external_invalid] = np.nan
    # Robust scale each band first to avoid a few bright bands dominating source.
    scaled = np.empty_like(sub, dtype=np.float32)
    for i in range(sub.shape[-1]):
        scaled[:, :, i] = robust_scale01(sub[:, :, i], 1, 99.5)
    if cfg.source == "topk_mean":
        k = max(1, min(5, scaled.shape[-1]))
        src = np.mean(np.sort(scaled, axis=-1)[:, :, -k:], axis=-1)
    else:
        src = np.nanmean(scaled, axis=-1)
    return src.astype(np.float32), scaled


def auto_core_mask(src: np.ndarray, cfg: BottomDetectorConfig) -> np.ndarray:
    h, w = src.shape
    mask = np.isfinite(src)
    mask[: cfg.ignore_top_px, :] = False
    if cfg.ignore_bottom_px > 0:
        mask[-cfg.ignore_bottom_px :, :] = False
    mask[:, : cfg.ignore_left_px] = False
    if cfg.ignore_right_px > 0:
        mask[:, -cfg.ignore_right_px :] = False
    if not cfg.core_mask_auto:
        return mask
    finite = src[mask]
    if finite.size == 0:
        return mask
    thr = np.nanquantile(finite, cfg.core_threshold_quantile)
    cm = mask & (src > thr)
    cm = ndi.binary_opening(cm, iterations=1)
    cm = ndi.binary_closing(cm, iterations=3)
    lab, n = ndi.label(cm)
    if n > 0:
        sizes = ndi.sum(cm, lab, index=np.arange(1, n + 1))
        keep_label = int(np.argmax(sizes)) + 1
        cm = lab == keep_label
        # If this selected too little, fall back to mask.
        if cm.mean() < cfg.core_min_valid_fraction:
            cm = mask
    return cm


def residual_image(src: np.ndarray, valid: np.ndarray, cfg: BottomDetectorConfig) -> Tuple[np.ndarray, float]:
    x = src.astype(np.float32)
    if cfg.wiener_size and cfg.wiener_size > 1:
        try:
            x = wiener(x, (cfg.wiener_size, cfg.wiener_size)).astype(np.float32)
        except Exception:
            pass
    bg = ndi.median_filter(x, size=max(3, int(cfg.median_size)))
    resid = x - bg
    vals = resid[valid & np.isfinite(resid)]
    if vals.size == 0:
        sigma = 1.0
    else:
        med = np.nanmedian(vals)
        mad = np.nanmedian(np.abs(vals - med))
        sigma = float(1.4826 * mad) if mad > 0 else float(np.nanstd(vals))
        if not np.isfinite(sigma) or sigma <= 0:
            sigma = 1.0
    return resid.astype(np.float32), sigma


def local_maxima_spots(resid: np.ndarray, valid: np.ndarray, sigma: float, cfg: BottomDetectorConfig) -> np.ndarray:
    threshold = float(cfg.threshold_mad) * sigma
    mask = valid & np.isfinite(resid) & (resid > threshold)
    if peak_local_max is not None:
        coords = peak_local_max(resid, min_distance=max(1, cfg.min_distance_px), threshold_abs=threshold, labels=mask.astype(np.uint8), exclude_border=False)
    else:
        mx = ndi.maximum_filter(resid, size=2 * cfg.min_distance_px + 1)
        coords = np.column_stack(np.where(mask & (resid == mx)))
    if coords.size == 0:
        return np.empty((0, 2), dtype=int)
    # Edge margin.
    h, w = resid.shape
    em = int(cfg.edge_margin_px)
    ok = (coords[:, 0] >= em) & (coords[:, 0] < h - em) & (coords[:, 1] >= cfg.ignore_left_px) & (coords[:, 1] < w - cfg.ignore_right_px)
    coords = coords[ok]
    # Sort by residual descending.
    if coords.size:
        vals = resid[coords[:, 0], coords[:, 1]]
        order = np.argsort(vals)[::-1]
        if cfg.max_spots and cfg.max_spots > 0:
            order = order[: cfg.max_spots]
        coords = coords[order]
    return coords.astype(int)


def weighted_shape(resid: np.ndarray, row: int, col: int, cfg: BottomDetectorConfig) -> Dict[str, float | str | bool]:
    r = int(cfg.shape_patch_radius_px)
    h, w = resid.shape
    y0, y1 = max(0, row - r), min(h, row + r + 1)
    x0, x1 = max(0, col - r), min(w, col + r + 1)
    patch = resid[y0:y1, x0:x1].astype(float)
    if patch.size == 0 or not np.isfinite(patch).any():
        return {"spot_shape_reliable": False, "spot_shape_note": "empty_patch"}
    patch = patch - np.nanmin(patch)
    peak = np.nanmax(patch)
    if not np.isfinite(peak) or peak <= 0:
        return {"spot_shape_reliable": False, "spot_shape_note": "flat_patch"}
    weights = np.where(patch >= cfg.shape_weight_floor_frac * peak, patch, 0.0)
    weights[~np.isfinite(weights)] = 0
    if np.count_nonzero(weights) < cfg.shape_min_weight_pixels or weights.sum() <= 0:
        return {"spot_shape_reliable": False, "spot_shape_note": "too_few_weight_pixels"}
    yy, xx = np.mgrid[y0:y1, x0:x1]
    wsum = weights.sum()
    cy = float((yy * weights).sum() / wsum)
    cx = float((xx * weights).sum() / wsum)
    dy = yy - cy
    dx = xx - cx
    cov_xx = float((weights * dx * dx).sum() / wsum)
    cov_yy = float((weights * dy * dy).sum() / wsum)
    cov_xy = float((weights * dx * dy).sum() / wsum)
    cov = np.array([[cov_xx, cov_xy], [cov_xy, cov_yy]], dtype=float)
    try:
        vals, vecs = np.linalg.eigh(cov)
    except Exception:
        return {"spot_shape_reliable": False, "spot_shape_note": "eigh_failed"}
    vals = np.maximum(vals, 1e-9)
    order = np.argsort(vals)[::-1]
    vals = vals[order]
    vecs = vecs[:, order]
    sigma_major = float(np.sqrt(vals[0]))
    sigma_minor = float(np.sqrt(vals[1]))
    fwhm_major_px = 2.355 * sigma_major
    fwhm_minor_px = 2.355 * sigma_minor
    elong = sigma_major / max(sigma_minor, 1e-9)
    theta = float(np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0])))
    px_mm = cfg.pixel_size_um / 1000.0
    reliable = bool(fwhm_major_px >= cfg.shape_resolved_fwhm_px and np.isfinite(elong) and elong < 12)
    return {
        "spot_shape_reliable": reliable,
        "spot_shape_note": "ok" if reliable else "unresolved_or_extreme",
        "spot_moment_cx_px": cx,
        "spot_moment_cy_px": cy,
        "spot_moment_fwhm_major_px": fwhm_major_px,
        "spot_moment_fwhm_minor_px": fwhm_minor_px,
        "spot_moment_fwhm_major_mm": fwhm_major_px * px_mm,
        "spot_moment_fwhm_minor_mm": fwhm_minor_px * px_mm,
        "spot_moment_elongation": elong,
        "spot_moment_orientation_deg": theta,
    }


def spectral_features(cube: np.ndarray, wavelengths_nm: np.ndarray, row: int, col: int, cfg: BottomDetectorConfig, spectral_calibration: Optional[Dict[str, np.ndarray]] = None) -> Dict[str, float]:
    h, w, nb = cube.shape
    r = int(cfg.spectral_patch_radius_px)
    y0, y1 = max(0, row - r), min(h, row + r + 1)
    x0, x1 = max(0, col - r), min(w, col + r + 1)
    spot_spec_full_raw = np.nanmedian(cube[y0:y1, x0:x1, :], axis=(0, 1)).astype(float)
    ro = int(cfg.spectral_background_outer_px)
    ri = int(cfg.spectral_background_inner_px)
    by0, by1 = max(0, row - ro), min(h, row + ro + 1)
    bx0, bx1 = max(0, col - ro), min(w, col + ro + 1)
    yy, xx = np.mgrid[by0:by1, bx0:bx1]
    rr = np.sqrt((yy - row) ** 2 + (xx - col) ** 2)
    ann = (rr >= ri) & (rr <= ro)
    bg_cube = cube[by0:by1, bx0:bx1, :]
    if ann.any():
        bg_spec_full_raw = np.nanmedian(bg_cube[ann, :], axis=0).astype(float)
    else:
        bg_spec_full_raw = np.nanmedian(bg_cube.reshape(-1, nb), axis=0).astype(float)

    # Optional instrument spectral-shape correction for spectra only.
    # This is not bottom-light reflectance. It is a wavelength-response correction
    # using an upper-light white/dark reference to flatten the lamp/camera/spectrograph shape.
    cal_used = False
    spot_spec_full = spot_spec_full_raw.copy()
    bg_spec_full = bg_spec_full_raw.copy()
    if spectral_calibration is not None:
        response = spectral_calibration.get("response_norm")
        dark = spectral_calibration.get("science_dark")
        if response is not None and len(response) == nb:
            response = np.asarray(response, dtype=float)
            dark = np.zeros(nb, dtype=float) if dark is None or len(dark) != nb else np.asarray(dark, dtype=float)
            good_resp = np.isfinite(response) & (np.abs(response) > 1e-12)
            if good_resp.sum() >= 3:
                spot_spec_full = (spot_spec_full_raw - dark) / np.where(good_resp, response, np.nan)
                bg_spec_full = (bg_spec_full_raw - dark) / np.where(good_resp, response, np.nan)
                cal_used = True

    wavelengths_nm = np.asarray(wavelengths_nm, dtype=float)
    band_mask = np.isfinite(wavelengths_nm) & (wavelengths_nm >= float(cfg.spec_min_nm)) & (wavelengths_nm <= float(cfg.spec_max_nm))
    if band_mask.sum() < 3:
        band_mask = np.isfinite(wavelengths_nm)
    spot_spec = spot_spec_full[band_mask]
    bg_spec = bg_spec_full[band_mask]
    wavelengths_use = wavelengths_nm[band_mask]

    # Local spectral contrast removes the multiplicative lamp/camera spectrum better than raw spectra.
    # log_ratio is the default because it is symmetric and less dominated by red/NIR lamp strength.
    eps = max(1e-6, float(cfg.spectral_eps_frac) * np.nanmedian(np.abs(bg_spec[np.isfinite(bg_spec)])))
    mode = str(cfg.spectral_mode).lower()
    if mode == "difference":
        q = spot_spec - bg_spec
    elif mode == "fractional":
        q = (spot_spec - bg_spec) / (np.abs(bg_spec) + eps)
    else:
        q = np.log((np.abs(spot_spec) + eps) / (np.abs(bg_spec) + eps))
    q[~np.isfinite(q)] = np.nan
    valid = np.isfinite(q) & np.isfinite(wavelengths_use)
    if valid.sum() < 3:
        return {}
    wv = wavelengths_use[valid]
    qv = q[valid]
    imax = int(np.nanargmax(qv))
    imin = int(np.nanargmin(qv))
    pos = np.maximum(qv, 0)
    if np.nansum(pos) > 0:
        centroid = float(np.nansum(pos * wv) / np.nansum(pos))
    else:
        centroid = float(np.nanmedian(wv))
    # Robust linear slope over selected spectrum.
    try:
        slope = float(np.polyfit(wv, qv, 1)[0])
    except Exception:
        slope = np.nan
    def med_range(vals: np.ndarray, lo: float, hi: float) -> float:
        m = (wv >= lo) & (wv <= hi) & np.isfinite(vals)
        return float(np.nanmedian(vals[m])) if np.any(m) else np.nan

    n = len(qv)
    blue = med_range(qv, 430, 550)
    red = med_range(qv, 600, 750)
    nir = med_range(qv, 850, 960)

    bg_use = bg_spec_full[band_mask][valid]
    # Background/layer product: instrument-corrected local annulus spectrum, not local-normalized.
    bg_blue = med_range(bg_use, 430, 550)
    bg_red = med_range(bg_use, 600, 750)
    bg_nir = med_range(bg_use, 850, 960)
    try:
        bg_slope = float(np.polyfit(wv[np.isfinite(bg_use)], bg_use[np.isfinite(bg_use)], 1)[0]) if np.isfinite(bg_use).sum() >= 3 else np.nan
    except Exception:
        bg_slope = np.nan

    return {
        "spectral_peak_wavelength_nm": float(wv[imax]),
        "spectral_peak_contrast": float(qv[imax]),
        "spectral_min_wavelength_nm": float(wv[imin]),
        "spectral_min_contrast": float(qv[imin]),
        "spectral_centroid_wavelength_nm": centroid,
        "spectral_contrast_mean": float(np.nanmean(qv)),
        "spectral_contrast_abs_mean": float(np.nanmean(np.abs(qv))),
        "spectral_contrast_std": float(np.nanstd(qv)),
        "spectral_integral_abs": float(np.trapz(np.abs(qv), wv)) if len(wv) > 1 else float(np.abs(qv[0])),
        "spectral_slope": slope,
        "contrast_blue_median_430_550": blue,
        "contrast_red_median_600_750": red,
        "contrast_nir_median_850_960": nir,
        "contrast_red_minus_blue": float(red - blue) if np.isfinite(red) and np.isfinite(blue) else np.nan,
        "contrast_nir_minus_red": float(nir - red) if np.isfinite(nir) and np.isfinite(red) else np.nan,
        "red_blue_contrast_ratio": float(red / (blue + 1e-12)) if np.isfinite(red) and np.isfinite(blue) else np.nan,
        "nir_red_contrast_ratio": float(nir / (red + 1e-12)) if np.isfinite(nir) and np.isfinite(red) else np.nan,
        "nir_blue_contrast_ratio": float(nir / (blue + 1e-12)) if np.isfinite(nir) and np.isfinite(blue) else np.nan,
        "background_corr_blue_median_430_550": bg_blue,
        "background_corr_red_median_600_750": bg_red,
        "background_corr_nir_median_850_960": bg_nir,
        "background_corr_red_blue_ratio": float(bg_red / (bg_blue + 1e-12)) if np.isfinite(bg_red) and np.isfinite(bg_blue) else np.nan,
        "background_corr_nir_red_ratio": float(bg_nir / (bg_red + 1e-12)) if np.isfinite(bg_nir) and np.isfinite(bg_red) else np.nan,
        "background_corr_nir_blue_ratio": float(bg_nir / (bg_blue + 1e-12)) if np.isfinite(bg_nir) and np.isfinite(bg_blue) else np.nan,
        "background_corr_slope": bg_slope,
        "spectral_positive_fraction": float(np.mean(qv > 0)),
        "spectral_mode": mode,
        "spectral_calibration_used": bool(cal_used),
        "spectral_band_min_nm": float(np.nanmin(wv)),
        "spectral_band_max_nm": float(np.nanmax(wv)),
    }


def assign_apparent_depth_rank(df: pd.DataFrame) -> pd.Series:
    # Diffuse/deeper proxy: broader, more elongated, lower peak score, lower contrast.
    terms = []
    def rz(col, sign=1.0):
        x = pd.to_numeric(df.get(col), errors="coerce")
        med = x.median()
        iqr = x.quantile(0.75) - x.quantile(0.25)
        if not np.isfinite(iqr) or iqr <= 0:
            iqr = x.std()
        if not np.isfinite(iqr) or iqr <= 0:
            return pd.Series(np.zeros(len(df)), index=df.index)
        return sign * (x - med) / iqr
    terms.append(rz("spot_moment_fwhm_major_mm", +1))
    terms.append(rz("spot_moment_elongation", +0.5))
    terms.append(rz("spot_peak_z", -1))
    terms.append(rz("spectral_contrast_abs_mean", -0.5))
    score = sum(terms)
    return score.rank(pct=True).clip(0, 1)


def summarize_depth(df: pd.DataFrame, valid_area_cm2: float, cfg: BottomDetectorConfig, top_depth_m: float) -> pd.DataFrame:
    if df.empty:
        return pd.DataFrame()
    depth_cm = df["depth_cm"].to_numpy(float)
    bin_w = float(cfg.depth_bin_cm)
    left = np.floor(np.nanmin(depth_cm) / bin_w) * bin_w
    right = np.ceil(np.nanmax(depth_cm) / bin_w) * bin_w
    bins = np.arange(left, right + bin_w, bin_w)
    if len(bins) < 2:
        bins = np.array([left, left + bin_w])
    cats = pd.cut(df["depth_cm"], bins=bins, right=False)
    rows = []
    total_depth_cm = max(np.nanmax(depth_cm) - np.nanmin(depth_cm), bin_w)
    # approximate area per bin from total valid area and bin depth fraction
    for cat, g in df.groupby(cats, observed=True):
        if g.empty:
            continue
        bin_left = float(cat.left); bin_right = float(cat.right)
        area = valid_area_cm2 * ((bin_right - bin_left) / total_depth_cm)
        row = {
            "depth_bin_cm": f"[{bin_left:.1f}, {bin_right:.1f})",
            "depth_mid_cm": (bin_left + bin_right) / 2,
            "n_spots": int(len(g)),
            "valid_area_cm2_est": area,
            "density_spots_cm2_est": float(len(g) / area) if area and area > 0 else np.nan,
        }
        for c in ["spot_peak_z", "spot_moment_fwhm_major_mm", "spot_moment_fwhm_minor_mm", "spot_moment_elongation", "spot_apparent_depth_rank_0_1", "spectral_peak_wavelength_nm", "spectral_centroid_wavelength_nm", "spectral_peak_contrast", "spectral_contrast_abs_mean"]:
            if c in g:
                row[f"median_{c}"] = float(pd.to_numeric(g[c], errors="coerce").median())
        rows.append(row)
    return pd.DataFrame(rows)


def overlay_boundaries(rgb: np.ndarray, df: pd.DataFrame, out_png: Path, point_radius: int = 1) -> None:
    im = Image.fromarray(rgb.astype(np.uint8)).convert("RGB")
    dr = ImageDraw.Draw(im)
    for _, r in df.iterrows():
        x = int(round(r["col_px"]))
        y = int(round(r["row_px"]))
        dr.ellipse((x - point_radius, y - point_radius, x + point_radius, y + point_radius), outline=(255, 0, 0), width=1)
    im.save(out_png)


def run_bottom_detector(
    cube: np.ndarray,
    wavelengths_nm: np.ndarray,
    cfg: BottomDetectorConfig,
    top_depth_m: float = 0.0,
    crop_row0: int = 0,
    verbose: bool = False,
    progress_every_spots: int = 5000,
    spectral_calibration: Optional[Dict[str, np.ndarray]] = None,
    depth_origin_m: Optional[float] = None,
    depth_scale_m_px: Optional[float] = None,
    detector_band_indices=None, external_invalid=None,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, object], np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    t_all = time.perf_counter()
    timings: List[Dict[str, float]] = []

    t = time.perf_counter(); _log(verbose, f"choose bands: cube={cube.shape}, max_bands={cfg.max_bands}, det_nm={cfg.det_min_nm}-{cfg.det_max_nm}, spec_nm={cfg.spec_min_nm}-{cfg.spec_max_nm}, spectral_mode={cfg.spectral_mode}")
    band_idx = choose_bands(cube, wavelengths_nm, cfg) if detector_band_indices is None else np.asarray(detector_band_indices,int)
    timings.append({"phase": "choose_bands", "sec": time.perf_counter() - t})

    t = time.perf_counter(); _log(verbose, f"make source image: source={cfg.source}, selected_bands={len(band_idx)}")
    src, scaled_bands = make_source_image(cube, band_idx, cfg, external_invalid)
    timings.append({"phase": "make_source_image", "sec": time.perf_counter() - t})

    t = time.perf_counter(); _log(verbose, "build valid/core mask")
    # Adaptive insets: retain configured 40px protection on wide ROIs, but not on narrow ROIs.
    # Complete 12px shape/background patches must fit; spectral annulus may require more.
    w = src.shape[1]
    safety = max(12, int(cfg.shape_patch_radius_px), int(cfg.spectral_background_outer_px))
    old_left, old_right = int(cfg.ignore_left_px), int(cfg.ignore_right_px)
    cfg.ignore_left_px = max(safety, min(old_left, int(np.floor(.10*w))))
    cfg.ignore_right_px = max(safety, min(old_right, int(np.floor(.10*w))))
    if w <= cfg.ignore_left_px+cfg.ignore_right_px:
        raise ValueError('ROI too narrow for complete shape/spectral patches')
    valid = auto_core_mask(src, cfg)
    if external_invalid is not None:
        # All-band native saturation and incomplete detector support excluded.
        bad = np.asarray(external_invalid,bool) | ~np.isfinite(cube[:,:,band_idx]).all(axis=-1)
        valid &= ~bad
        if not valid.any(): raise ValueError('No valid calibrated detector pixels')
        # Nearest finite value is a filter boundary condition only; never measured.
        # Exclude candidate centers whose shape patch intersects bad pixels.
        if bad.any():
            indices=ndi.distance_transform_edt(bad,return_distances=False,return_indices=True)
            src=np.where(bad,src[tuple(indices)],src)
        candidate_valid=valid & ~ndi.maximum_filter(bad, size=2*safety+1, mode="constant",cval=0)
    else: candidate_valid=valid.copy()
    # Apply every positional constraint before exporting the denominator.
    em = max(safety, int(cfg.edge_margin_px))
    candidate_valid[:em] = False
    candidate_valid[-em:] = False
    candidate_valid[:, :cfg.ignore_left_px] = False
    candidate_valid[:, -cfg.ignore_right_px:] = False
    if not candidate_valid.any(): raise ValueError('No eligible bubble centers')
    timings.append({"phase": "valid_core_mask", "sec": time.perf_counter() - t})
    _log(verbose, f"valid pixels={int(valid.sum()):,} ({float(valid.mean()):.3f} of image)")

    t = time.perf_counter(); _log(verbose, f"median residual: wiener={cfg.wiener_size}, median={cfg.median_size}")
    resid, sigma = residual_image(src, valid, cfg)
    timings.append({"phase": "median_residual", "sec": time.perf_counter() - t})
    _log(verbose, f"residual sigma={sigma:.6g}, threshold={cfg.threshold_mad*sigma:.6g}")

    t = time.perf_counter(); _log(verbose, f"local maxima: threshold_mad={cfg.threshold_mad}, min_distance={cfg.min_distance_px}")
    coords = local_maxima_spots(resid, candidate_valid, sigma, cfg)
    timings.append({"phase": "local_maxima", "sec": time.perf_counter() - t})
    _log(verbose, f"local maxima found={len(coords):,}")

    rows: List[Dict[str, object]] = []
    px_per_cm = 10000.0 / float(cfg.pixel_size_um)
    t = time.perf_counter(); _log(verbose, f"per-spot shape + spectral measurements for {len(coords):,} spots")
    for i, (rr, cc) in enumerate(coords):
        if verbose and progress_every_spots and progress_every_spots > 0 and i and (i % progress_every_spots == 0):
            _log(verbose, f"measured {i:,}/{len(coords):,} spots", t)
        peak = float(resid[rr, cc])
        row = {
            "spot_id": i + 1,
            "detector_branch": "bottom_micro_spot_raw",
            "radiometric_mode": "panel_calibrated_linear_local_contrast" if external_invalid is not None else "raw_local_contrast",
            "row_px": int(rr),
            "col_px": int(cc),
            "native_row_px": int(rr + crop_row0),
            "depth_cm": float(100.0*(depth_origin_m + rr*depth_scale_m_px)) if depth_origin_m is not None and depth_scale_m_px is not None else float(top_depth_m * 100.0 + (rr + crop_row0) / px_per_cm),
            "spot_peak_residual": peak,
            "spot_peak_z": float(peak / max(sigma, 1e-9)),
            "spot_score": float(peak / max(sigma, 1e-9)),
            "spot_extreme_score_flag": bool((peak / max(sigma, 1e-9)) > cfg.extreme_score_threshold),
        }
        row.update(weighted_shape(resid, int(rr), int(cc), cfg))
        row.update(spectral_features(cube, wavelengths_nm, int(rr), int(cc), cfg, spectral_calibration=spectral_calibration))
        if external_invalid is not None: row["spectral_calibration_used"]=True
        rows.append(row)
    df = pd.DataFrame(rows)
    timings.append({"phase": "per_spot_measurements", "sec": time.perf_counter() - t})
    _log(verbose, f"per-spot measurements complete", t)

    t = time.perf_counter(); _log(verbose, "assign apparent depth rank")
    if not df.empty:
        df["spot_apparent_depth_rank_0_1"] = assign_apparent_depth_rank(df)
        df["spot_apparent_depth_class"] = pd.cut(df["spot_apparent_depth_rank_0_1"], bins=[-0.01, 0.33, 0.67, 1.01], labels=["shallow_sharp", "mid", "deep_diffuse"]).astype(str)
    timings.append({"phase": "apparent_depth_rank", "sec": time.perf_counter() - t})

    # Exact centre search support; nominal horizontal pixel pitch, audited vertical pitch.
    pixel_area_cm2=(float(cfg.pixel_size_um)/10000.) * (float(depth_scale_m_px)*100. if depth_scale_m_px is not None else 1./px_per_cm)
    valid_area_cm2 = float(np.count_nonzero(candidate_valid) * pixel_area_cm2)
    t = time.perf_counter(); _log(verbose, "depth-bin summary")
    depth_df = summarize_depth(df, valid_area_cm2, cfg, top_depth_m)
    timings.append({"phase": "depth_summary", "sec": time.perf_counter() - t})
    total_detector_sec = time.perf_counter() - t_all
    summary = {
        "n_spots": int(len(df)),
        "valid_area_cm2": valid_area_cm2,
        "rc4_center_support_pixels": int(candidate_valid.sum()),
        "rc4_pixel_area_cm2": pixel_area_cm2,
        "rc4_side_margin_original_px": [old_left,old_right],
        "rc4_side_margin_effective_px": [cfg.ignore_left_px,cfg.ignore_right_px],
        "rc4_patch_safety_px": safety,
        "density_spots_cm2": float(len(df) / valid_area_cm2) if valid_area_cm2 > 0 else np.nan,
        "sigma_residual": float(sigma),
        "n_selected_bands": int(len(band_idx)),
        "selected_band_indices": [int(x) for x in band_idx],
        "radiometric_mode": "panel_calibrated_linear_local_contrast" if external_invalid is not None else "raw_local_contrast",
        "det_min_nm": float(cfg.det_min_nm),
        "det_max_nm": float(cfg.det_max_nm),
        "spec_min_nm": float(cfg.spec_min_nm),
        "spec_max_nm": float(cfg.spec_max_nm),
        "spectral_mode": str(cfg.spectral_mode),
        "detector_runtime_sec": float(total_detector_sec),
        "timing_profile": timings,
    }
    _log(verbose, f"detector total={total_detector_sec:.2f}s")
    return df, depth_df, summary, src, resid, valid, candidate_valid
