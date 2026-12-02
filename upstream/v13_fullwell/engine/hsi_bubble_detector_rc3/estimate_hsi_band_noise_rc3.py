#!/usr/bin/env python3
from __future__ import annotations

# RC3 external release path shim: allow direct script execution.
from pathlib import Path as _RC3Path
import sys as _rc3_sys
_rc3_root = _RC3Path(__file__).resolve().parents[1]
if str(_rc3_root) not in _rc3_sys.path:
    _rc3_sys.path.insert(0, str(_rc3_root))

import argparse
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
import matplotlib.pyplot as plt

from hsi_bubble_detector_rc3.hsi_cube_io_rc3 import (
    find_metadata_row,
    resolve_data_dir,
    load_envi_cube,
    write_json,
)

try:
    from hsi_bubble_detector_rc3.hsi_cube_io_rc3 import load_envi_references
except ImportError:
    def load_envi_references(data_dir):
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


def mad_sigma(x: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return np.nan
    med = np.nanmedian(x)
    return float(1.4826 * np.nanmedian(np.abs(x - med)))


def _as_band_matrix(arr: np.ndarray, n_bands: int) -> np.ndarray | None:
    if arr is None:
        return None
    a = np.asarray(arr, dtype=np.float32)
    if a.ndim < 2:
        return None
    if a.shape[-1] != n_bands:
        for ax, n in enumerate(a.shape):
            if n == n_bands:
                a = np.moveaxis(a, ax, -1)
                break
    if a.shape[-1] != n_bands:
        return None
    return a.reshape(-1, n_bands)


def per_band_median(arr: np.ndarray | None, n_bands: int) -> np.ndarray:
    m = _as_band_matrix(arr, n_bands)
    if m is None:
        return np.full(n_bands, np.nan, dtype=float)
    return np.nanmedian(m, axis=0).astype(float)


def per_band_mad(arr: np.ndarray | None, center: np.ndarray, n_bands: int) -> np.ndarray:
    m = _as_band_matrix(arr, n_bands)
    if m is None:
        return np.full(n_bands, np.nan, dtype=float)
    return np.array([mad_sigma(m[:, i] - center[i]) for i in range(n_bands)], dtype=float)


def per_band_std(arr: np.ndarray | None, n_bands: int) -> np.ndarray:
    m = _as_band_matrix(arr, n_bands)
    if m is None:
        return np.full(n_bands, np.nan, dtype=float)
    return np.nanstd(m, axis=0).astype(float)


def per_band_highpass_noise(arr: np.ndarray | None, n_bands: int, filter_size: int, stride: int = 1, progress_label: str = "") -> np.ndarray:
    if arr is None:
        return np.full(n_bands, np.nan, dtype=float)
    a = np.asarray(arr, dtype=np.float32)
    if a.shape[-1] != n_bands:
        for ax, n in enumerate(a.shape):
            if n == n_bands:
                a = np.moveaxis(a, ax, -1)
                break
    if a.shape[-1] != n_bands:
        return np.full(n_bands, np.nan, dtype=float)
    if stride and stride > 1:
        a = a[::stride, ::stride, :]
    filt = max(3, int(filter_size))
    out = np.full(n_bands, np.nan, dtype=float)
    for bi in range(n_bands):
        if progress_label and (bi == 0 or (bi + 1) % 25 == 0 or bi == n_bands - 1):
            print(f"[{progress_label}] band {bi + 1}/{n_bands}", flush=True)
        x = a[:, :, bi].astype(np.float32)
        med = ndi.median_filter(x, size=filt)
        out[bi] = mad_sigma(x - med)
    return out


def longest_true_run(mask: np.ndarray) -> tuple[int, int] | None:
    mask = np.asarray(mask, dtype=bool)
    best = None
    start = None
    for i, v in enumerate(mask):
        if v and start is None:
            start = i
        if (not v or i == len(mask) - 1) and start is not None:
            end = i if not v else i + 1
            if best is None or (end - start) > (best[1] - best[0]):
                best = (start, end)
            start = None
    return best


def contiguous_candidates(df: pd.DataFrame, good: np.ndarray, args) -> pd.DataFrame:
    wvl = pd.to_numeric(df["wavelength_nm"], errors="coerce").to_numpy(float)
    rows = []
    start = None
    label_id = 0
    for i, ok in enumerate(good):
        if ok and start is None:
            start = i
        if ((not ok) or i == len(good) - 1) and start is not None:
            end = i if not ok else i + 1
            if end - start >= int(args.min_window_bands):
                label_id += 1
                sub = df.iloc[start:end]
                rows.append({
                    "label": f"reference_window_{label_id}",
                    "band_left": int(sub["band"].iloc[0]),
                    "band_right_inclusive": int(sub["band"].iloc[-1]),
                    "min_nm": float(wvl[start]),
                    "max_nm": float(wvl[end - 1]),
                    "n_bands": int(end - start),
                    "median_instrument_snr": float(pd.to_numeric(sub.get("instrument_snr"), errors="coerce").median()),
                    "min_instrument_snr": float(pd.to_numeric(sub.get("instrument_snr"), errors="coerce").min()),
                    "median_throughput_fraction": float(pd.to_numeric(sub.get("throughput_fraction"), errors="coerce").median()),
                    "min_throughput_fraction": float(pd.to_numeric(sub.get("throughput_fraction"), errors="coerce").min()),
                })
            start = None
    return pd.DataFrame(rows)


def select_reference_data_dir(metadata_csv: str, science_row: dict, science_data_dir: Path, args) -> tuple[str, Path, str]:
    """Choose the single upper-light scan whose WHITEREF/DARKREF defines the session SNR."""
    if args.reference_data_id:
        ref_row = find_metadata_row(metadata_csv, args.reference_data_id)
        return str(ref_row.get("DataID", args.reference_data_id)), resolve_data_dir(metadata_csv, ref_row), "explicit_reference_data_id"

    if args.reference_select == "current":
        return str(science_row.get("DataID", args.data_id)), science_data_dir, "current_scan_reference"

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
    return str(ref_row.get("DataID", "")), resolve_data_dir(metadata_csv, ref_row), "same_section_top_light_reference"


def build_reference_snr_table(w_ref: np.ndarray, d_ref: np.ndarray | None, wavelengths_nm: np.ndarray, args) -> pd.DataFrame:
    n_bands = int(w_ref.shape[-1])
    if wavelengths_nm is None or len(wavelengths_nm) != n_bands:
        wavelengths_nm = np.arange(n_bands, dtype=float)

    white_med = per_band_median(w_ref, n_bands)
    white_std = per_band_std(w_ref, n_bands)
    dark_med = per_band_median(d_ref, n_bands) if d_ref is not None else np.zeros(n_bands, dtype=float)
    dark_mad = per_band_mad(d_ref, dark_med, n_bands) if d_ref is not None else np.zeros(n_bands, dtype=float)
    white_hp_noise = per_band_highpass_noise(
        w_ref, n_bands, args.ref_noise_filter_size, stride=args.ref_stride,
        progress_label=("white reference high-pass noise" if args.verbose else ""),
    )
    lamp_signal = white_med - dark_med
    combined_noise = np.sqrt(np.square(white_hp_noise) + np.square(dark_mad))
    instrument_snr = np.abs(lamp_signal) / np.where(combined_noise > 0, combined_noise, np.nan)
    pos = np.where(lamp_signal > 0, lamp_signal, np.nan)
    max_signal = np.nanmax(pos) if np.isfinite(pos).any() else np.nan
    throughput = lamp_signal / max_signal if np.isfinite(max_signal) and max_signal > 0 else np.full(n_bands, np.nan)

    sat_frac = np.zeros(n_bands, dtype=float)
    if args.saturation_value is not None:
        mat = _as_band_matrix(w_ref, n_bands)
        if mat is not None:
            sat_frac = np.nanmean(mat >= float(args.saturation_value), axis=0).astype(float)

    return pd.DataFrame({
        "band": np.arange(n_bands, dtype=int),
        "wavelength_nm": np.asarray(wavelengths_nm, dtype=float),
        "white_ref_median": white_med,
        "white_ref_std": white_std,
        "dark_ref_median": dark_med,
        "dark_ref_mad": dark_mad,
        "lamp_signal_white_minus_dark": lamp_signal,
        "throughput_fraction": throughput,
        "white_ref_highpass_noise": white_hp_noise,
        "ref_combined_noise": combined_noise,
        "instrument_snr": instrument_snr,
        "white_ref_saturation_fraction": sat_frac,
    })


def choose_reference_window(df: pd.DataFrame, args) -> tuple[dict, pd.DataFrame]:
    wvl = pd.to_numeric(df["wavelength_nm"], errors="coerce").to_numpy(float)
    good = np.isfinite(wvl)
    good &= pd.to_numeric(df["instrument_snr"], errors="coerce").fillna(-np.inf).to_numpy(float) >= float(args.min_instrument_snr)
    good &= pd.to_numeric(df["throughput_fraction"], errors="coerce").fillna(-np.inf).to_numpy(float) >= float(args.min_throughput_frac)
    good &= pd.to_numeric(df.get("white_ref_saturation_fraction", 0), errors="coerce").fillna(0).to_numpy(float) <= float(args.max_saturation_frac)

    # Trim edge bands after reference-good masking.
    edge = int(args.edge_margin_bands)
    if edge > 0 and len(good) > 2 * edge:
        good[:edge] = False
        good[-edge:] = False

    cand = contiguous_candidates(df, good, args)
    run = longest_true_run(good)
    if run is None:
        return {
            "recommended": False,
            "source": "reference_white_dark_only",
            "reason": "No contiguous reference-good wavelength run met thresholds.",
            "criteria": criteria_dict(args),
        }, cand

    a, b = run
    sub = df.iloc[a:b]
    rec = {
        "recommended": True,
        "source": "reference_white_dark_only",
        "detector_recommendation_basis": "single upper-light WHITEREF/DARKREF pair only; no bottom-core image metrics used",
        "band_left": int(sub["band"].iloc[0]),
        "band_right_inclusive": int(sub["band"].iloc[-1]),
        "spec_min_nm": float(sub["wavelength_nm"].iloc[0]),
        "spec_max_nm": float(sub["wavelength_nm"].iloc[-1]),
        "det_min_nm": float(sub["wavelength_nm"].iloc[0]),
        "det_max_nm": float(sub["wavelength_nm"].iloc[-1]),
        "n_bands": int(len(sub)),
        "median_instrument_snr": float(pd.to_numeric(sub["instrument_snr"], errors="coerce").median()),
        "min_instrument_snr": float(pd.to_numeric(sub["instrument_snr"], errors="coerce").min()),
        "median_throughput_fraction": float(pd.to_numeric(sub["throughput_fraction"], errors="coerce").median()),
        "min_throughput_fraction": float(pd.to_numeric(sub["throughput_fraction"], errors="coerce").min()),
        "criteria": criteria_dict(args),
        "instrumental_window_nm": {
            "min_nm": float(sub["wavelength_nm"].iloc[0]),
            "max_nm": float(sub["wavelength_nm"].iloc[-1]),
            "n_bands": int(len(sub)),
            "basis": "reference_good = instrument_snr and throughput thresholds from WHITEREF/DARKREF",
        },
        "use_for_detector_args": {
            "det_min_nm": float(sub["wavelength_nm"].iloc[0]),
            "det_max_nm": float(sub["wavelength_nm"].iloc[-1]),
            "spec_min_nm": float(sub["wavelength_nm"].iloc[0]),
            "spec_max_nm": float(sub["wavelength_nm"].iloc[-1]),
        },
    }
    return rec, cand


def criteria_dict(args) -> dict:
    return {
        "min_instrument_snr": float(args.min_instrument_snr),
        "min_throughput_frac": float(args.min_throughput_frac),
        "max_saturation_frac": float(args.max_saturation_frac),
        "edge_margin_bands": int(args.edge_margin_bands),
        "min_window_bands": int(args.min_window_bands),
        "ref_noise_filter_size": int(args.ref_noise_filter_size),
        "ref_stride": int(args.ref_stride),
    }


def make_reference_snr_plot(df: pd.DataFrame, rec: dict, out_path: Path, title: str) -> None:
    x = pd.to_numeric(df["wavelength_nm"], errors="coerce")
    fig, axes = plt.subplots(5, 1, figsize=(11, 11), sharex=True)

    def p(ax, col, label, ylabel):
        if col in df.columns:
            ax.plot(x, pd.to_numeric(df[col], errors="coerce"), label=label)
        ax.set_ylabel(ylabel)
        ax.grid(True, alpha=0.25)
        if ax.lines:
            ax.legend(loc="best", fontsize=8)

    p(axes[0], "white_ref_median", "white/grey reference median", "white ref")
    p(axes[1], "dark_ref_median", "dark reference median", "dark ref")
    p(axes[2], "lamp_signal_white_minus_dark", "white-dark lamp signal", "signal")
    p(axes[3], "ref_combined_noise", "combined reference noise", "noise")
    p(axes[4], "instrument_snr", "instrument SNR", "SNR")
    axes[4].set_xlabel("Wavelength, nm")

    if rec.get("recommended"):
        for ax in axes:
            ax.axvspan(rec["spec_min_nm"], rec["spec_max_nm"], alpha=0.18)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def parse_args():
    p = argparse.ArgumentParser(description="Reference-only RC3 SNR estimator from one scan's WHITEREF/DARKREF pair.")
    p.add_argument("data_id", nargs="?", help="DataID used to resolve the scan; science-core pixels are not analyzed")
    p.add_argument("--bottom-dataid", default=None, help="alias for positional data_id")
    p.add_argument("--session-id", default=None)
    p.add_argument("--metadata", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--reference-select", choices=["current", "same-section-top"], default="same-section-top")
    p.add_argument("--reference-data-id", default=None, help="explicit DataID whose WHITEREF/DARKREF pair should be used")
    p.add_argument("--top-ref-min-toplight", type=float, default=50.0)
    p.add_argument("--top-ref-max-bottomlight", type=float, default=10.0)
    p.add_argument("--min-instrument-snr", type=float, default=20.0)
    p.add_argument("--min-throughput-frac", type=float, default=0.15)
    p.add_argument("--max-saturation-frac", type=float, default=0.001)
    p.add_argument("--saturation-value", type=float, default=None)
    p.add_argument("--ref-noise-filter-size", type=int, default=9)
    p.add_argument("--ref-stride", type=int, default=2)
    p.add_argument("--edge-margin-bands", type=int, default=2)
    p.add_argument("--min-window-bands", type=int, default=8)
    # Deprecated/no-op compatibility flags from previous experimental builds.
    p.add_argument("--basis", default="refs")
    p.add_argument("--roi-rows", default=None)
    p.add_argument("--roi-cols", default=None)
    p.add_argument("--no-metadata-roi", action="store_true")
    p.add_argument("--stride", type=int, default=2)
    p.add_argument("--source-min-nm", type=float, default=430.0)
    p.add_argument("--source-max-nm", type=float, default=750.0)
    p.add_argument("--noise-filter-size", type=int, default=9)
    p.add_argument("--flat-gradient-quantile", type=float, default=0.5)
    p.add_argument("--min-core-snr", type=float, default=10.0)
    p.add_argument("--min-core-throughput-frac", type=float, default=0.15)
    p.add_argument("--min-finite-frac", type=float, default=0.95)
    p.add_argument("--science-blue-max-nm", type=float, default=560.0)
    p.add_argument("--science-nir-min-nm", type=float, default=800.0)
    p.add_argument("--science-mid-min-nm", type=float, default=520.0)
    p.add_argument("--science-mid-max-nm", type=float, default=850.0)
    p.add_argument("--sample-image-max-dim", type=int, default=1400)
    p.add_argument("--sample-image-pmin", type=float, default=1.0)
    p.add_argument("--sample-image-pmax", type=float, default=99.0)
    p.add_argument("--sample-image-epsilon", type=float, default=1e-6)
    p.add_argument("--no-sample-images", action="store_true")
    p.add_argument("--verbose", action="store_true")
    args = p.parse_args()
    if args.bottom_dataid:
        args.data_id = args.bottom_dataid
    if not args.data_id and not args.reference_data_id:
        p.error("provide --reference-data-id, or a bottom DataID/--bottom-dataid to locate a same-section top-light reference")
    return args


def main() -> int:
    args = parse_args()
    t0 = time.perf_counter()
    out_label = args.data_id or args.reference_data_id
    outdir = Path(args.output_dir) / "reference_snr" / out_label
    outdir.mkdir(parents=True, exist_ok=True)

    if args.data_id:
        science_row = find_metadata_row(args.metadata, args.data_id)
        science_data_dir = resolve_data_dir(args.metadata, science_row)
    else:
        science_row = {"DataID": args.reference_data_id}
        science_data_dir = Path(".")

    ref_data_id, ref_data_dir, ref_source = select_reference_data_dir(args.metadata, dict(science_row), Path(science_data_dir), args)
    print(f"Reference-only SNR estimator")
    print(f"DataID context: {args.data_id or ''} (science cube not analyzed for noise)")
    print(f"Reference selection: {ref_source}; reference DataID={ref_data_id}; reference dir={ref_data_dir}")

    # Load main reference scan only for wavelength metadata. The bottom cube is not loaded.
    ref_row = find_metadata_row(args.metadata, ref_data_id)
    ref_cube, wvls, fwhm, envi_meta, hdr = load_envi_cube(resolve_data_dir(args.metadata, ref_row))
    del ref_cube
    print(f"Reference wavelengths loaded from: {hdr}")

    w_ref, d_ref, w_hdr, d_hdr = load_envi_references(ref_data_dir)
    if w_ref is None:
        raise SystemExit(f"No WHITEREF found for reference scan {ref_data_id} in {ref_data_dir}")
    if d_ref is None:
        print("[WARN] No DARKREF found; using zero dark estimate. Prefer a scan with both WHITEREF and DARKREF.")

    print(f"Loaded WHITEREF {getattr(w_ref, 'shape', None)} from {w_hdr}")
    if d_ref is not None:
        print(f"Loaded DARKREF {getattr(d_ref, 'shape', None)} from {d_hdr}")

    df = build_reference_snr_table(w_ref, d_ref, wvls, args)
    df["reference_data_id"] = ref_data_id
    df["reference_source"] = ref_source
    df["white_ref_header"] = str(w_hdr) if w_hdr else ""
    df["dark_ref_header"] = str(d_hdr) if d_hdr else ""

    rec, cand = choose_reference_window(df, args)
    rec["session_id"] = args.session_id or ""
    rec["bottom_data_id_context"] = args.data_id or ""
    rec["science_data_id"] = args.data_id or ""
    rec["reference_data_id"] = ref_data_id
    rec["reference_source"] = ref_source
    rec["reference_data_dir"] = str(ref_data_dir)
    rec["white_ref_header"] = str(w_hdr) if w_hdr else ""
    rec["dark_ref_header"] = str(d_hdr) if d_hdr else ""
    rec["bottom_core_metrics_used"] = False
    rec["science_window_images_written"] = False

    csv_path = outdir / f"{out_label}_reference_snr.csv"
    cand_path = outdir / f"{out_label}_reference_snr_candidate_windows.csv"
    rec_path = outdir / f"{out_label}_reference_snr_window.json"
    plot_path = outdir / f"{out_label}_reference_snr.png"

    df.to_csv(csv_path, index=False)
    cand.to_csv(cand_path, index=False)
    write_json(rec_path, rec)
    make_reference_snr_plot(df, rec, plot_path, f"{out_label} reference-only SNR; reference={ref_data_id}")

    print(f"Wrote: {csv_path}")
    print(f"Wrote: {cand_path}")
    print(f"Wrote: {rec_path}")
    print(f"Wrote: {plot_path}")
    if rec.get("recommended"):
        print(f"Reference SNR window: {rec['spec_min_nm']:.1f}–{rec['spec_max_nm']:.1f} nm")
    print(f"[TIMER] total reference-only SNR run: {time.perf_counter() - t0:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
