#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
run_new_core_workflow_rc3.py

Core-processing workflow for one laboratory HSI core scan.

This script does not run the noise estimator. It reads an existing
session_noise_params_rc3.json file and applies its spectral window to the
bubble detector.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import shutil
import time
import re
from pathlib import Path
from typing import Any, Dict

import pandas as pd


def here() -> Path:
    return Path(__file__).resolve().parent


def load_config(path: Path) -> Dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def pth(x: Any) -> Path:
    return Path(str(x)).expanduser()


def resolve_existing_or_config_relative(path_like: Any, config_path: Path, release_root: Path) -> Path:
    """Resolve absolute paths, config-relative paths, and release-root-relative paths.

    Used for bundled external layer CSVs such as external_layers/ALHIC2302_external_layers_rc3.csv.
    """
    p = Path(str(path_like)).expanduser()
    if p.is_absolute():
        return p
    candidates = [
        config_path.resolve().parent / p,
        release_root / p,
        Path.cwd() / p,
    ]
    for c in candidates:
        if c.exists():
            return c
    # Return config-relative path for clearer diagnostics even if it does not exist.
    return config_path.resolve().parent / p


def find_dataid_col(df: pd.DataFrame) -> str:
    for c in df.columns:
        if str(c).lower().replace("_", "") == "dataid":
            return c
    raise SystemExit(f"Could not find DataID column in columns: {list(df.columns)}")


def get_metadata_row(metadata_csv: Path, dataid: str) -> pd.Series:
    df = pd.read_csv(metadata_csv, dtype=str, keep_default_na=False)
    dc = find_dataid_col(df)
    hit = df[df[dc].astype(str).str.strip() == str(dataid).strip()]
    if len(hit) != 1:
        raise SystemExit(
            f"Expected exactly one metadata row for DataID={dataid}; found {len(hit)} in {metadata_csv}"
        )
    row = hit.iloc[0]
    core_id = str(row.get("CoreID", "")).strip()
    core_dir = str(row.get("CoreDir", "")).strip()
    if not core_id or not core_dir:
        raise SystemExit(f"DataID={dataid} is missing CoreID/CoreDir in {metadata_csv}")
    return row


def write_one_row_scan_list(path: Path, dataid: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"DataID": [dataid]}).to_csv(path, index=False)


def safe_filename_part(value: Any) -> str:
    """Return a compact filesystem-safe metadata label for product filenames."""
    text = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value or "").strip())
    return text.strip("._-")


def script(root: Path, rel: str) -> Path:
    p = root / rel
    if not p.exists():
        raise SystemExit(f"Missing script: {p}")
    return p


def run_cmd(cmd, dry_run: bool, log_file: Path, label: str) -> None:
    line = " ".join(str(x) for x in cmd)
    print(f"\n[STEP] {label}", flush=True)
    print("[CMD]", line, flush=True)
    log_file.parent.mkdir(parents=True, exist_ok=True)
    with log_file.open("a", encoding="utf-8") as f:
        f.write(f"\n[STEP] {label}\n{line}\n")
    t0 = time.perf_counter()
    if not dry_run:
        with log_file.open("a", encoding="utf-8") as f:
            proc = subprocess.Popen(
                [str(x) for x in cmd],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
            )
            assert proc.stdout is not None
            for out_line in proc.stdout:
                print(out_line, end="", flush=True)
                f.write(out_line)
                f.flush()
            rc = proc.wait()
        if rc != 0:
            raise subprocess.CalledProcessError(rc, [str(x) for x in cmd])
    dt = time.perf_counter() - t0
    print(f"[TIMER] {label}: {dt:.1f}s", flush=True)
    with log_file.open("a", encoding="utf-8") as f:
        f.write(f"[TIMER] {label}: {dt:.3f}s\n")




def find_latest_detector_output_dir(detector_root: Path, dataid: str) -> Path:
    """Return the newest detector output directory for one DataID.

    The detector itself writes timestamped directories under detector_root.  The
    downstream physics for the lab workflow must use the detector products from
    the same core/sample run, not older products left by previous attempts and
    not products from other samples.  We identify the current run by the newest
    bubbles CSV for this DataID and pass that directory to the per-sample
    depth/shape/physics stages.
    """
    if not detector_root.exists():
        raise SystemExit(f"Detector root does not exist after detector step: {detector_root}")
    patterns = [
        f"{dataid}_bottom_v0_bubbles.csv",
        f"{dataid}*bubbles*.csv",
    ]
    seen = []
    for pat in patterns:
        seen.extend(detector_root.rglob(pat))
    dirs = []
    used = set()
    for csv in seen:
        d = csv.parent
        key = str(d.resolve())
        if key in used:
            continue
        used.add(key)
        # Prefer directories that also have the cropped RGB/QA products.  Do not
        # require every diagnostic because users may run detector-only variants.
        dirs.append(d)
    if not dirs:
        raise SystemExit(f"No detector bubbles CSV found for DataID={dataid} under {detector_root}")
    return max(dirs, key=lambda d: max((p.stat().st_mtime for p in d.glob('*') if p.is_file()), default=d.stat().st_mtime))

def add_flag_value(cmd, flag: str, val: Any) -> None:
    if val is None or val == "":
        return
    cmd.extend([flag, str(val)])


def add_bool(cmd, flag: str, val: Any) -> None:
    if bool(val):
        cmd.append(flag)


def add_detector_options(cmd, det: Dict[str, Any]) -> None:
    mapping = [
        ("--roi-rows", "roi_rows"),
        ("--roi-cols", "roi_cols"),
        ("--pixel-size-um", "pixel_size_um"),
        ("--max-bands", "max_bands"),
        ("--det-min-nm", "det_min_nm"),
        ("--det-max-nm", "det_max_nm"),
        ("--spec-min-nm", "spec_min_nm"),
        ("--spec-max-nm", "spec_max_nm"),
        ("--spectral-mode", "spectral_mode"),
        ("--spectral-calibration", "spectral_calibration"),
        ("--reference-select", "reference_select"),
        ("--source", "source"),
        ("--wiener-size", "wiener_size"),
        ("--median-size", "median_size"),
        ("--threshold-mad", "threshold_mad"),
        ("--min-distance-px", "min_distance_px"),
        ("--max-spots", "max_spots"),
        ("--progress-every-spots", "progress_every_spots"),
        ("--edge-margin-px", "edge_margin_px"),
        ("--ignore-left-px", "ignore_left_px"),
        ("--ignore-right-px", "ignore_right_px"),
        ("--ignore-top-px", "ignore_top_px"),
        ("--ignore-bottom-px", "ignore_bottom_px"),
        ("--shape-patch-radius-px", "shape_patch_radius_px"),
        ("--depth-bin-cm", "depth_bin_cm"),
        ("--export-review-crops", "export_review_crops"),
        ("--core-aoi-mode", "core_aoi_mode"),
        ("--core-aoi-margin-rows", "core_aoi_margin_rows"),
        ("--core-aoi-margin-cols", "core_aoi_margin_cols"),
        ("--core-aoi-min-height-frac", "core_aoi_min_height_frac"),
        ("--core-aoi-min-width-frac", "core_aoi_min_width_frac"),
        ("--core-aoi-max-width-frac", "core_aoi_max_width_frac"),
        ("--core-aoi-min-area-frac", "core_aoi_min_area_frac"),
        ("--core-aoi-max-area-frac", "core_aoi_max_area_frac"),
        ("--core-aoi-smooth-sigma", "core_aoi_smooth_sigma"),
        ("--core-aoi-texture-low-sigma", "core_aoi_texture_low_sigma"),
        ("--core-aoi-texture-smooth-sigma", "core_aoi_texture_smooth_sigma"),
    ]
    for flag, key in mapping:
        if key in det:
            add_flag_value(cmd, flag, det[key])
    add_bool(cmd, "--verbose", det.get("verbose", False))
    add_bool(cmd, "--no-qa", det.get("no_qa", False))
    add_bool(cmd, "--no-core-mask-auto", det.get("no_core_mask_auto", False))
    add_bool(cmd, "--no-core-aoi-texture", det.get("no_core_aoi_texture", False))
    add_bool(cmd, "--allow-core-aoi-full-frame-fallback", det.get("allow_core_aoi_full_frame_fallback", False))
    add_bool(cmd, "--no-core-aoi-qa", det.get("no_core_aoi_qa", False))
    if det.get("reference_data_id"):
        add_flag_value(cmd, "--reference-data-id", det["reference_data_id"])


def apply_noise_params(det: Dict[str, Any], noise_json: Path, allow_manual: bool) -> Dict[str, Any]:
    if not noise_json.exists():
        if allow_manual:
            print(f"[WARN] noise params JSON not found; using detector wavelengths from config: {noise_json}")
            return det
        raise SystemExit(f"Noise params JSON not found: {noise_json}\nRun run_session_noise_estimator_rc3.py first, or use --allow-manual-detector-window.")
    rec = json.loads(noise_json.read_text(encoding="utf-8"))
    if not rec.get("recommended", False):
        raise SystemExit(f"Noise params JSON does not contain a valid recommendation: {noise_json}")
    u = rec.get("use_for_detector_args") or {}
    det_min = u.get("det_min_nm", rec.get("det_min_nm", rec.get("spec_min_nm")))
    det_max = u.get("det_max_nm", rec.get("det_max_nm", rec.get("spec_max_nm")))
    spec_min = u.get("spec_min_nm", rec.get("spec_min_nm", det_min))
    spec_max = u.get("spec_max_nm", rec.get("spec_max_nm", det_max))
    if det_min is None or det_max is None or spec_min is None or spec_max is None:
        raise SystemExit(f"Noise params JSON missing detector/spec wavelength bounds: {noise_json}")
    det["det_min_nm"] = float(det_min)
    det["det_max_nm"] = float(det_max)
    det["spec_min_nm"] = float(spec_min)
    det["spec_max_nm"] = float(spec_max)
    print(f"[INFO] Using session detector window: {float(det_min):.1f}–{float(det_max):.1f} nm")
    print(f"[INFO] Using session spectral feature window: {float(spec_min):.1f}–{float(spec_max):.1f} nm")
    iw = rec.get("instrumental_window_nm")
    sw = rec.get("science_windows_nm")
    if iw:
        print(f"[INFO] Instrumental window: {iw.get('min_nm'):.1f}–{iw.get('max_nm'):.1f} nm")
    if sw:
        for k in ["blue_flat_window_nm", "mid_visible_texture_window_nm", "nir_flat_window_nm"]:
            ww = sw.get(k)
            if ww:
                print(f"[INFO] Science {k}: {ww.get('min_nm'):.1f}–{ww.get('max_nm'):.1f} nm")
    print(f"[INFO] Noise params JSON: {noise_json}")
    return det


def main() -> int:
    t_all = time.perf_counter()
    ap = argparse.ArgumentParser(description="Process one HSI core sample using existing RC3 reference-only spectral-window parameters.")
    ap.add_argument("--config", type=Path, required=True)
    ap.add_argument("--dataid", required=True)
    ap.add_argument("--noise-params-json", type=Path, default=None)
    ap.add_argument("--allow-manual-detector-window", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--recreate-output-root", action="store_true",
                    help="Delete and recreate output_root before running. Intended only for disposable patch-test directories.")
    ap.add_argument("--skip-detect", action="store_true")
    ap.add_argument("--skip-depth-map", action="store_true")
    ap.add_argument("--skip-shape", action="store_true")
    ap.add_argument("--skip-profiles", action="store_true")
    ap.add_argument("--skip-overview", action="store_true")
    ap.add_argument("--skip-preview", action="store_true")
    ap.add_argument("--external-layers-csv", type=Path, default=None,
                    help="Optional external age/event/anomaly layer CSV. Overrides scanner_config_rc3.json external_layers_csv. Path may be absolute or relative to the release/config directory.")
    args = ap.parse_args()

    root = here()
    cfg = load_config(args.config)
    py = cfg.get("python", sys.executable)
    dataid = str(args.dataid)

    metadata_csv = pth(cfg["metadata_csv"])
    metadata_row = get_metadata_row(metadata_csv, dataid)
    core_id = str(metadata_row.get("CoreID", "")).strip()
    core_dir = str(metadata_row.get("CoreDir", "")).strip()
    section_name = str(metadata_row.get("Tube_Section", "")).strip()
    section_file = safe_filename_part(section_name)
    product_prefix = f"{dataid}_{section_file}" if section_file else dataid
    if not section_name:
        print(f"[WARN] DataID={dataid} has no Tube_Section; filenames will use DataID only")
    else:
        print(f"[INFO] Section: {section_name}; product prefix: {product_prefix}")
    hsi_root_cfg = str(cfg.get("hsi_root", "") or "").strip()
    hsi_root = pth(hsi_root_cfg) if hsi_root_cfg else None

    output_root = pth(cfg["output_root"])
    config_core_id = str(cfg.get("core_id", "")).strip()
    config_core_dir = str(cfg.get("core_dir", "")).strip()
    if config_core_id and config_core_id != core_id:
        raise SystemExit(
            f"CoreID mismatch for {dataid}: metadata={core_id!r}, config={config_core_id!r}"
        )
    if config_core_dir and config_core_dir != core_dir:
        raise SystemExit(
            f"CoreDir mismatch for {dataid}: metadata={core_dir!r}, config={config_core_dir!r}"
        )
    if output_root.name != core_dir:
        raise SystemExit(
            f"Core-specific output root must end with CoreDir {core_dir!r}; got {output_root}"
        )
    if args.recreate_output_root:
        guard = str(output_root).replace("\\", "/").lower()
        if not ("temp" in guard or "test" in guard or "tmp" in guard):
            raise SystemExit(f"Refusing to delete output_root without temp/test/tmp in path: {output_root}")
        if output_root.exists():
            shutil.rmtree(output_root)
        output_root.mkdir(parents=True, exist_ok=True)

    noise_json = args.noise_params_json
    if noise_json is None:
        noise_json = pth(cfg.get("noise_params_json", ""))
    else:
        noise_json = pth(noise_json)
    if not noise_json:
        raise SystemExit("noise_params_json is not set. Provide a reference-only SNR window JSON.")

    # Operational per-sample layout.  One DataID is a self-contained unit:
    #
    #   <global_output_root>/<CoreID>/<DataID>/
    #
    # Here output_root is already the selected CoreID directory.
    #       bubbles/
    #       shape/
    #       physics/
    #       logs/
    #
    # There are no legacy bottom_v0 directories, timestamp suffixes, or repeated
    # DataID levels.  A rerun replaces only this sample's stage products.
    sample_root = output_root / dataid
    bubbles_root = sample_root / "bubbles"
    shape_root = sample_root / "shape"
    physics_root = sample_root / "physics"
    logs_root = sample_root / "logs"

    if not args.dry_run:
        if not args.skip_detect:
            for stage_dir in (bubbles_root, shape_root, physics_root):
                if stage_dir.exists():
                    shutil.rmtree(stage_dir)
        elif not args.skip_shape and shape_root.exists():
            shutil.rmtree(shape_root)
        elif not args.skip_profiles and physics_root.exists():
            shutil.rmtree(physics_root)

    for d in (bubbles_root, shape_root, physics_root, logs_root):
        d.mkdir(parents=True, exist_ok=True)

    log_file = logs_root / "workflow.log"
    if log_file.exists() and not args.dry_run:
        log_file.unlink()

    scan_list = logs_root / "scan_list.csv"
    write_one_row_scan_list(scan_list, dataid)

    depth_csv = physics_root / "strict_depth_map_rc3.csv"
    depth_summary = physics_root / "strict_depth_map_rc3_summary.txt"
    object_csv = physics_root / "bubble_object_table_rc3.csv"
    profile_csv = physics_root / "bubble_physics_profiles_rc3.csv"
    profile_summary = physics_root / "bubble_physics_profiles_rc3_summary.txt"
    overview_png = physics_root / f"{product_prefix}_bubble_physics_overview_rc3.png"
    overview_html = physics_root / f"{product_prefix}_bubble_physics_overview_rc3.html"
    preview_html = physics_root / f"{product_prefix}_pixel_review_rc3.html"

    det = apply_noise_params(dict(cfg.get("detector", {})), noise_json, args.allow_manual_detector_window)

    batch_id = cfg.get("batch_id", "scanner_hsi_rc3")

    if not args.skip_detect:
        cmd = [
            py, script(root, "hsi_bubble_detector_rc3/detect_bubbles_from_hsi_cube_rc3.py"),
            dataid, batch_id,
            "--metadata", metadata_csv,
            "--output-dir", bubbles_root,
            "--flat-output",
            "--product-prefix", product_prefix,
        ]
        if hsi_root is not None:
            cmd += ["--hsi-root", hsi_root]
        add_detector_options(cmd, det)
        run_cmd(cmd, args.dry_run, log_file, "detect bubbles from HSI cube")

    detector_products_root = bubbles_root
    print(f"[INFO] Detector products for {dataid}: {detector_products_root}", flush=True)

    if not args.skip_depth_map:
        cmd = [
            py, script(root, "bubble_physics_pipeline_rc3/build_strict_depth_map_rc3.py"),
            "--detector-root", detector_products_root,
            "--metadata", metadata_csv,
            "--scan-list", scan_list,
            "--out-csv", depth_csv,
            "--out-summary", depth_summary,
        ]
        if cfg.get("allow_bottom_aligned_fallback", False):
            cmd.append("--allow-bottom-aligned-fallback")
        run_cmd(cmd, args.dry_run, log_file, "build strict depth map")

    if not args.dry_run:
        dm=pd.read_csv(depth_csv)
        hit=dm[dm.DataID.astype(str)==dataid]
        if len(hit)!=1: raise ValueError('RC4 missing/ambiguous strict depth mapping')
        row=hit.iloc[0]
        expected=[float(metadata_row['RC4_roi_depth_top_m']),float(metadata_row['RC4_roi_depth_bottom_m'])]
        got=[float(row['image_depth_top_m']),float(row['image_depth_bottom_m'])]
        import math
        if row['mapping_status']!='ok' or row['mapping_source']!='detector_sidecar_exact_depth' or not all(math.isclose(a,b,rel_tol=0,abs_tol=1e-8) for a,b in zip(expected,got)):
            raise ValueError(f'RC4 strict depth map mismatch before shapes: expected {expected}, got {got}')
        px=[int(v.strip()) for v in str(metadata_row['PxDimensions']).split(',')]
        r0,r1,c0,c1=px
        if any(float(row[k])!=v for k,v in [('source_row0',r0),('source_row1',r1),('source_col0',c0),('source_col1',c1),('image_height_px',r1-r0),('image_width_px',c1-c0)]):
            raise ValueError('RC4 strict depth map native coordinates mismatch before shapes')
        print(f'[RC4 DEPTH VERIFIED] {dataid} {got}',flush=True)
    if not args.skip_shape:
        sh = cfg.get("shape", {})
        cmd = [
            py, script(root, "bubble_physics_pipeline_rc3/batch_build_bubble_shapes_and_background_rc3.py"),
            "--scan-list", scan_list,
            "--processed-root", detector_products_root,
            "--out-root", shape_root,
            "--metadata", metadata_csv,
            "--depth-map-csv", depth_csv,
            "--script", script(root, "bubble_physics_pipeline_rc3/build_bubble_shapes_and_background_rc3.py"),
            "--coord-mode", sh.get("coord_mode", "auto"),
            "--default-background-method", sh.get("default_background_method", "telea"),
            "--shape-progress-every", sh.get("shape_progress_every", 5000),
            "--flat-output",
            "--prefix", product_prefix,
            "--log-csv", logs_root / "shape_background_log.csv",
        ]
        run_cmd(cmd, args.dry_run, log_file, "build bubble shapes and background")

    if not args.skip_profiles:
        pr = cfg.get("profile", {})
        cmd = [
            py, script(root, "bubble_physics_pipeline_rc3/build_bubble_physics_profiles_rc3.py"),
            "--v10-root", shape_root,
            "--depth-map-csv", depth_csv,
            "--out-object-csv", object_csv,
            "--out-profile-csv", profile_csv,
            "--out-summary", profile_summary,
            "--window-m", pr.get("window_m", 0.025),
            "--step-m", pr.get("step_m", 0.005),
            "--smooth-m", pr.get("smooth_m", 0.30),
            "--edge-margin-m", pr.get("edge_margin_m", 0.02),
            "--segment-edge-exclusion-m", pr.get("segment_edge_exclusion_m", 0.025),
            "--min-valid-run-points", pr.get("min_valid_run_points", 2),
            "--min-valid-run-depth-m", pr.get("min_valid_run_depth_m", 0.005),
            "--side-edge-margin-px", pr.get("side_edge_margin_px", 8),
            "--min-area-bubbles", pr.get("min_area_bubbles", 5),
            "--min-volume-bubbles", pr.get("min_volume_bubbles", 5),
            "--min-orientation-elongation", pr.get("min_orientation_elongation", 1.20),
            "--min-orientation-count", pr.get("min_orientation_count", 5),
            "--min-spectral-bubbles", pr.get("min_spectral_bubbles", 5),
        ]
        run_cmd(cmd, args.dry_run, log_file, "build bubble physics profiles")

    external_cfg = args.external_layers_csv if args.external_layers_csv is not None else cfg.get("external_layers_csv", "")
    external = str(external_cfg or "").strip()
    external_path = resolve_existing_or_config_relative(external, args.config, root) if external else None
    has_external = bool(external_path) and external_path.exists()
    if external:
        if has_external:
            print(f"[INFO] External layers CSV: {external_path}")
        else:
            print(f"[WARN] External layers CSV not found; external overlays disabled: {external_path}")

    if not args.skip_overview:
        ov = cfg.get("overview", {})
        cmd = [
            py, script(root, "bubble_physics_pipeline_rc3/plot_bubble_physics_overview_rc3.py"),
            "--profile-csv", profile_csv,
            "--out-png", overview_png,
            "--out-html", overview_html,
            "--title", f"{ov.get('title', 'RC3 bubble physics profiles')} — {dataid} {section_name}".strip(),
            "--max-plot-gap-m", ov.get("max_plot_gap_m", 0.05),
            "--elongation-plot-max", ov.get("elongation_plot_max", 2.0),
            "--orientation-feather-length-scale", ov.get("orientation_feather_length_scale", 5.0),
            "--anomaly-color", ov.get("anomaly_color", "gray"),
            "--anomaly-span-alpha", ov.get("anomaly_span_alpha", 0.035),
            "--anomaly-line-alpha", ov.get("anomaly_line_alpha", 0.16),
            "--anomaly-linewidth", ov.get("anomaly_linewidth", 0.6),
        ]
        if has_external:
            cmd += ["--external-anomalies-csv", external_path,
                    "--out-anomalies-debug-csv", physics_root / f"{product_prefix}_external_layers_debug_rc3.csv"]
        run_cmd(cmd, args.dry_run, log_file, "plot bubble physics overview")

    if not args.skip_preview:
        pv = cfg.get("preview", {})
        cmd = [
            py, script(root, "bubble_physics_pipeline_rc3/build_pixel_review_html_rc3.py"),
            "--v10-root", shape_root,
            "--profile-csv", profile_csv,
            "--depth-map-csv", depth_csv,
            "--output-html", preview_html,
            "--section-name", section_name,
            "--elongation-plot-max", pv.get("elongation_plot_max", 2.0),
            "--orientation-feather-length-scale", pv.get("orientation_feather_length_scale", 5.0),
            "--display-depth-mode", pv.get("display_depth_mode", "valid-profile-range"),
            "--display-depth-pad-m", pv.get("display_depth_pad_m", 0.02),
            "--x-scale-mode", pv.get("x_scale_mode", "robust"),
            "--external-color", pv.get("external_color", "gray"),
            "--external-alpha", pv.get("external_alpha", 0.18),
            "--external-line-alpha", pv.get("external_line_alpha", 0.45),
            "--external-linewidth", pv.get("external_linewidth", 1.0),
            "--y-unit", pv.get("y_unit", "pixel"),
            "--section-filter", dataid,
            "--hide-empty-external-track",
        ]
        if pv.get("embed_images", True):
            cmd.append("--embed-images")
        if has_external:
            cmd += ["--external-layers-csv", external_path,
                    "--out-external-debug-csv", physics_root / f"{product_prefix}_external_layers_debug_rc3.csv"]
        run_cmd(cmd, args.dry_run, log_file, "build pixel review HTML")

    manifest = {
        "dataid": dataid,
        "tube_section": section_name,
        "product_prefix": product_prefix,
        "core_id": core_id,
        "core_dir": core_dir,
        "metadata_csv": str(metadata_csv),
        "hsi_root": str(hsi_root or ""),
        "output_root": str(output_root),
        "noise_params_json": str(noise_json),
        "sample_root": str(sample_root),
        "bubbles_root": str(bubbles_root),
        "detector_products_root": str(detector_products_root),
        "depth_csv": str(depth_csv),
        "shape_root": str(shape_root),
        "physics_root": str(physics_root),
        "logs_root": str(logs_root),
        "profile_csv": str(profile_csv),
        "overview_png": str(overview_png),
        "overview_html": str(overview_html),
        "preview_html": str(preview_html),
        "command_log": str(log_file),
        "uses_real_hsi_detector": True,
        "uses_existing_session_noise_params": True,
        "total_time_s": time.perf_counter() - t_all,
    }
    (logs_root / "run_manifest_rc3.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print("\nDONE")
    print(json.dumps(manifest, indent=2))
    print(f"[TIMER] total core workflow: {time.perf_counter() - t_all:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
