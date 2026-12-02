#!/usr/bin/env python3
"""Read the frozen v13 baseline and recover only previously unsupported windows."""
import argparse
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from pathlib import Path
import os
import shutil
import subprocess
import tarfile
import time
import traceback

import numpy as np
import pandas as pd

import frozen_v13 as frozen
from frozen_v13 import readcsv, require
from geometry_pilot import image_mask, coords, s
from nir_pilot import grids as nir_grids
from routing import MODES, SHAPES, STATUS, make_profile, merge_scan
from viewer import write_viewer, measured_crop

HERE = Path(__file__).resolve().parent
PROFILE = "bubble_physics_profiles_rc3.csv"
OBJECTS = "bubble_object_table_rc3.csv"
PRODUCTS = ("routed_profile.csv", "routed_objects.csv.gz", "seam_matches.csv",
            "native_routes.npz", "measured_crop.png")


def fixed_bands(wavelength, usable):
    nir = nir_grids(wavelength, usable)["D"]
    blue = np.flatnonzero(usable & (wavelength >= 452) & (wavelength <= 500))
    require(len(blue) == len(nir) == 18, "Expected 18 channels in each wing")
    require(np.allclose(wavelength[blue[[0, -1]]], [452.79, 497.72], atol=.005, rtol=0)
            and np.allclose(wavelength[nir[[0, -1]]], [850.06, 897.29], atol=.005, rtol=0),
            "Fixed measured wing wavelengths changed")
    return {"BLUE": blue, "NIR": nir, "JOINT": np.sort(np.r_[blue, nir])}


def band_clipping(raw, roi, grids, shape):
    top, bottom, left, right = roi
    require((bottom-top, right-left) == shape, "Clipping ROI differs from baseline")
    clip = {mode: np.empty(shape, dtype=bool) for mode in grids if mode != "JOINT"}
    for i in range(0, shape[0], 64):
        stop = min(i + 64, shape[0])
        block = np.asarray(raw[top+i:top+stop, left:right, :])
        for mode, mask in clip.items():
            mask[i:stop] = (block[..., grids[mode]] == 4095).any(axis=-1)
    if "JOINT" in grids:
        clip["JOINT"] = clip["BLUE"] | clip["NIR"]
    return clip


def run_branch(engine, code, root, out, did, geom, row, shared, fresh, quality,
               mode, indices, sat, original_quality_hash, old_summary):
    scan = out / "scans" / did / mode
    scan.mkdir()
    dest = out / mode
    sample = dest / "ALHIC-2501" / did
    np.savez(shared / "quality.npz", **dict(quality, sat=sat))
    payload = dict(fresh, detector_band_indices=indices.tolist(),
                   quality_sha256=engine.sha(shared / "quality.npz"), experiment=mode,
                   saturation_policy="any selected band clipped",
                   all_native_quality_sha256=original_quality_hash)
    engine.write(shared / "contract.json", payload)
    engine.write(scan / "contract.json", payload)
    context = s.read(root / "context.json")["native_args"]
    env = engine.native.native_roi_environment(os.environ, geom)
    env.update(RC4_V11_SHARED=str(shared), PYTHONUNBUFFERED="1")
    command = [context["rc3_python"], str(code / "engine/run_new_core_workflow_rc3.py"),
               "--config", str(dest / "geometry_config.json"), "--dataid", did,
               "--noise-params-json", context["noise_params"],
               "--allow-manual-detector-window", "--skip-overview", "--skip-preview"]
    print(f"[{did}] {mode} native detector, shapes and profiles", flush=True)
    with (scan / "engine.log").open("w") as log:
        subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    engine.native.inspect_outputs(dest, did, geom, require_marker=False)
    summary = s.read(s.one(sample / "bubbles", "*_summary.json"))
    require(summary["summary"]["selected_band_indices"] == indices.tolist()
            and float(summary["config"]["threshold_mad"]) == .7, "Wrong effective detector")
    require(summary["summary"]["rc4_side_margin_effective_px"] ==
            old_summary["summary"]["rc4_side_margin_effective_px"], "Side margins changed")
    require(np.isclose(summary["config"]["pixel_size_um"], old_summary["config"]["pixel_size_um"]),
            "Across-track pixel pitch changed")
    support = image_mask(sample / "bubbles", "*_center_support.png")
    bubbles = image_mask(sample / "shape", "*_bubble_mask.png")
    for name in (PROFILE, OBJECTS):
        shutil.copy2(sample / "physics" / name, scan / name)
    from bubble_area import augment
    # Calibrated by the caller on the exact audited ROI.
    augment(scan, row, support, bubbles, summary)
    objects = readcsv(scan / OBJECTS)
    seeds = readcsv(s.one(sample / "bubbles", "*_bubbles.csv"))
    require(s.coords_set(coords(objects)) == s.coords_set(coords(seeds)), "Seed inventory changed")
    return support, bubbles, objects, readcsv(scan / PROFILE)


def run_scan(code, root, out, did):
    engine, detector = s.load_engine(code, root)
    base, _ = engine.standards()
    plan = engine.cal.plan_table()
    row = next(plan.loc[plan.DataID.eq(did)].itertuples(index=False))
    audit_row = readcsv(root / "chosen.csv").set_index("DataID", drop=False).loc[did]
    geometry = engine.Geometry.from_audit(audit_row)
    old = root / "scans" / did
    saved = s.read(old / "complete.json")["files"]
    require(saved == engine.fingerprint(root, did), "Original v13 acquisition fingerprint changed")
    engine.native.inspect_outputs(root, did, geometry)
    cfg, old_summary = s.config(root, did, detector)
    contract = s.read(root / "shared" / did / "contract.json")
    cofile = root / "panels" / did / "coefficients.csv"
    require(engine.sha(cofile) == contract["coefficients_sha256"], "Frozen coefficients changed")
    for field, name in [("native_header", "source_header_sha256"), ("dark_header", "dark_header_sha256")]:
        require(engine.sha(Path(contract[field])) == contract[name], f"Frozen {field} changed")

    scan = out / "scans" / did
    scan.mkdir(parents=True)
    panel = out / "panels" / did
    panel.mkdir(parents=True)
    shutil.copy2(cofile, panel / "coefficients.csv")
    co = readcsv(cofile)
    modes = fixed_bands(base.wavelength_nm.to_numpy(), base.usable_common_gain.eq(1).to_numpy())
    strict = co.sort_values("band").strict_band.eq(1).to_numpy()
    modes = {mode: grid for mode, grid in modes.items() if strict[grid].all()}
    require(modes, "Neither wing has strict measured calibration")
    sample = root / "ALHIC-2501" / did
    supports = {"A": image_mask(sample / "bubbles", "*_center_support.png")}
    bubbles = {"A": image_mask(sample / "shape", "*_bubble_mask.png")}
    objects = {"A": readcsv(old / OBJECTS)}
    baseline = readcsv(old / PROFILE)
    shared = out / "shared" / did
    try:
        engine.prepare_cube(row, base, co, out)
        fresh = s.read(shared / "contract.json")
        for field in ("calibrated_sha256", "roi", "detector_band_indices"):
            require(fresh[field] == contract[field], f"Rebuilt cube differs in {field}")
        old_quality = root / "shared" / did / "quality.npz"
        require(s.sha(old_quality) == contract["quality_sha256"], "Frozen native quality changed")
        with np.load(shared / "quality.npz") as q, np.load(old_quality) as a:
            quality = dict(q)
            require(np.array_equal(quality["sat"], a["sat"]), "Native all-band clipping changed")
        source, _ = engine.cal.open_scan(row, base.wavelength_nm.to_numpy())
        raw = source.open_memmap(interleave="bip", writable=False)
        clipping = band_clipping(raw, contract["roi"], modes, supports["A"].shape)
        del raw, source
        require(all(not (clipped & ~quality["sat"]).any() for clipped in clipping.values()),
                "Wing clipping lies outside all-band clipping")
        original_hash = engine.sha(shared / "quality.npz")
        (shared / "quality.npz").rename(shared / "quality_all_native.npz")
        checks = s.read(HERE / "pilot_replay.json").get(did)
        for mode in (key for key in MODES[1:] if key in modes):
            sd, bd, od, pd_ = run_branch(engine, code, root, out, did, geometry, row, shared, fresh,
                                         quality, mode, modes[mode], clipping[mode], original_hash,
                                         old_summary)
            frozen.compare_columns(baseline, pd_, ["depth_center_m", "depth_left_m", "depth_right_m"])
            require(baseline[STATUS].eq("EDGE_EXCLUDED").equals(pd_[STATUS].eq("EDGE_EXCLUDED")),
                    "Branch edge exclusions differ from v13")
            if checks:
                require(frozen.digest(sd) == checks[mode]["support"]
                        and frozen.digest(bd) == checks[mode]["bubble"]
                        and frozen.coord_digest(od) == checks[mode]["coordinates"],
                        f"Measured {mode} pilot replay changed")
            supports[mode], bubbles[mode], objects[mode] = sd, bd, od

        profile_cfg = s.read(out / "JOINT" / "geometry_config.json")["profile"]
        profile, census, duplicates, routes, mask = make_profile(
            baseline, supports, bubbles, objects, row.d0, row.d1, cfg.pixel_size_um,
            old_summary["summary"]["rc4_side_margin_effective_px"], cfg.shape_patch_radius_px,
            profile_cfg["min_area_bubbles"], profile_cfg["min_orientation_count"],
        )
        frozen.compare_columns(baseline, profile, ["depth_center_m", "depth_left_m", "depth_right_m"])
        require(saved == engine.fingerprint(root, did), "Original v13 partitions changed")
        recovered = baseline[STATUS].eq("LOW_SUPPORT") & profile[STATUS].eq("PASS")
        if checks:
            require(set(modes) == set(MODES[1:]), "Measured replay missing a calibrated wing")
            require(int(recovered.sum()) == checks["recovered"], "Measured window replay changed")
        profile_cols = list(dict.fromkeys(["depth_center_m", *SHAPES] + [
            c for c in profile if c.startswith(("rc4_", "support_pixels_", "objects_", "shape_"))
        ]))
        profile[profile_cols].to_csv(scan / "routed_profile.csv", index=False)
        census.to_csv(scan / "routed_objects.csv.gz", index=False, compression="gzip")
        duplicates.to_csv(scan / "seam_matches.csv", index=False)
        np.savez_compressed(scan / "native_routes.npz", routed_bubble=mask,
                            **{f"route_{mode}": m for mode, m in routes.items()},
                            **{f"sat_{mode}": m for mode, m in clipping.items()})
        measured_crop(old / "HDR.png", routes, mask, row.d0, row.d1, scan / "measured_crop.png")
        record = dict(DataID=did, status="COMPLETE", recovered=int(recovered.sum()),
                      remaining=int((baseline[STATUS].eq("LOW_SUPPORT") & ~recovered).sum()),
                      modes=",".join(modes), seam_duplicates=len(duplicates), pilot_replay=bool(checks))
        record["sha256"] = {name: s.sha(scan / name) for name in PRODUCTS}
        engine.write(scan / "complete.json", record)
        return record
    finally:
        for name in ("calibrated.npy", "preview_rgb.npy"):
            (shared / name).unlink(missing_ok=True)


def work(code, root, out, did):
    try:
        return run_scan(code, root, out, did)
    except Exception as exc:
        scan = out / "scans" / did
        scan.mkdir(parents=True, exist_ok=True)
        (scan / "error.txt").write_text(traceback.format_exc())
        return dict(DataID=did, status="HOLD", reason=str(exc))


def assemble(root, out, baseline, statuses, records):
    completed = {item["DataID"]: item for item in records if item["status"] == "COMPLETE"}
    parts, manifests, provenance = [], [], []
    state = statuses.set_index('DataID')
    for did, baseline_scan in baseline.groupby("RC4_scan_id", sort=False):
        entry = completed.get(did)
        old_path = Path(state.loc[did, "source_root"]) / "scans" / did / PROFILE
        original = readcsv(old_path)
        baseline_scan = baseline_scan.copy()
        frozen.compare_columns(baseline_scan.reset_index(drop=True), original, ["depth_center_m", STATUS])
        for column in frozen.EXTRA:
            baseline_scan[column] = original[column].where(original[STATUS].eq("PASS")).to_numpy()
        provenance.append(dict(DataID=did, baseline_profile=str(old_path),
                               baseline_sha256=s.sha(old_path), routed_profile=(
                                   str(out / "scans" / did / "routed_profile.csv") if entry else "")))
        routed = None
        if entry:
            scan = out / "scans" / did
            for name, digest in entry["sha256"].items():
                require(s.sha(scan / name) == digest, f"Recovery file changed: {did}/{name}")
                manifests.append(dict(DataID=did, product=name, path=str(scan / name), sha256=digest))
            routed = readcsv(scan / "routed_profile.csv")
        merged = merge_scan(baseline_scan, routed)
        merged["RC4_geometry_QC"] = "HOLD_DEPTH_SCALE" if did in frozen.HOLD_GEOM else "BASELINE_GEOMETRY"
        if entry:
            require(merged.RC4_detector_source.eq("BLUE_NIR_ROUTED_PROVISIONAL").sum() == entry["recovered"],
                    f"Recovery count changed for {did}")
        merged.index = baseline_scan.index
        parts.append(merged)
    output = pd.concat(parts).sort_index()
    keep = output.RC4_detector_source.ne("BLUE_NIR_ROUTED_PROVISIONAL")
    pd.testing.assert_frame_equal(baseline.loc[keep], output.loc[keep, baseline.columns],
                                  check_exact=True, check_dtype=False)
    for name, digest in frozen.REF["v13_review_sha256"].items():
        require(s.sha(root / "review" / name) == digest, f"Frozen review changed: {name}")
    output.to_csv(out / "fullwell_bubble_primary_v15.csv", index=False)
    pd.DataFrame(provenance).to_csv(out / "profile_provenance.csv", index=False)
    pd.DataFrame([dict(product=name, path=str(root / "review" / name), sha256=digest)
                  for name, digest in frozen.REF["v13_review_sha256"].items()]).to_csv(
                      out / "frozen_v13_products.csv", index=False)
    pd.DataFrame(manifests).to_csv(out / "routed_partition_manifest.csv", index=False)
    results = pd.DataFrame(records).drop(columns="sha256", errors="ignore")
    results.to_csv(out / "fallback_summary.csv", index=False)
    crops = {did: out / "scans" / did / "measured_crop.png" for did in completed}
    write_viewer(out / "RC4_fullwell_v15_measured_viewer.html", output, statuses, crops, results)
    archive = Path.home() / f"{out.name}_QC.tar.gz"
    with tarfile.open(archive, "x:gz") as result:
        for name in ("fullwell_bubble_primary_v15.csv", "routed_partition_manifest.csv",
                     "fallback_plan.csv", "fallback_summary.csv", "profile_provenance.csv",
                     "frozen_v13_products.csv", "RC4_fullwell_v15_measured_viewer.html"):
            result.add(out / name, arcname=name)
        for error in (out / "scans").glob("*/error.txt"):
            result.add(error, arcname=str(error.relative_to(out)))
    print(f"[REVIEW] {archive}", flush=True)
    print(output.RC4_detector_source.value_counts().to_string(), flush=True)


def process_group(code, root, out, ids, workers, total, records, started):
    group_start = len(records)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        queue = {pool.submit(work, code, root, out, did): did for did in ids}
        while queue:
            done, _ = wait(queue, timeout=15, return_when=FIRST_COMPLETED)
            for future in done:
                did = queue.pop(future)
                try:
                    item = future.result()
                except Exception as exc:
                    item = dict(DataID=did, status="HOLD", reason=str(exc))
                records.append(item)
                print(f"[{len(records)}/{total}] {did} {item['status']} "
                      f"recovered={item.get('recovered', '--')} {item.get('reason', '')}", flush=True)
            if not done or queue:
                finished = len(records)
                elapsed = time.monotonic() - started
                remaining = (elapsed / finished) * (total - finished) if finished else float("nan")
                print(f"[PROGRESS] {finished}/{total}, elapsed={elapsed:.0f}s, approx ETA={remaining:.0f}s", flush=True)
            if done:
                pd.DataFrame(records).drop(columns="sha256", errors="ignore").to_csv(
                    out / "partial_status.csv", index=False)
    return records[group_start:]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("code", "root", "out"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--plan-only", action="store_true")
    args = parser.parse_args()
    code, root, out = [getattr(args, name).resolve() for name in ("code", "root", "out")]
    require(args.workers > 0, "Invalid worker count")
    require(all(out != p and p not in out.parents and out not in p.parents for p in (code, root)),
            "Output directory must be disjoint from both inputs")
    engine, cfg = frozen.verify_inputs(code, root)
    baseline = readcsv(root / "review/fullwell_bubble_primary.csv")
    statuses = readcsv(root / "review/fullwell_status.csv")
    plan = frozen.selection(baseline, statuses)
    plan["action"] = plan.action.replace({"RUN_NIR_D": "RUN_BLUE_NIR_ROUTED"})
    ids = plan.loc[plan.action.eq("RUN_BLUE_NIR_ROUTED"), "DataID"].tolist()
    pilots = list(s.read(HERE / "pilot_replay.json"))
    require(set(pilots) <= set(ids), "Measured replay inventory differs from recovery queue")
    print(f"[PLAN] {len(ids)} acquisitions and {plan.loc[plan.DataID.isin(ids), 'original_low_windows'].sum()} window targets")
    if args.plan_only:
        return 0
    native_plan = engine.cal.plan_table().set_index("DataID").loc[ids]
    pixels = (native_plan.r1-native_plan.r0) * (native_plan.c1-native_plan.c0)
    reserve = int(pixels.nlargest(args.workers).sum() * 224 * 4 * 1.5 + 105 * 2**30)
    free = shutil.disk_usage(out.parent).free
    print(f"[DISK] {free / 2**30:.1f} GiB free, estimated requirement {reserve / 2**30:.1f} GiB")
    require(free >= reserve, "Insufficient space for three detector branches")
    out.mkdir(parents=True)
    for mode in MODES[1:]:
        dest = out / mode
        dest.mkdir()
        config = engine.native.rebase_config(cfg, root, dest)
        config["metadata_csv"] = cfg["metadata_csv"]
        require(Path(config["output_root"]).resolve() == dest / "ALHIC-2501"
                and all(config[key] == cfg[key] for key in ("detector", "shape", "profile")),
                "Invalid branch configuration")
        engine.write(dest / "geometry_config.json", config)
    plan.to_csv(out / "fallback_plan.csv", index=False)
    started = time.monotonic()
    records = []
    gate = process_group(code, root, out, pilots, min(10, args.workers), len(ids), records, started)
    require(all(item["status"] == "COMPLETE" and item["pilot_replay"] for item in gate),
            "Pilot replay differs from the measured archive. Check partial_status.csv and per-scan logs.")
    process_group(code, root, out, [did for did in ids if did not in pilots],
                  args.workers, len(ids), records, started)
    assemble(root, out, baseline, statuses, records)
    return 0 if all(item["status"] == "COMPLETE" for item in records) else 2


if __name__ == "__main__":
    raise SystemExit(main())
