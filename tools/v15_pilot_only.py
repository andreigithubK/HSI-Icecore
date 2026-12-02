#!/usr/bin/env python3
"""Replay the nine checksum-gated v15 acquisitions; never launch extension jobs."""
import argparse
import json
import os
import shutil
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
UPSTREAM = ROOT / "upstream/v15_blue_nir"
sys.path.insert(0, str(UPSTREAM))
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
os.environ["MPLBACKEND"] = "Agg"

def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("code", "root", "out"):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--workers", type=int, default=10)
    p.add_argument("--plan-only", action="store_true")
    args = p.parse_args()
    import run_recovery as r
    code, root, out = (getattr(args, name).resolve() for name in ("code", "root", "out"))
    r.require(1 <= args.workers <= 10, "Pilot requires 1–10 workers")
    r.require(all(out != x and x not in out.parents and out not in x.parents for x in (code, root)),
              "Output must be disjoint from both inputs")
    r.require(not out.exists(), "Use a fresh output path")
    engine, cfg = r.frozen.verify_inputs(code, root)
    baseline = r.readcsv(root / "review/fullwell_bubble_primary.csv")
    statuses = r.readcsv(root / "review/fullwell_status.csv")
    plan = r.frozen.selection(baseline, statuses)
    ids = plan.loc[plan.action.eq("RUN_NIR_D"), "DataID"].tolist()
    pilots = list(r.s.read(UPSTREAM / "pilot_replay.json"))
    r.require(len(pilots) == 9 and set(pilots) <= set(ids), "Frozen pilot inventory changed")
    print("[PILOT ONLY]", len(pilots), "acquisitions:", ", ".join(pilots), flush=True)
    if args.plan_only:
        return 0
    native = engine.cal.plan_table().set_index("DataID").loc[pilots]
    pixels = (native.r1-native.r0) * (native.c1-native.c0)
    reserve = int(pixels.nlargest(args.workers).sum() * 224 * 4 * 1.5 + 105 * 2**30)
    free = shutil.disk_usage(out.parent).free
    print(f"[DISK] {free / 2**30:.1f} GiB free, conservative estimate {reserve / 2**30:.1f} GiB")
    r.require(free >= reserve, "Insufficient space")
    out.mkdir()
    for mode in r.MODES[1:]:
        dest = out / mode
        dest.mkdir()
        config = engine.native.rebase_config(cfg, root, dest)
        config["metadata_csv"] = cfg["metadata_csv"]
        r.require(Path(config["output_root"]).resolve() == dest / "ALHIC-2501"
                  and all(config[key] == cfg[key] for key in ("detector", "shape", "profile")),
                  "Invalid branch configuration")
        engine.write(dest / "geometry_config.json", config)
    records = []
    gate = r.process_group(code, root, out, pilots, args.workers, len(pilots), records, time.monotonic())
    passed = len(gate) == len(pilots) and all(
        item["status"] == "COMPLETE" and item["pilot_replay"] for item in gate)
    report = {"status": "PASS" if passed else "FAIL", "scope": "nine_gated_acquisitions_only",
              "recovered": sum(item.get("recovered", 0) for item in gate),
              "expected_recovered": 955, "records": gate}
    (out / "pilot_regression.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return 0 if passed else 2

if __name__ == "__main__":
    raise SystemExit(main())
