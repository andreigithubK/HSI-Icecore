#!/usr/bin/env python3
"""Unified RC4 command line. JSON configuration is private; no shell evaluation."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("command",choices=["preflight","section","pilot","recovery","viewer","fullwell","well-plan","well-section"])
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--workers",type=int)
    p.add_argument("--scan")
    p.add_argument("--plan-only",action="store_true")
    a=p.parse_args()
    cfg=json.loads(a.config.read_text())
    def path(key):
        v=Path(cfg[key]).expanduser()
        if not v.is_absolute():p.error(f"{key} must be absolute")
        return str(v)
    output=str(a.output.expanduser().absolute())
    workers=a.workers or (10 if a.command=="pilot" else 12)
    if workers<1:p.error("workers must be positive")
    if a.command=="well-plan":
        if Path(cfg["output_root"]).expanduser().resolve()!=Path(output).resolve():
            p.error("well-plan --output must match config output_root")
        cmd=[sys.executable,str(ROOT/"tools/plan_well.py"),"--config",str(a.config)]
        if a.scan:cmd+=["--scan",a.scan]
        if a.plan_only:cmd.append("--metadata-only")
        return subprocess.run(cmd).returncode
    if a.command=="well-section":
        if not a.scan:p.error("well-section requires --scan")
        cmd=[sys.executable,str(ROOT/"tools/run_well_section.py"),"--config",str(a.config),"--scan",a.scan,"--out",output]
        if not a.plan_only:cmd.append("--execute")
        return subprocess.run(cmd).returncode
    code=path("v13_code")
    run=path("v13_run")
    python=sys.executable # preserve calling venv
    env=os.environ.copy()
    env.pop("PYTHONPATH",None)
    env.update(PYTHONNOUSERSITE="1",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1",MPLBACKEND="Agg")
    if a.command in ("preflight","section"):
        cmd=[python,str(ROOT/"tools/replay_v13_one.py"),"--v13-code",code,"--v13-run",run,
             "--rc3-code",str(Path(code)/"engine"),"--hsi-root",path("hsi_root"),"--metadata",path("metadata"),
             "--output",output,"--python",python,"--scan","HSIUM-2010","--section","269"]
        if a.command=="section" and not a.plan_only:cmd.append("--execute")
    elif a.command in ("pilot","recovery"):
        cmd=[python,str(ROOT/"tools/portable_v15.py"),a.command,"--code",code,"--root",run,"--out",output,
             "--workers",str(workers)]
        if cfg.get("noise_params"):cmd.extend(["--noise-params",path("noise_params")])
        if a.plan_only:cmd.append("--plan-only")
    elif a.command=="viewer":
        if a.plan_only:p.error("Viewer does not support plan-only")
        cmd=[python,str(ROOT/"upstream/viewer_v6_1/tools/build_rc4_viewer.py"),"--review-dir",path("review"),
             "--hdr-root",path("hdr_root"),"--out",output,"--workers",str(workers)]
        if cfg.get("background_root"):cmd.extend(["--background-root",path("background_root")])
        if cfg.get("bubble_profiles"):cmd.extend(["--bubble-profiles",path("bubble_profiles")])
    else:
        cmd=[python,str(Path(code)/"fullwell.py"),"--root",output,"--old-output-root",path("old_output_root"),
             "--old-config",path("old_config"),"--hsi-root",path("hsi_root"),"--noise-params",path("noise_params"),
             "--frozen",path("frozen_run"),"--workers",str(workers)]
        if a.plan_only:cmd.append("--plan-only")
        if Path(output).exists():p.error("Fullwell requires a fresh output here; use archived native CLI for audited resume")
    print("[RC4]",a.command,"interpreter:",python,flush=True)
    return subprocess.run(cmd,env=env).returncode

if __name__=="__main__":raise SystemExit(main())
