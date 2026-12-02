#!/usr/bin/env python3
"""Run an isolated derived v15 entry point; preserve original upstream bytes."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
UPSTREAM = ROOT / "upstream/v15_blue_nir"

def replace_once(path, old, new):
    text = path.read_text()
    if text.count(old) != 1:
        raise RuntimeError(f"Unexpected upstream source: {path.name}")
    path.write_text(text.replace(old, new, 1))

def stage(dest):
    shutil.copytree(UPSTREAM, dest, ignore=shutil.ignore_patterns("__pycache__"))
    replace_once(dest / "saturation_pilot.py",
        "ctx=read(root/'context.json');require(Path(ctx['native_args']['rc3_code']).resolve()==(code/'engine').resolve(),'Wrong v13 engine location')",
        """ctx=read(root/'context.json')
    source=ctx['source']
    require(bool(source),'Missing frozen source inventory')
    for name,expected in source.items():
        require((code/name).is_file() and sha(code/name)==expected,'Frozen v13 source changed: '+name)""")
    replace_once(dest / "run_recovery.py",
        'command = [context["rc3_python"],',
        'command = [sys.executable,')
    replace_once(dest / "run_recovery.py", "import os\n", "import os\nimport sys\n")
    replace_once(dest / "run_recovery.py",
        '"--noise-params-json", context["noise_params"],',
        '"--noise-params-json", os.environ["RC4_VERIFIED_NOISE"],')
    replace_once(dest / "run_recovery.py",
        'config["metadata_csv"] = cfg["metadata_csv"]',
        'config["metadata_csv"] = cfg["metadata_csv"]\n        config["python"] = sys.executable')
    # Logging only: preserve all upstream science and other warning categories.
    replace_once(dest / "run_recovery.py", "import pandas as pd\n",
        """import pandas as pd
import warnings
warnings.filterwarnings("ignore", message=r"DataFrame is highly fragmented.*",
                        category=pd.errors.PerformanceWarning, module=r"^bubble_area$")
""")
    replace_once(dest / "run_recovery.py", "wait(queue, timeout=15,", "wait(queue, timeout=10,")
    replace_once(dest / "run_recovery.py",
        'remaining = (elapsed / finished) * (total - finished) if finished else float("nan")',
        'remaining = "pending (parallel tasks)" if queue else "0s"')
    replace_once(dest / "run_recovery.py",
        'approx ETA={remaining:.0f}s',
        'pending={len(queue)}, worker slots={workers}, ETA={remaining}')
    # Use the already validated source hashes in the frozen manifest.
    replace_once(dest / "frozen_v13.py",
        "require(p.sha(Path(ctx['native_args']['noise_params']))==m['noise_params'],'Frozen noise params changed')",
        "require(p.sha(Path(__import__('os').environ['RC4_VERIFIED_NOISE']))==m['noise_params'],'Frozen noise params changed')")
    pilot = dest / "portable_pilot.py"
    shutil.copy2(ROOT / "tools/v15_pilot_only.py", pilot)
    replace_once(pilot, 'UPSTREAM = ROOT / "upstream/v15_blue_nir"', 'UPSTREAM = Path(__file__).resolve().parent')
    replace_once(pilot, 'config["metadata_csv"] = cfg["metadata_csv"]',
                 'config["metadata_csv"] = cfg["metadata_csv"]\n        config["python"] = sys.executable')
    return dest

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["pilot", "recovery"])
    p.add_argument("--code", required=True, type=Path)
    p.add_argument("--root", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--noise-params", type=Path)
    p.add_argument("--workers", type=int)
    p.add_argument("--plan-only", action="store_true")
    args = p.parse_args()
    import json
    code, root, out = (x.resolve() for x in (args.code,args.root,args.out))
    if any(out == x or out in x.parents or x in out.parents for x in (code,root)):
        p.error("Output must be disjoint from source and archived run")
    if out.exists():
        p.error("Choose a new output directory")
    manifest = json.loads((root/"_batch/rc4/reprocessing_manifest.json").read_text())["input_hashes"]
    noise = (args.noise_params or code/"engine/defaults/session_noise_params_rc3_REFERENCE_ONLY_DEFAULT.json").resolve()
    if hashlib.sha256(noise.read_bytes()).hexdigest() != manifest["noise_params"]:
        p.error("Noise parameters differ from frozen manifest")
    subprocess.run(["sha256sum","-c","package.sha256"],cwd=UPSTREAM,check=True)
    env = os.environ.copy()
    env.update(RC4_VERIFIED_NOISE=str(noise),OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1",MPLBACKEND="Agg")
    # Do not inherit an old environment's import path.
    env.pop("PYTHONPATH",None)
    env["PYTHONNOUSERSITE"]="1"
    with tempfile.TemporaryDirectory(prefix="rc4-v15-runtime-") as tmp:
        stage(Path(tmp)/"v15")
        runner = Path(tmp)/"v15"/("portable_pilot.py" if args.mode=="pilot" else "run_recovery.py")
        cmd=[sys.executable,"-u",str(runner),"--code",str(code),"--root",str(root),
             "--out",str(out),"--workers",str(args.workers or (10 if args.mode=="pilot" else 12))]
        if args.plan_only:cmd.append("--plan-only")
        print("[PORTABLE V15] interpreter:",sys.executable,flush=True)
        return subprocess.run(cmd,env=env).returncode

if __name__=="__main__":
    raise SystemExit(main())
