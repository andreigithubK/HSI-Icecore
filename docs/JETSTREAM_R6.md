# Revision 6 measured acceptance

Run from revision 6 directory; use the previously validated revision 4 venv. This benchmark supplies original calibration explicitly, tests the generic orchestration without changing the detector, and compares native output with archived v13.

```bash
source ../ICE_RC4_portable_20261130/replay.env
export RC4_PYTHON="$PWD/../ICE_RC4_portable_20261130_r4/.venv/bin/python"
export GENERAL_OUT="$(dirname "$RC4_V13_RUN")/portable_general_HSIUM-2010_$(date +%Y%m%d_%H%M%S)"
"$RC4_PYTHON" - <<'PY'
import json,os
from pathlib import Path
root=Path(os.environ["RC4_V13_RUN"])
source=Path.cwd()/"upstream/v13_fullwell"
ctx=json.loads((root/"context.json").read_text())
cfg=dict(well_id="ALHIC-2501",metadata=str(source/"plan.csv"),
         hsi_root=os.environ["HSI_ROOT"],output_root=os.environ["GENERAL_OUT"],
         pixel_size_um=100,workers=12,roi_mode="metadata",selection={},
         calibration=dict(standards=str(source/"common_gain_and_reference_diagnostics.csv"),
                          coefficients_dir=str(root/"panels"),noise_params=ctx["native_args"]["noise_params"],
                          native_config=ctx["config"]))
Path("well.json").write_text(json.dumps(cfg,indent=2)+"\n")
PY
"$RC4_PYTHON" tools/run_well_section.py --config well.json --scan HSIUM-2010 --out "$GENERAL_OUT"
"$RC4_PYTHON" -u tools/run_well_section.py --config well.json --scan HSIUM-2010 --out "$GENERAL_OUT" --execute
"$RC4_PYTHON" tools/compare_csv.py --archived "$RC4_V13_RUN/ALHIC-2501/HSIUM-2010/physics/bubble_physics_profiles_rc3.csv" --replayed "$GENERAL_OUT/ALHIC-2501/HSIUM-2010/physics/bubble_physics_profiles_rc3.csv" --scan HSIUM-2010 --report "$GENERAL_OUT/native_regression.json"
```

For independent portable v15 pilot (separate fresh directory):
```bash
export PILOT_OUT="$(dirname "$RC4_V13_RUN")/portable_v15_clean_$(date +%Y%m%d_%H%M%S)"
"$RC4_PYTHON" -u tools/portable_v15.py pilot --code "$PWD/upstream/v13_fullwell" --root "$RC4_V13_RUN" --out "$PILOT_OUT" --workers 10 --plan-only
"$RC4_PYTHON" -u tools/portable_v15.py pilot --code "$PWD/upstream/v13_fullwell" --root "$RC4_V13_RUN" --out "$PILOT_OUT" --workers 10
```

Expect 955 recovered windows, nine completed; compare native detector masks and coordinates. This adapter passed on Jetstream in r6 after the logging patch. Both tests retain original data mounts and archived scientific references.
