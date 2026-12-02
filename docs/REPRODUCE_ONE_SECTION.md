# One measured top+bottom section: reproducibility gate

**Target:** HSIUM-2010 (section 269), ALHIC-2501. This gate must pass before any further full-well recovery or GitHub publication. A v13 full-well archive alone is insufficient: it needs the original measured ENVI header+binary, matching dark reference and archived same-acquisition calibration coefficients.

## Input path contract (replace values with your actual mounted paths)

```bash
export RC4_PORTABLE="$PWD"  # from repository root
export RC4_V13_CODE="$HOME/RC4_fullwell_v13"
export RC4_V13_RUN="/hsidata/hsioutput/_rc4_runs/ALHIC2501_RC4_v13_fullwell"
export RC3_CODE_ROOT="$HOME/HSI-icecores_rc3_lab_20260726_r10_workflow_uv"
export HSI_ROOT="/data/icecores/July2026"
export RC4_METADATA="/absolute/path/to/rc4_operational_metadata.csv"
export RC4_ONE_OUT="/hsidata/hsioutput/_rc4_runs/portable_replay_HSIUM-2010_20261130"
export RC4_PYTHON="$RC3_CODE_ROOT/.venv/bin/python"
```

**Important:** the v13 plan may contain original absolute input paths. A clean WSL installation may need to mount the source data at equivalent paths rather than silently rewrite the archived metadata. The script refuses an input directory outside `HSI_ROOT`. Match the original operational CSV and source hashes. Do not overwrite the v13 directory.

## Check and native replay

```bash
"$RC4_PYTHON" tools/replay_v13_one.py \
  --v13-code "$RC4_V13_CODE" \
  --v13-run "$RC4_V13_RUN" \
  --rc3-code "$RC3_CODE_ROOT" \
  --hsi-root "$HSI_ROOT" \
  --metadata "$RC4_METADATA" \
  --output "$RC4_ONE_OUT" \
  --scan HSIUM-2010 --section 269 --python "$RC4_PYTHON"
# Above is a read-only preflight and does NOT execute science.

"$RC4_PYTHON" tools/replay_v13_one.py \
  --v13-code "$RC4_V13_CODE" --v13-run "$RC4_V13_RUN" \
  --rc3-code "$RC3_CODE_ROOT" --hsi-root "$HSI_ROOT" \
  --metadata "$RC4_METADATA" --output "$RC4_ONE_OUT" \
  --scan HSIUM-2010 --section 269 --python "$RC4_PYTHON" --execute
```

This is a **source-level adaptation**, assembled from actual v15 native invocation contracts; it passed on Jetstream using the original v13 checkout and existing RC3 virtual environment after preserving the Python executable symlink path. It uses original v13 `parallel.py`, the frozen per-scan panel coefficients, the engine's raw ENVI `prepare_cube` step, original `run_new_core_workflow_rc3.py` detector/shape/physics modules, and archived geometry. It writes native outputs to an isolated fresh directory, checks them against the frozen per-scan native physics CSV, and emits `native_regression.json`. If the v13 source's API differs, stop and audit the original code rather than suppressing the error or changing thresholds.

The script checks the seven frozen v13 review hashes via the source baseline table. When present, inspect `native_one_scan.log`, `reproduction_inputs.json`, and `native_regression.json` for details. A **PASS** requires same depth keys and all shared quantities equal within `rtol=atol=1e-10`, no added/missing columns, and successful native validation. Geometric, optical, and other full-well aggregate products require further independent comparison before scientific release.

## v15 recovery only after v13 full-well restoration

```bash
export RC4_V15_OUT="/hsidata/hsioutput/_rc4_runs/portable_v15_recovery_<unique_id>"
RC4_WORKERS=12 bash tools/run_v15_recovery.sh --plan-only
# Remove --plan-only only after reading the frozen pilot gate and checking disk space.
```

The full v15 recovery is 145 acquisitions, not the requested one-scan reproducibility smoke test. The measured pilot replay in `evidence/` is archived evidence, not a replacement for running on the clean host.

## Viewer v5

```bash
export RC4_REVIEW="$RC4_V13_RUN/review"
export RC4_VIEWER_OUT="/absolute/path/to/output/ALHIC2501_RC4_v5.html"
export RC4_HDR_ROOT="$RC4_V13_RUN"  # optional
RC4_WORKERS=12 bash tools/build_viewer.sh
```

The viewer requires measured HDR PNGs and archived review tables; it must report missing images rather than generating substitute pixels. HTML can embed actual archived HDRs or use `--mode directory` to keep external assets.
