#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
CODE="${RC3_CODE_ROOT:-$HOME/HSI-icecores_rc3_lab_20260726_r10_workflow_uv}"
source "$CODE/lab_paths.env"
PY="$CODE/.venv/bin/python"
ROOT="$OUTPUT_ROOT/_rc4_runs/ALHIC2501_RC4_v13_fullwell"
FROZEN="$OUTPUT_ROOT/_rc4_runs/ALHIC2501_v12_1_bubble_parallel_last20"
OLD_CONFIG="${RC3_ORIGINAL_CONFIG:-$OUTPUT_ROOT/_batch/by_core/ALHIC-2501/runs/20261020T171525_ALHIC-2501_w6_p31846/workflow_config.json}"
mkdir -p "$ROOT"
exec 9>"$ROOT/.fullwell.lock"; flock -n 9 || { echo 'Full-well run already active'; exit 2; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
(cd "$HERE"; sha256sum -c package.sha256)
"$PY" -u "$HERE/fullwell.py" --root "$ROOT" --frozen "$FROZEN" --workers "${RC4_WORKERS:-12}" --old-output-root "$OUTPUT_ROOT" --old-config "$OLD_CONFIG" --hsi-root "$HSI_ROOT" --noise-params "$CODE/defaults/session_noise_params_rc3_REFERENCE_ONLY_DEFAULT.json" "$@" 2>&1 | tee -a "$ROOT/batch.log"
