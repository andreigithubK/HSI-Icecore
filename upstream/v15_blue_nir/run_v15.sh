#!/usr/bin/env bash
set -Eeuo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
rc3="${RC3_CODE_ROOT:-$HOME/HSI-icecores_rc3_lab_20260726_r10_workflow_uv}"
source "$rc3/lab_paths.env"
code="${RC4_V13_CODE:-$HOME/RC4_fullwell_v13}"
root="$OUTPUT_ROOT/_rc4_runs/ALHIC2501_RC4_v13_fullwell"
out="$OUTPUT_ROOT/_rc4_runs/ALHIC2501_RC4_v15_BLUE_NIR_$(TZ=America/Denver date +%Y%m%d_%H%M%S_%Z)_$$"
printf "Run log: %s.log\n" "$out"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
(cd "$here" && sha256sum -c package.sha256)
"$rc3/.venv/bin/python" -u "$here/run_recovery.py" --code "$code" --root "$root" \
    --out "$out" --workers "${RC4_WORKERS:-12}" "$@" 2>&1 | tee "$out.log"
