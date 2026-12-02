#!/usr/bin/env bash
# Only after an independently verified frozen full-well v13 archive is mounted.
set -Eeuo pipefail
: "${RC4_PYTHON:?Set RC4_PYTHON to the native RC3 virtualenv executable}"
: "${RC4_V13_CODE:?Set RC4_V13_CODE to the original v13 source root}"
: "${RC4_V13_RUN:?Set RC4_V13_RUN to the frozen full-well v13 output root}"
: "${RC4_V15_OUT:?Set RC4_V15_OUT to a NEW output directory}"
root="$(cd "$(dirname "$0")/.." && pwd)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
(cd "$root/upstream/v15_blue_nir" && sha256sum -c package.sha256)
"$RC4_PYTHON" -u "$root/upstream/v15_blue_nir/run_recovery.py" \
  --code "$RC4_V13_CODE" --root "$RC4_V13_RUN" --out "$RC4_V15_OUT" \
  --workers "${RC4_WORKERS:-12}" "$@"
