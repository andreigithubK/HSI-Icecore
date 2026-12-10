#!/usr/bin/env bash
# Reusable pre/post-publication source gate; no archive or measured inputs.
set -Eeuo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$root"
export PYTHONNOUSERSITE=1
unset PYTHONPATH PYTHONHOME
out="${1:?Supply a fresh report directory outside the checkout}"
mkdir -p "$(dirname "$out")"
mkdir "$out"
out="$(realpath "$out")"
exec > >(tee "$out/source_gate.log") 2>&1
git rev-parse HEAD
git status --short
bash tools/install_venv.sh
.venv/bin/python examples/00_metadata_demo.py --output "$out/metadata_demo"
if command -v node >/dev/null; then node upstream/viewer_v6_1/tools/test_enhance.js; else echo 'SKIP optional JavaScript test (Node.js missing)'; fi
printf 'PASS public source gate; measured stages not executed\n' | tee "$out/status.txt"
