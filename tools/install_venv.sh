#!/usr/bin/env bash
# Install public source only; private data verification is separate.
set -Eeuo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
base="${RC4_BASE_PYTHON:-python3.12}"
venv="${RC4_VENV:-$root/.venv}"
unset PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1
"$base" -c 'import sys; assert sys.version_info[:2]==(3,12), "Python 3.12 required (measured reference: 3.12.13)"'
[[ ! -e "$venv" ]] || { echo "Choose a fresh venv: $venv exists" >&2; exit 2; }
"$base" -m venv "$venv"
"$venv/bin/python" -m pip install -r "$root/requirements.txt"
"$venv/bin/python" -m pip check
"$venv/bin/python" -c 'import sys,numpy,pandas,scipy,cv2,skimage,spectral,PIL,matplotlib; assert sys.prefix != sys.base_prefix; print(sys.executable)'
(cd "$root" && "$venv/bin/python" -m compileall -q tools upstream rc4_general examples && "$venv/bin/python" -m unittest discover -s tests -v)
echo "PUBLIC SOURCE INSTALL PASS (not measured validation)"
