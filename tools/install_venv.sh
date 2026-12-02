#!/usr/bin/env bash
set -Eeuo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
base="${RC4_BASE_PYTHON:-python3.12}"
venv="${RC4_VENV:-$root/.venv}"
"$base" -c 'import sys; assert sys.version_info[:3] == (3,12,13), "Validated Python version is 3.12.13; set RC4_BASE_PYTHON to that executable"'
[[ ! -e "$venv" ]] || { echo "Choose a new venv path: $venv exists" >&2; exit 2; }
"$base" -m venv "$venv"
"$venv/bin/python" -m pip install -r "$root/requirements-jetstream.txt"
"$venv/bin/python" -m pip check
"$venv/bin/python" -c 'import sys,numpy,pandas,scipy,cv2,skimage,spectral,PIL,matplotlib; assert sys.prefix != sys.base_prefix; print(sys.executable)'
(cd "$root/upstream/v13_fullwell" && sha256sum -c package.sha256)
(cd "$root/upstream/v15_blue_nir" && sha256sum -c package.sha256)
"$venv/bin/python" -m unittest discover -s "$root/tests" -v
echo "Fresh venv ready; set RC4_PYTHON=$venv/bin/python"
