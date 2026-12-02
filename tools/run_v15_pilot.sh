#!/usr/bin/env bash
set -Eeuo pipefail
: "${RC4_PYTHON:?Set RC4_PYTHON}"
: "${RC4_V13_CODE:?Set RC4_V13_CODE}"
: "${RC4_V13_RUN:?Set RC4_V13_RUN}"
: "${RC4_PILOT_OUT:?Set RC4_PILOT_OUT to a new directory}"
root="$(cd "$(dirname "$0")/.." && pwd)"
(cd "$root/upstream/v15_blue_nir" && sha256sum -c package.sha256)
"$RC4_PYTHON" -u "$root/tools/v15_pilot_only.py" --code "$RC4_V13_CODE" --root "$RC4_V13_RUN" --out "$RC4_PILOT_OUT" --workers "${RC4_WORKERS:-10}" "$@"
