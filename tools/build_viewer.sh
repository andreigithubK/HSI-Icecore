#!/usr/bin/env bash
# RC4 v6.1 viewer, requires review tables and archived measured HDR/background files.
set -Eeuo pipefail
: "${RC4_PYTHON:?Set RC4_PYTHON to a Python 3.10+ virtualenv executable}"
: "${RC4_REVIEW:?Set RC4_REVIEW to frozen v13/replay review directory}"
: "${RC4_VIEWER_OUT:?Set RC4_VIEWER_OUT to a fresh HTML output path}"
root="$(cd "$(dirname "$0")/.." && pwd)"
args=(--review-dir "$RC4_REVIEW" --out "$RC4_VIEWER_OUT" --workers "${RC4_WORKERS:-12}")
if [[ -n "${RC4_BUBBLE_PROFILES:-}" ]]; then args+=(--bubble-profiles "$RC4_BUBBLE_PROFILES"); fi
if [[ -n "${RC4_HDR_ROOT:-}" ]]; then args+=(--hdr-root "$RC4_HDR_ROOT"); fi
if [[ -n "${RC4_BACKGROUND_ROOT:-}" ]]; then args+=(--background-root "$RC4_BACKGROUND_ROOT"); fi
"$RC4_PYTHON" "$root/upstream/viewer_v6_1/tools/build_rc4_viewer.py" "${args[@]}" "$@"
