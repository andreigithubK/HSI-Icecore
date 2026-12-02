#!/usr/bin/env bash
set -Eeuo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
for var in RC4_V13_CODE RC4_V13_RUN RC3_CODE_ROOT HSI_ROOT RC4_METADATA RC4_ONE_OUT RC4_PYTHON;do
  if [[ -z "${!var:-}" ]];then echo "Set $var to an explicit absolute path" >&2;exit 2;fi
done
args=(--v13-code "$RC4_V13_CODE" --v13-run "$RC4_V13_RUN" --rc3-code "$RC3_CODE_ROOT"
      --hsi-root "$HSI_ROOT" --metadata "$RC4_METADATA" --output "$RC4_ONE_OUT"
      --scan HSIUM-2010 --section 269 --python "$RC4_PYTHON")
"$RC4_PYTHON" "$root/tools/replay_v13_one.py" "${args[@]}" "$@"
