# RC4 portable r7 — private reproducibility freeze, 2026-11-30

The r6 Jetstream run with the clean r4 environment, bundled v13 source and
portable v15 runtime adapter passed all nine frozen pilot gates. The logging
patch passed its two Jetstream unit tests; the measured pilot completed
after the 368-second heartbeat. 955 windows recovered, 126 remain, and
3678 seam duplicates removed. All 36 non-gzip reported product hashes
match the earlier reported run. The nine gzip byte hashes differ;
decompressed CSV comparison remains pending, not an established match.
Source scripts in original upstream archives remain unchanged.

Native HSIUM-2010: 200 rows, 185 columns, 21720 numeric and 14001 text
comparisons, zero discrepancies at rtol=atol=1e-10, including the generalized
calibrated section path. Viewer v5 static generation and measured embedded
image inspection passed on existing full-well data; no fresh full-well
recovery or browser interaction test claimed.

Use docs/CLEAN_INSTALL.md, docs/JETSTREAM_R6.md, docs/PORTABLE_CLI.md and
docs/MULTI_WELL.md. Keep archives read-only; use unique output directories.
Automatic ROI width adjustment remains deferred; strict physical geometry
and manual review gates remain enforced. New-well calibration/recovery,
full data-path relocation, and redistribution clearance remain open.

The separate source review candidate is not a standalone reproducibility
bundle. No publication, remote or release license is authorized.
