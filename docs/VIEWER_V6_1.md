# RC4 portable viewer v6.1

R7.1 is a viewer-only update to the frozen Phase 1 release. The standard
tools/build_viewer.sh and tools/rc4.py viewer command point to upstream/viewer_v6_1/tools.
The v5 source is preserved under upstream/viewer_v5. No new detector or profile calculations.

## Jetstream / Linux / WSL

Use the same validated replay.env and .venv as r7, keeping any v15 bubble profile option.
Example from the extracted package:

    export RC4_REVIEW="$RC4_V13_RUN/review"
    export RC4_HDR_ROOT="$RC4_V13_RUN"
    export RC4_BACKGROUND_ROOT="$RC4_V13_RUN"
    export RC4_VIEWER_OUT="$HOME/RC4_v6_1_icecore_$(date +%Y%m%d_%H%M%S).html"
    export RC4_WORKERS=12
    bash tools/build_viewer.sh

If using portable_config.json instead, use the existing viewer command, optionally
adding an absolute background_root alongside hdr_root. Repeated --background-root
arguments are supported by the shell wrapper. The frozen archive in context.json is
also searched; no raw input is processed. Existing outputs are not overwritten.
Default mode embeds images; directory mode requires transferring the adjacent asset directory.

## Display

HDR and archived grayscale Telea background share native geometry and a depth cursor.
Original, 2–98% percentile contrast stretch (gamma 0.65 default) and local layer contrast
are offered. Local contrast uses a 60 mm axial baseline and 5 mm transverse × 1.5 mm
axial smoothing, nominal X pitch 100 µm. This is a display aid, not calibrated radiance
or detector evidence; it can exaggerate horizontal patterns/halos and flatten broad layers.
Contrast is computed on the complete thumbnail, not each changing viewport.
Only HDR shows archived layer traces. Depth scope reads “Full icecore”.

Background archive validation checks scan ID, recorded SHA256 and native image dimensions.
Invalid/missing products are explicitly unavailable; no substitute is fabricated.
The public candidate contains no measured images or run data; provide authorized archives separately.

## Validation

    python -m unittest discover -s tests -v
    node upstream/viewer_v6_1/tools/test_enhance.js

Archive verification, JavaScript polarity symmetry, template data preservation and compile
checks are source tests only. User supplied screenshot confirmed v6 background display;
full native v6.1 interactive acceptance remains pending.

112 original files unchanged; original modifications: .github/workflows/source_checks.yml, README.md, docs/PHASE1_RUNBOOK.md, tools/build_viewer.sh, tools/rc4.py.
All archived v13/v15/v5 files byte-identical to corresponding Phase 1 ZIP.
