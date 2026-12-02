# Portability audit: dependency inventory

This checklist separates **source-level readiness** from **measured scientific reproducibility**.

| Component | Frozen requirement | Portable treatment | Verified here? |
|---|---|---|---|
| v13 baseline | `parallel.py`, `engine/`, `context.json`, `chosen.csv`, complete full-well `review/` | External read-only checkout and run paths; strict source/review checksums | Bundled privately; 78 manifest entries verified |
| RC3 native engine | Matching `hsi_bubble_detector_rc3`, shape/physics modules, working `.venv`, `lab_paths.env` | Executable and paths passed explicitly | Jetstream existing venv confirmed; 27 pinned dependencies captured |
| Measured source | HSIUM-2010 ENVI header/binary, DARKREF, exposure and acquisition metadata | `--hsi-root`, exact DataID, path containment check | Jetstream measured replay confirmed |
| Top+bottom calibration | Frozen same-acquisition panel `coefficients.csv`, verified reference controls | Reuses archived measured coefficients; refuses untracked substitution | Executed for section 269 |
| Depth geometry | Corrected Maine ROI and depth registration | Uses archived chosen geometry, checks ROI shape | Executed for section 269 |
| v15 Blue/NIR fallback | Original source zip, fixed routing definitions, review snapshot and pilot gate | Included unchanged; explicit `--code`, `--root`, `--out`, `--workers` wrapper | Jetstream nine-gated pilot PASS (console report) |
| Viewer v5 | Full-well review tables, original HDR PNG files and hashes, Pillow | Original builder and template included; explicit review/output arguments | Jetstream viewer generated; all embedded HDRs decoded; interactive testing pending |
| Archived pilot evidence | Ten scan CSV, nine frozen replay checks, one zero-recovery control, actual measured HTML | Local private evidence with immutable hash | **Yes — internal consistency checked** |

**Boundaries:** The v15 runner currently enforces original v13 review hashes and can reserve a large scratch area for three detector branches; this is intentional, not an optional hint. Passing Python syntax and checksum checks cannot establish any scientific repeatability. The single-acquisition replay adapter passed on Jetstream for the native physics profile after the virtualenv path fix. Fresh dependency installation and the nine-gated portable v15 pilot subsequently passed on Jetstream. Other product regression and relocation of all raw paths remain pending.
