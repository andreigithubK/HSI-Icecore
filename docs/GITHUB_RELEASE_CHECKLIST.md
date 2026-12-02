# RC4 r7.1 source publication and validation checklist

This checklist records the original preparation gates and remaining scientific validation. The source release and approved README illustrations are authorized; the measured inputs and private archive remain excluded.

- [x] Copy available upstream v15 Blue/NIR modules without altering their checksum-verified bytes.
- [x] Copy available v5 viewer builder and template without altering their bytes.
- [x] Add independent clean-host wrappers, explicit path contract and strict comparison report.
- [x] Add source-only CI that does not pretend to reproduce scientific measurements.
- [x] Exclude HSI binaries, calibration targets, proprietary metadata, and archived measured preview from Git tracking.
- [x] Restore original v13 archive in private staging, verify all 78 manifest hashes.
- [ ] Separate licensable v13 code from restricted calibration/metadata before public staging.
- [x] Restore measured **HSIUM-2010** ENVI data, DARKREF, corrected metadata, frozen calibration coefficients and archived v13 output.
- [x] Complete one fresh **HSIUM-2010** native replay on Jetstream using existing RC3 venv.
- [x] Test independent clean-environment installation and relocated v13 source (Jetstream console PASS).
- [ ] Archive raw clean-install validation evidence.
- [x] Run new portable v15 adapter with fresh venv and relocated source (r6 console PASS).
- [ ] Verify fully relocated data paths.
- [x] Confirm `native_regression.json` PASS for native physics profiles.
- [ ] Inspect actual image, density, support, shape and depth as independent evidence.
- [x] Confirm v15 nine-acquisition pilot gate from Jetstream console report.
- [ ] Retain raw pilot evidence archive and compare decompressed object tables.
- [x] Inspect v5 HTML payload and decode 296 registered HDRs.
- [ ] Verify viewer interaction and missing-data behavior; independent optical/layer regression.
- [x] Confirm redistribution approval for staged source and README figures; retain repository GPL-3.0 license.
- [ ] Inspect public source for secrets, usernames, directories and restricted research data.
- Source publication is authorized; full-icecore fresh measured replay and other scientific gates remain pending.

## General-well gate
- [x] Well ID and metadata-driven geometry planner; compare archived ROI endpoints.
- [x] Original RC3 automatic ROI adapter and explicit review gate.
- [ ] Measured automatic ROI benchmark, including image QA and missing depth markers.
- [ ] General-well calibration, detector/physics, recovery and viewer end-to-end validation on a second well.

- [x] Document demonstrated broad dark and bright layer misses; r8 scientific development separate.
- [x] Prepare read-only decompressed pilot object table comparison; measured execution pending.
