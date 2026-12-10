# Independent single-section processing (RC4 r7.2)

## Scope

After [installation](CLEAN_INSTALL.md) and [calibration](STANDALONE_CALIBRATION.md), run on a new output path. It uses the original metadata and ENVI files, freshly measured calibration, and the committed public Python engine. No earlier RC4 run tree, private manifest, frozen coefficients, historical noise JSON, or old environment is required. The calibration is relative optical response and explicitly approved **for this test only**. Historical paired-window agreement is reported in [release evidence](RELEASE_R72.md). Use top+bottom acquisitions. No automatic metadata correction.

## Example: section 330

From the checkout root, after installing the release dependencies:

```bash
.venv/bin/python -m unittest discover -s tests -p test_raw_section.py -v
export META=/data/icecores/July2026.ods
export RAW=/data/icecores/July2026
export CAL330="$HOME/RC4_r72_cal330_$(date +%Y%m%d_%H%M%S)"
.venv/bin/python tools/calibration_audit.py --metadata "$META" --hsi-root "$RAW" \
  --anchor HSIUM-2195 --scan HSIUM-2186 --output "$CAL330"
```

Inspect `calibration_review.html` and approve both panel registrations before proceeding. The pilot metadata and header digests must match the original files; keep originals read-only. The audit flags must be eligible and both fixed grids must be strictly supported. HSIUM-2010 is not eligible against the nominal anchor; use the reviewed low-illumination batch regime for that case. The nominal across-track pixel pitch must be supplied explicitly; 100 µm is the existing public detector default and must be verified for a different scanner.

```bash
export SEC_OUT="$HOME/RC4_r72_section330_$(date +%Y%m%d_%H%M%S)"
.venv/bin/python tools/run_raw_section.py \
  --metadata "$META" --hsi-root "$RAW" --calibration "$CAL330" \
  --scan HSIUM-2186 --pixel-size-um 100 \
  --noise-policy measured_or_default --approve-calibration-for-test \
  --output "$SEC_OUT"
```

Optional `--plan-only` performs actual metadata/header, gain, strict band-grid, committed-source staging and panel noise checks without a science cube. Use a new output directory for the execution. Do not reuse a failed output directory. The physical endpoint and ROI columns must satisfy the existing planner's strict geometry rules. This command selects the explicit scan (not a full well); use the full-well selection audit before batch execution.

## Noise policy and radiometric support

The published RC4 calibrated detector loads the exact `detector_band_indices` from the strict calibrated-cube contract and estimates residual noise locally using its own robust MAD estimator. It does not use the RC3 reference-only recommended wavelength window to select these bands. The old workflow wrapper nevertheless requires a legacy noise-JSON argument. This runner supplies a deliberately absent legacy file with the existing `--allow-manual-detector-window` switch. This is not a fabricated recommendation; the measured or fallback noise decision is separately recorded in `noise_diagnostics.json`.

The in-image white panel and matching DARKREF columns are measured using the original reference SNR diagnostic (9-pixel median filter, stride 2). The measured signal/noise estimate includes spatial texture, illumination variability and fixed-pattern effects, not purely temporal instrumental noise. Criteria are SNR >=20, relative throughput >=0.15 and white saturation <=0.001 on every fixed detector band. These are diagnostic acceptance criteria, not a new science band selector. The separate WHITEREF is not required for this method. A failed measurement or failed criterion is reported explicitly.

- `measured_or_default` (default): use the existing RC4 fixed grid, even if the diagnostic cannot be measured or fails; label the result `DEFAULT_FIXED_GRID` in that case, otherwise `MEASURED_FIXED_GRID`.
- `require_measured`: if the diagnostic fails or is unavailable, stop with `HOLD_NOISE` in the diagnostic file.
- In either policy the 24 bands distributed across anchor-usable 550–900 nm, and all anchor-usable bands in 600–750 nm for layers, must be strictly calibrated. Missing/invalid gain, invalid transfer, a metadata hold or unsupported required band is a hard stop. No uncalibrated or preview-interpolated science is allowed. Spectral support is sensor/well dependent, not a universal fixed count of layer bands.
- RC4 native threshold MAD 0.70, strict depth mapping, 10 mm physical windows / 5 mm steps, and native optical 5 mm bins are retained. Other detector/shape/profile settings follow the published source defaults. Exact equivalence to the former private configuration is not claimed. The existing gamma/display anchor is retained as a display-only constant, never a gain or detector input.

## Outputs

- `source_provenance.json`: Git commit and original/staged Python SHA-256. Only committed Python is staged; three staged files have narrowly scoped generic core identity and deferred historical saturation-count changes. Original checkout engine untouched.
- `inputs.json`, `native_config.json`, `native_command.json`, `noise_diagnostics.json`, `panel_noise.csv`, `panel_noise.png` (where measured), `native.log`, `status.json`.
- `shared/<DataID>/`: measured calibrated cube, strict band contract, quality masks; potentially several GB; retain in private local storage if needed; do not distribute the cube.
- `<CoreDir>/<DataID>/`: fresh native detection, shape and physics files; exact geometry/shape/hash verification before the spectral stage.
- `scans/<DataID>/`: area-aware bubble density, physical object/window CSVs, optical profiles, compressed native-grid spectral table, HDR and flags, tilted layer candidates and measured linear layer source.
- `measured_section.html`: self-contained measured HDR, native detector overlay, bubble mask, measured physical/spectral curves, noise diagnostic when available, and layer candidate table.

A successful command is `COMPLETE_REVIEW_REQUIRED`, not scientific approval. Inspect measured images, curves, native ROI/depth, counts, and quality before extending to additional acquisitions. If the run fails, retain status and native log; use a fresh output path for rerun. The metadata and header files and calibration CSVs are hashed; native ENVI binary contents are not exhaustively hashed by this runner. Do not change inputs during processing.

## Measured validation and limits

Independent native science, measured visualization and a ten-acquisition control run succeeded on Jetstream. HSIUM-2210 was processed again in the full-well run with byte-identical physical, optical, spectrum, layer and noise products. The historical comparison confirms close numerical agreement on common valid windows. This is provisional scientific processing, not production approval or validation on a different core. See [release evidence](RELEASE_R72.md).
