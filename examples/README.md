# Independent raw-data tutorial (RC4 r7.2)

All executable code must come from the checkout. Do not provide previous RC4 run outputs or inherited calibration coefficients. These examples cover stages 0–3 (raw panel evidence). The subsequent independent measured workflow and completed ALHIC-2501 comparison are described in the [r7.2 user guide](../docs/QUICKSTART_R72.md). **The public viewer is the default; `--scientific` is opt-in.**

## 0. Install and test

Follow [clean installation](../docs/CLEAN_INSTALL.md). Run `.venv/bin/python examples/00_metadata_demo.py --output "$(mktemp -d)/demo"`. Expected: METADATA_PASS, registered interval 10.2–10.8 m. This is a synthetic geometry example, not measured data.

## 1. Supply a new core

Use original CSV/XLSX/ODS metadata, a raw HSI directory, and a well ID. See [metadata schema](../docs/MULTI_WELL.md). The native directory layout is HSI_ROOT/DirName/capture/DirName.hdr and matching DARKREF_DirName.hdr plus binaries.

```bash
.venv/bin/python examples/01_new_well.py --well-id YOUR_CORE \
  --metadata /data/newcore/metadata.ods --hsi-root /data/newcore/hsi \
  --pixel-size-um 100 --output "$HOME/newcore_plan"
```

Replace 100 with the independently verified transverse pitch for your scanner. Read acquisition_plan.csv and plan_summary.json. Repeat with a fresh output, `--scan YOUR_DATAID --measured` for header/ROI review. Automatic ROI requires visual review. The metadata planner does not infer missing physical endpoints. Metadata-only planning is not scientific acceptance.

## 2. Inspect raw measured acquisition

```bash
.venv/bin/python examples/02_inspect_scan.py --header /data/newcore/hsi/SCAN/capture/SCAN.hdr \
  --output "$HOME/raw_scan_inspection"
```

Open raw_review.html (self-contained measured raw image); examine wavelengths.csv, inventory.json and capture_headers.json. The raw image is independently stretched by channel and is not a calibrated HDR. The preview strides are documented; coordinates for calibration ROIs must be original native pixels, not thumbnail coordinates.

## 3. Measure calibration panels from raw scans

After visually identifying panel interiors in native coordinates, create a JSON mapping `white`, `grey50`, `dark_grey` to four integers in zero-based half-open order `[row0,row1,col0,col1]`. Do not use invented coordinates. Supply actual exposure from metadata.

```bash
.venv/bin/python examples/03_reference_panels.py --header /data/newcore/hsi/SCAN/capture/SCAN.hdr \
  --dataid YOUR_DATAID --exposure ACTUAL_EXPOSURE \
  --panels /path/to/reviewed_panel_rois.json --output "$HOME/panel_measurements"
```

This calls the published RC4 panel measurement function using raw DN and matching DARKREF. Open panel_review.html; inspect panel_spectra_raw.csv. This is measured evidence for calibration development, not an independently accepted gain solution. Continue with the [standalone calibration audit](../docs/STANDALONE_CALIBRATION.md) to generate the provisional common gain and measured transfer.

## Continue from measured evidence

Follow [the r7.2 user guide](../docs/QUICKSTART_R72.md) for calibration, independent single-section science, the ALHIC-2501-specific batch adapter and viewer generation. The historical benchmark is a separate, read-only comparison. Do not reuse historical science outputs as processing inputs. Other cores/scanners require scientific validation.
