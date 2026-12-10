# HSI-Icecore: Installation and processing workflow

This guide explains how to install HSI-Icecore, review acquisition metadata, calibrate hyperspectral imagery, analyze an ice-core section and generate depth-resolved profiles and interactive visualizations.

The guide is organized in execution order: installation, metadata review, radiometric calibration, single-section analysis, full-core analysis and viewer generation. Sections 1–3 apply to compatible scans from different ice cores. The full-core batch procedure in Section 4 uses the ALHIC-2501 acquisition and calibration configuration.

The examples use ALHIC-2501 sections 331 and 332 for calibration and single-section analysis, followed by batch processing of available acquisitions. The original ENVI files and acquisition spreadsheet are supplied separately. Substitute the data paths on your server. A sample spreadsheet and blank metadata template are included in the repository.

## 1. Install the software

### Requirements

- Linux or Windows Subsystem for Linux (WSL).
- Git and Python 3.12 with virtual-environment support. The supplied installer requires Python 3.12.
- Network access to GitHub and the Python package index for installation.
- A multicore CPU; no GPU is required.

| Recommended resources | Single section | Full core (10 workers) |
| --- | ---: | ---: |
| CPU cores | 4 | 12–16 |
| RAM | 16 GB | 128 GB |
| Free working disk space | 20 GB | 1 TB |

SSD storage is preferable. Disk recommendations exclude the original scans and assume intermediate cubes are removed after processing. Reduce the worker count on smaller systems.

Run these commands in a Bash terminal on the processing server.

```bash
git clone https://github.com/andreigithubK/HSI-Icecore.git
cd HSI-Icecore
git rev-parse HEAD
python3.12 --version
unset RC4_VENV
bash tools/install_venv.sh
```

The installer creates `.venv`, installs the specified Python packages and runs dependency and software tests. Successful installation ends with `PUBLIC SOURCE INSTALL PASS (not measured validation)`. If Python 3.12 is installed under another path, set `RC4_BASE_PYTHON` to that executable before running the installer. The installer does not overwrite an existing `.venv`. The following commands use the Python interpreter inside that environment; no activation is needed.

All applicable software tests should pass before processing imagery.

### Verify the installation

```bash
.venv/bin/python examples/00_metadata_demo.py \
    --output "$(mktemp -d)/demo"
```

The demonstration should report `METADATA_PASS`. It checks the conversion of image coordinates to physical depth without requiring an ice-core scan.

Run the remaining commands from the `HSI-Icecore` repository root. See [installation details](CLEAN_INSTALL.md) for the Python environment.

## 2. Prepare the input data and review metadata

### Required input data

| Input | Content |
| --- | --- |
| Acquisition metadata | ODS, XLSX or CSV; one row per acquisition, with a unique DataID. |
| Hyperspectral scans | Original ENVI headers and corresponding binary image files. |
| Camera dark references | Matching DARKREF headers and binary files for each acquisition. |
| Radiometric reference panels | White (100%), grey (50%) and dark-grey (25%) panels visible in the scan. |
| Physical coordinates | Core depths, image positions of the physical endpoints, region of interest and transverse pixel size. |

The current measurement procedure uses combined top and bottom illumination, 224 wavelength channels and the IceSpec camera’s 12-bit signal range. The anchor and analyzed acquisition must have matching wavelength grids. Other camera configurations require separate validation.

The data directory should have the following structure. `DirName` is the scan directory name recorded in the metadata; use the actual binary file names associated with the ENVI headers.

```text
HSI_ROOT/
  DirName/
    capture/
      DirName.hdr
      DirName.raw
      DARKREF_DirName.hdr
      DARKREF_DirName.raw
```

### Metadata spreadsheets

- [Metadata template (Excel)](../examples/metadata_template.xlsx): enter one row per acquisition. The second worksheet explains the fields and units.
- [Sample metadata (Excel)](../examples/metadata_sample.xlsx): three actual ALHIC-2501 acquisitions (sections 330–332), including the calibration anchor and analysis example below.

Keep the `Metadata` worksheet first and retain the column names. The sample can be used for the single-section example if the matching scans are available. For batch processing, use the spreadsheet covering the acquisitions to be analyzed. See [data formats](DATA_FORMATS.md) and [metadata for another ice core](MULTI_WELL.md) for coordinate conventions.

### Set the input and output paths

The following values reproduce the ALHIC-2501 example. Replace the data paths with the locations on your computer. For another core, also replace the core name, anchor and scan identifiers, their directory names, and transverse pixel size in micrometers. Choose a reference acquisition with clear reference panels and comparable acquisition conditions to the scan being analyzed.

```bash
export META=/data/icecores/July2026.ods
export RAW=/data/icecores/July2026
export CORE=ALHIC-2501
export ANCHOR=HSIUM-2195
export SCAN=HSIUM-2210
export ANCHOR_DIR=ICF_ALHIC2501-331_0002
export SCAN_DIR=ICF_ALHIC2501-332_0002
export PITCH=100
export WORKERS=10

export RUN_ROOT="$(mktemp -d "$HOME/HSI_XXXXXXXX")"
printf 'Results directory: %s\n' "$RUN_ROOT"
```

`ANCHOR` identifies the reference acquisition used for radiometric calibration; `SCAN` identifies the acquisition to be analyzed. They must be different acquisitions from the same ice core. `ANCHOR_DIR` and `SCAN_DIR` are their respective `DirName` values in the spreadsheet. `PITCH` is the transverse pixel size (100 µm for this example). Choose an output location with sufficient free space, outside the data and the software checkout. If your home directory has a small quota, use a writable project or scratch directory instead of `$HOME` in the `mktemp` command.

Check that the files are accessible before beginning:

```bash
ls -l "$META"
for d in "$ANCHOR_DIR" "$SCAN_DIR"; do
    ls -l "$RAW/$d/capture/$d.hdr" \
          "$RAW/$d/capture/DARKREF_$d.hdr"
done
df -h "$RUN_ROOT"
```

The corresponding ENVI binary files must also be readable. Keep the original scans and metadata unchanged. Use the same Bash session for the remaining commands, or restore these variables if starting a new session. Stop at any failed command; unless the guide explicitly describes resumption, choose a fresh output directory before retrying.

### Review acquisition metadata

First check the acquisition inventory, physical coordinates and regions of interest using the metadata alone.

```bash
.venv/bin/python examples/01_new_well.py \
    --well-id "$CORE" \
    --metadata "$META" --hsi-root "$RAW" \
    --pixel-size-um "$PITCH" --roi-mode metadata \
    --output "$RUN_ROOT/metadata_plan"
```

Review `metadata_plan/acquisition_plan.csv` and `metadata_plan/plan_summary.json`. Check acquisition identities, physical depths, the pixel coordinates of the region of interest, and records flagged for review. The metadata-only plan does not read image data. Records representing other illumination conditions or multiple eligible acquisitions of the same section may be excluded or held; this is not an installation failure.

Then check the selected acquisition against the original ENVI image:

```bash
.venv/bin/python examples/01_new_well.py \
    --well-id "$CORE" \
    --metadata "$META" --hsi-root "$RAW" \
    --pixel-size-um "$PITCH" --roi-mode metadata \
    --scan "$SCAN" --measured \
    --output "$RUN_ROOT/measured_plan"
```

Check the result in `measured_plan/plan_summary.json`. The selected HSIUM-2210 record should be `READY`. Open `measured_plan/measured_roi_review.html` and read the coordinates in `measured_plan/acquisition_plan.csv`. For an actual view of the raw image, run:

```bash
.venv/bin/python examples/02_inspect_scan.py \
    --header "$RAW/$SCAN_DIR/capture/$SCAN_DIR.hdr" \
    --output "$RUN_ROOT/raw_preview"
```

Open `raw_preview/raw_review.html`. Compare the image and reference panels with the region of interest recorded in the spreadsheet. The registered ice interval may be shorter than the physical section; the depth calculation accounts for the position of the crop. For HSIUM-2210 the reference interval is 319.659470–320.538997 m. Resolve incorrect or ambiguous coordinates in a reviewed copy of the metadata before proceeding. See the [raw-image examples](../examples/README.md) for manual reference-panel inspection.

## 3. Calibrate and analyze one section

Start with a single acquisition to establish that the geometry, radiometric calibration and image analysis are suitable for the data.

### Radiometric calibration

Measure the three reference panels in the anchor and selected acquisition. The software subtracts the camera dark signal, evaluates the wavelength-dependent response and derives relative calibration coefficients.

```bash
export CAL_OUT="$RUN_ROOT/calibration"

.venv/bin/python tools/calibration_audit.py \
    --metadata "$META" --hsi-root "$RAW" \
    --anchor "$ANCHOR" --scan "$SCAN" \
    --output "$CAL_OUT"
```

Open `calibration/calibration_review.html`. Check the reference-panel outlines, response spectra and agreement between the reference and selected acquisition. In `calibration/calibration_audit.json`, both the anchor and analyzed acquisition must have `status: REVIEW_REQUIRED`, `detector_grid_supported: true` and `layer_grid_supported: true`, without a coefficient error or a large discrepancy between acquisitions with the same settings. This status indicates that the numerical checks passed and the panels still require visual review, not that the calibration is approved automatically. The measured reference for HSIUM-2210 has 209 calibrated bands. If automatic panel identification is incorrect, use reviewed panel coordinates via `--panel-rois` and a new output directory. See the [calibration guide](STANDALONE_CALIBRATION.md) for the coordinate format and quality criteria.

The calibration describes relative optical response. It does not measure absolute transmission through the ice.

### Noise assessment and image analysis

After reviewing the calibration, run the section analysis. The processing evaluates reference noise, selects the spectral channels for detection, identifies bubble-like features, measures their geometry, estimates the surrounding ice response and detects inclined bright and dark layers.

```bash
.venv/bin/python -u tools/run_raw_section.py \
    --metadata "$META" --hsi-root "$RAW" \
    --calibration "$CAL_OUT" --scan "$SCAN" \
    --pixel-size-um "$PITCH" \
    --noise-policy measured_or_default \
    --approve-calibration-for-test \
    --output "$RUN_ROOT/section"
```

Use the approval option only after checking both reference-panel registrations and calibration results. The default noise policy uses the measured noise diagnostic where it passes the quality criteria and otherwise uses the fixed reference grid, marking the result accordingly. To require a successful measured noise diagnostic, choose `--noise-policy require_measured`. Neither policy permits uncalibrated detector or layer wavelengths.

The optional `--plan-only` checks the geometry, calibration and noise before full image processing. Use a separate output directory for this check.

### Inspect the results

Open `section/measured_section.html` in a browser (relative to `RUN_ROOT`). Check the detected features, background measurements, physical profiles, spectra and layer candidates. The scientific tables and images are in `section/scans/HSIUM-2210/` for this example (the subdirectory name is the DataID). The accompanying `status.json` and `noise_diagnostics.json` describe processing and noise assessment. `COMPLETE_REVIEW_REQUIRED` indicates that processing completed and the measured results are ready for scientific review.

Read the measured completion and noise results:

```bash
cat "$RUN_ROOT/section/status.json"
cat "$RUN_ROOT/section/noise_diagnostics.json"
cat "$RUN_ROOT/section/scans/$SCAN/bubble_area_qc.json"
```

For the original HSIUM-2210 scan and reference metadata, the following results were measured on Jetstream:

| Quantity | Reference result |
| --- | ---: |
| Noise diagnostic | `MEASURED_FIXED_GRID`, 24 of 24 detector bands |
| Detected candidate features | 13,590 |
| Physical profile windows | 177 |
| Valid density windows | 164 |
| Median bubble density | 43.687 bubbles/cm² |
| Optical profile bins | 176 |
| Candidate layers | 14 |

These numbers are comparison targets, not acceptance thresholds for other scans. Record and investigate material differences rather than modifying inputs or thresholds to reproduce the reference counts. The [single-section guide](INDEPENDENT_SECTION.md) describes the generated measurements and files in more detail.

## 4. Analyze the ALHIC-2501 ice core

The batch workflow applies the same section-level analysis to selected acquisitions, with calibration groups accounting for differences in illumination, exposure and frame rate. Use the ALHIC-2501 metadata and available scans with the example values of `CORE`, `ANCHOR` and `PITCH` above. Missing ordinary acquisitions are recorded during review and left as gaps. The current batch configuration requires its calibration anchors and all 14 designated reduced-illumination acquisitions to pass the selection checks. If that group is incomplete, process the available sections individually using Section 3. The batch configuration uses ALHIC-2501 calibration groups and a transverse pixel size of 100 µm. For another core, see [adapting to another core](MULTI_WELL.md).

### Review radiometric consistency across acquisitions

```bash
export RMCA_OUT="$RUN_ROOT/rmca"
export WELL_OUT="$RUN_ROOT/science"

.venv/bin/python -u tools/rmca.py \
    --metadata "$META" --hsi-root "$RAW" \
    --well-id "$CORE" --anchor "$ANCHOR" \
    --workers "$WORKERS" --output "$RMCA_OUT"
```

Open `rmca/rmca_review.html` and examine `acquisition_manifest.csv`. Review calibration groups, reference-panel measurements, unusual illumination conditions and acquisitions excluded because of insufficient data quality or ambiguous selection. If several acquisitions represent the same physical section, a reviewed section-to-DataID mapping can be supplied with `--selection`. The [radiometric consistency guide](RMCA.md) describes this audit.

### Prepare the processing plan

```bash
.venv/bin/python -u tools/run_rmca_well.py \
    --rmca "$RMCA_OUT" \
    --metadata "$META" --hsi-root "$RAW" \
    --output "$WELL_OUT" --workers "$WORKERS"
```

Inspect `science/processing_manifest.csv` and the calibration groups under `science/calibration/`, including the anchor-selection results for the reduced-illumination group. This command prepares the plan without running the full batch.

### Run the analysis

After reviewing the plan, run the following command. The Bash `time` command reports the total elapsed time (`real`).

```bash
time .venv/bin/python -u tools/run_rmca_well.py \
    --rmca "$RMCA_OUT" \
    --metadata "$META" --hsi-root "$RAW" \
    --output "$WELL_OUT" --workers "$WORKERS" \
    --run --approve-provisional-test
```

The program first processes one acquisition per calibration group. Groups that pass proceed to the remaining acquisitions in parallel. The example uses 10 workers; adjust `WORKERS` to the available CPU, memory and storage. To run only the first acquisition in each group, add `--smoke-only` to the execution command; remove it and use the same output directory to continue the full batch.

### Processing time

For 253 ALHIC-2501 acquisitions on Jetstream, allow approximately **one hour for image analysis with 10 parallel workers**. The measured 12-worker run took about 47 minutes; scaling that observation to 10 workers gives about 57 minutes. Actual throughput depends on scan dimensions, CPU and disk speed.

| Step | Typical time | Basis |
| --- | ---: | --- |
| Radiometric consistency audit | about 8 min | Estimate for 10 workers from 6 min 33 s with 12 |
| Full-core image analysis | about 55–60 min | Estimate for 10 workers from the measured 12-worker run |
| Viewer generation | measure locally | Depends on image encoding and disk speed |

The following timings show the median processing time **per acquisition**, measured in the ten-section Jetstream pilot using 10 parallel workers. These are not full-core elapsed times.

| Image-analysis stage | Median time per acquisition |
| --- | ---: |
| Bubble detection | 57.3 s |
| Depth registration | 0.35 s |
| Bubble shape measurements | 15.6 s |
| Physical profile calculation | 4.7 s |
| Background and spectral measurements | 4.3 s |
| Layer detection | 7.1 s |
| Total of measured stages (median per acquisition) | 89.2 s |

The stage medians need not sum to the median total. Calibration, input/output and other processing overhead are included in the full-core elapsed time. Prefix the calibration, radiometric audit and viewer commands with `time` to measure those steps on your system. The batch's `run_results.csv` records elapsed time per acquisition.

The results include `science/summary.json`, `science/run_results.csv` and individual acquisition directories under `science/runs/`. Review the completion summary:

```bash
cat "$WELL_OUT/summary.json"
```

Check the number of planned, completed, failed and unprocessed acquisitions. The reference dataset produced 253 completed acquisitions. Exclusions are listed in `processing_manifest.csv`; resumed acquisitions may be reported as `RESUMED_VERIFIED`.

An interrupted run can be resumed with the same command, provided the original inputs and source code remain unchanged. Verified completed acquisitions are reused. Large intermediate calibrated and preview arrays are removed after successful checks to save disk space; specify `--keep-cubes` from the start if those arrays are required. Original data are not modified. See [full-core processing](RMCA_WELL_SCIENCE.md) for details.

## 5. Generate and open the interactive viewer

**The Standard viewer is the default.** It provides interactive full-core and section-level profiles, spectra, HDR and bubble-removed images, background contrast and gamma controls, and layer overlays. It uses compact images and has no CSV download buttons.

```bash
export VIEW_OUT="$RUN_ROOT/view_public"

.venv/bin/python -u tools/build_rmca_viewer.py \
    --root "$WELL_OUT" \
    --rmca-manifest "$RMCA_OUT/acquisition_manifest.csv" \
    --output "$VIEW_OUT" --workers "$WORKERS"
```

Open `view_public/ALHIC-2501_RC4_public.html` in a desktop browser. Copy the HTML to your computer if processing was performed on a remote server. The file is self-contained and can be opened offline.

### Scientific viewer (optional)

Use `--scientific` when higher-resolution imagery and CSV downloads from the viewer are required:

```bash
.venv/bin/python -u tools/build_rmca_viewer.py \
    --root "$WELL_OUT" \
    --rmca-manifest "$RMCA_OUT/acquisition_manifest.csv" \
    --output "$RUN_ROOT/view_scientific" --workers "$WORKERS" \
    --scientific
```

This produces `view_scientific/RC4_fullwell.html`. Both modes use the same numerical measurements and write the scientific aggregate tables alongside the HTML. Neither repeats hyperspectral image processing. The Standard viewer converter rejects HTML files of 95 MiB or more. If the Standard viewer exceeds that limit, use `--scientific` with a new output directory rather than removing scientific measurements.

### Verify the completed viewer

```bash
cat "$VIEW_OUT/viewer_summary.json"
ls -lh "$VIEW_OUT"
```

The Standard viewer build should report `viewer_mode: public` and create `ALHIC-2501_RC4_public.html`, but not `RC4_fullwell.html`. Open it locally in a desktop browser. Select an acquisition, inspect its HDR and background images, change the background contrast and gamma, and adjust the layer score filter. The Standard viewer has no CSV download controls. If you also build the scientific viewer, check that the CSV download controls are available there.

The reference ALHIC-2501 viewer contains the following measured results:

| Quantity | Reference result |
| --- | ---: |
| Acquisitions | 253 |
| Analyzed ice length | 229.639 m |
| Physical profile windows | 46,316 |
| Valid physical windows | 34,408 |
| Layer candidates | 2,669 |
| Background images | 253 |
| Standard HTML size | approximately 72 MiB |

See the [interactive viewer guide](RMCA_VIEWER_GUIDE.md) for display controls and exports.

## 6. Locate the results

All paths below are relative to `RUN_ROOT`.

| Output | Purpose |
| --- | --- |
| `metadata_plan/acquisition_plan.csv` | Acquisition inventory and depth registration review. |
| `measured_plan/measured_roi_review.html` | Selected acquisition geometry review. |
| `raw_preview/raw_review.html` | Original scan preview. |
| `calibration/calibration_review.html` | Reference-panel and radiometric calibration review. |
| `section/measured_section.html` | Measured single-section images and scientific profiles. |
| `rmca/rmca_review.html` | Full-core radiometric consistency review. |
| `science/processing_manifest.csv` | Selected acquisitions and calibration groups. |
| `science/summary.json` | Batch processing completion and exclusions. |
| `science/runs/` | Per-acquisition measurements, images and quality information. |
| `view_public/ALHIC-2501_RC4_public.html` | Default interactive viewer. |
| `view_scientific/RC4_fullwell.html` | Optional scientific viewer with downloads. |
| `view_public/viewer_summary.json` | Viewer coverage, counts and output checksum. |
| `view_public/fullwell_*.csv.gz` | Aggregated bubble, optical, spectral, layer and geometry measurements. |
| `view_public/fullwell_inventory.csv` | Acquisition inventory and processing status. |

The [data-format guide](DATA_FORMATS.md) defines the output tables, quantities and units. See [scientific methods](SCIENTIFIC_METHODS.md) for measurement definitions and [release validation](RELEASE_R72.md) for the quantitative ALHIC-2501 evaluation.
