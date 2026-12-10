# Onboarding a different ice core

The metadata planner, raw inspection, calibration audit and independent single-section runner accept user-provided inputs. They were exercised on ALHIC-2501; scientific transfer to other cores and scanner geometries requires independent validation. The full-well science adapter has ALHIC-2501-specific regime definitions and 100 µm transverse pitch and is not a generic new-core batch runner.

## Metadata schema

Use CSV, XLSX or ODS. Preserve the original spreadsheet. One row per acquisition; `DataID` must be unique. Define the well using `CoreID`. `CoreDir` is optional (defaults to CoreID). Required acquisition identity and settings: `Tube_Section`, `DirName`, `TopLight`, `BottomLight`, `Exposure`, `FrameRate`. Required physical registration: `TopDepth`, `BottomDepth` (meters), `PxDimensions` (row0,row1,col0,col1, zero-based half-open), and `RC4_physical_y0/1` or `Ytop_X`/`Ybottom_X` (explicit Y,X pairs). The physical-marker rows need not coincide with crop bounds.

The original spreadsheet may use `Ytop_ X` and `Ybottom_ X`. The reader recognizes precisely these aliases, preserves the original fields in derived records and rejects conflicts with canonical values. It does not edit the source spreadsheet. The measured section-330 registration confirmed the compatibility correction.

The native layout is `HSI_ROOT/DirName/capture/DirName.hdr` and the corresponding `DARKREF_DirName.hdr`, with matching binary files. See [data contract](DATA_FORMATS.md).

## Plan and inspect

From a clean installed checkout, substitute your actual core, paths, scan identity and independently verified transverse pitch (µm):

```bash
export META=/path/to/metadata.ods
export RAW=/path/to/hsi
export CORE=YOUR_CORE
export SCAN=YOUR_DATAID
export PITCH=100   # replace with verified pitch for your scanner
export RUN_ROOT="$HOME/RC4_newcore_$(date +%Y%m%d_%H%M%S)"
mkdir "$RUN_ROOT"
.venv/bin/python examples/01_new_well.py --well-id "$CORE" \
  --metadata "$META" --hsi-root "$RAW" --pixel-size-um "$PITCH" \
  --output "$RUN_ROOT/plan"
.venv/bin/python examples/01_new_well.py --well-id "$CORE" \
  --metadata "$META" --hsi-root "$RAW" --pixel-size-um "$PITCH" \
  --scan "$SCAN" --measured --output "$RUN_ROOT/measured_plan"
```

Read `acquisition_plan.csv`, `plan_summary.json` and measured ROI review when available. ROI modes: `metadata` requires manual coordinates; `auto` proposes a measured crop using the original RC3 automatic AOI detector; `auto_fallback` (default) uses it only if manual coordinates are absent. Invalid manual coordinates HOLD. No full-frame fallback, no inference of physical endpoints from automatic crop endpoints. An auto crop requires review; a metadata-only run cannot validate it. The measured HSIUM-2010 trial covered 99.65% of the manual crop but only 50.37% of its own automatic area fell inside the manual crop; automatic scientific acceptance is not established.

Approve a measured crop in a new metadata copy as `PxDimensions`, retaining original annotation and review provenance. Use explicit physical markers and check the axial scale. Duplicate eligible acquisitions for a section require explicit disambiguation; the RMCA `--selection` mapping is described in [RMCA](RMCA.md).

## Calibrate and process one section

Choose a reviewed same-core top+bottom anchor with suitable in-image white, grey50 and dark-grey panels. Run [standalone calibration](STANDALONE_CALIBRATION.md) from raw main/DARKREF inputs, inspect panel overlays and transfer spectra, and use the freshly derived gain and coefficient files with [the single-section runner](INDEPENDENT_SECTION.md). See [complete commands](QUICKSTART_R72.md), sections 2–3, with your own paths, DataIDs and pitch. Check wavelength coverage, detector support, physical dimensions and quality before interpreting results. An explicit test approval is not production calibration.

For a whole new core, the RMCA audit can inventory geometry and panel consistency, but the r7.2 full-well science adapter must not be reused by substituting only the well name. A separately reviewed batch policy and validation are required. Do not use ALHIC-2501 coefficients, fixed low-illumination membership or historical science outputs as inputs for another core.
