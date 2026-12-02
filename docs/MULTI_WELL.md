# Multi-well onboarding and automatic ROI review

The frozen ALHIC-2501 benchmark is separate from the new general-well metadata planner. This revision implements well selection, CSV/XLSX/ODS ingestion, strict geometry, explicit acquisition disambiguation, and the original RC3 automatic AOI detector. It does not yet execute a new-well science pipeline end-to-end: well-specific calibration, recovery routing and general viewer aggregation need measured validation.

Copy configs/well.example.json to a private well.json, set well_id, metadata, hsi_root and a fresh output_root. The scanner directory layout is hsi_root/DirName/capture/DirName.hdr and matching DARKREF_DirName.hdr, with their ENVI binaries. Metadata columns: CoreID, CoreDir (optional; defaults to CoreID), DataID, Tube_Section, DirName, TopLight, BottomLight, Exposure, FrameRate, TopDepth, BottomDepth, PxDimensions (row0,row1,col0,col1), RC4_physical_y0/1 or Ytop_X/Ybottom_X (explicit Y,X pair). Depth in meters. Only top+bottom science scans are selected; duplicate eligible sections HOLD absent an explicit selection mapping. Malformed manual ROIs HOLD rather than silently switch algorithms.

ROI modes:
- metadata: require manual coordinates
- auto: detect on measured full-frame broadband source from original RC3 selected spectral bands
- auto_fallback (default): automatic only when PxDimensions is absent

The original RC3 detector is reused, not a replacement algorithm. The automatically detected crop is proposed, not silently accepted. A successful geometry audit yields AUTO_ROI_REVIEW until the measured QA is reviewed; missing physical markers or incompatible ROI yields HOLD. No full-frame fallback and no automatic assumption that detected crop endpoints are physical depth markers. A metadata-only run never reads imagery, never claims auto ROI success, and emits AUTO_ROI_REQUIRED if applicable.

```bash
.venv/bin/python tools/plan_well.py --config well.json --metadata-only
.venv/bin/python tools/plan_well.py --config well.json --scan HSIUM-2010
```

Use a new output_root each time. Outputs: acquisition_plan.csv, plan_summary.json, measured_roi_review.html when real images exist, per-scan ROI QA PNG and algorithm JSON. No synthetic preview is generated. For benchmark testing, set roi_mode=auto, use the archived plan CSV and measured HSI mount; compare proposed crop against manual ROI coordinates. The 309 archived geometry endpoints already agree with the new planner at 1e-8 m (unit test). Measured HSIUM-2010 auto ROI was benchmarked and requires review; full automatic scientific acceptance is not established.

After review, the approved crop can be written into a new metadata copy as PxDimensions; keep original annotation and detection provenance separately. Use strict depth markers. New-well scientific processing remains a separate acceptance gate.

## Revision 6 calibrated section execution

A new well section can now be processed with reviewed, explicitly supplied 224-band common-gain standards and per-acquisition coefficient files (coefficients_dir/DataID/coefficients.csv; DataID must match), reference-only noise parameters, and a validated native detector/shape/profile JSON template. The runner only accepts approved metadata ROI coordinates, even when they originated from automatic detection. It will not use the frozen ALHIC calibration implicitly. Produces native and area-aware bubble profiles, optical spectral statistics, measured HDR, tilted-layer candidates and self-contained measured section HTML. Original source hashes are verified, and only generic core-directory substitutions are applied in a temporary runtime copy.

```bash
.venv/bin/python tools/run_well_section.py --config well.json --scan YOUR_DATAID --out /new/section
.venv/bin/python tools/run_well_section.py --config well.json --scan YOUR_DATAID --out /new/section --execute
```

The generalized calibrated section runner passed the HSIUM-2010 Jetstream native profile regression; validation on a different well remains open. Automated generation of well-specific calibration, generalized full-well aggregation and v15 routing for arbitrary wells remain separate engineering gates.

ROI policy: retain detected transverse width unchanged. Intersect longitudinal automatic bounds with independently measured physical endpoints (ceil top, floor bottom); retain original candidate coordinates. Missing physical markers => HOLD for strict science, provisional depth registration only. Manual invalid coordinates are never silently fixed. The HSIUM-2010 measured trial returned 1155:7725,288:863 versus manual 1253:7748,447:741: 99.65% manual coverage, 50.37% automatic area inside manual, raw geometry HOLD; no width refinement is introduced.
