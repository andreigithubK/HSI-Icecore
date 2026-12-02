# ALHIC-2501 RC4 v13 — full-well extension

**Run `bash RC4_fullwell_v13/run_fullwell.sh` on Jetstream.** Default: 12 independent segment workers; numerical library threads limited to one per worker. Existing RC4 v12/v12.1 products remain read-only. This is a scientific extension, not a change to the accepted detection algorithms.

## Scope and gates

- Frozen prior selection: 319 selected top+bottom acquisitions, 309 Maine geometry-passing; 10 geometry-blocked and five additional unresolved selections. The plan is verified against the runtime operational metadata and the corrected Maine audit.
- 22 already accepted v12.1 segments are referenced in place, not recomputed or copied. Every frozen per-segment checkpoint and audited ROI/depth map is verified. The whole acquired ROI is included, including the section 318 part above 306.8 m.
- 287 new acquisitions are scheduled (246 at 50/100, 41 at 100/100). Each has a real ENVI header, wavelength, ROI bounds and corner-pixel preflight; a failure is reported as HOLD and cannot corrupt the other scans. HSIUM-1031 and HSIUM-1828 have suspicious audited horizontal bounds (1382 and 7625 pixels respectively), not corrected by guesswork. No cropping or clipping of bad geometry.
- Both illumination groups have separate measured automatic/manual panel control gates (11 and 4 controls). The 100/100 response remains explicitly provisional: transfer measured on reflective targets does not establish equivalence of optical scattering/transmission across lighting modes. A failed gate holds that group, without stopping the other. All strict science-band checks remain enabled, and a failed scan is held rather than substituting estimated coefficients.
- Source algorithms identical to the accepted v12 source, with the v12.1 `no_core_mask_auto=True` setting, checked against the frozen workflow configuration. Gamma 2.1, saturation on, area-normalized density, 25 mm edges, unchanged adaptive margins, v11.2 layer candidate scores, fixed calibrated detector bands, fixed 56-band relative optical index grid (90% positive paired support). No arbitrary angle cutoff or threshold changes; customer layer filtering is a display choice.

## Run / resume

```bash
cd "$HOME"
unzip -q RC4_fullwell_v13.zip
RC4_WORKERS=12 bash RC4_fullwell_v13/run_fullwell.sh
```

Requires original RC3 environment `HSI-icecores_rc3_lab_20260726_r10_workflow_uv`, `lab_paths.env`, installed dependencies, original workflow config and operational metadata, original native ENVI inputs, and accepted `ALHIC2501_v12_1_bubble_parallel_last20` directory. The output root is fixed separately to `$OUTPUT_ROOT/_rc4_runs/ALHIC2501_RC4_v13_fullwell`. Exact source hashes are checked before execution. The plan is frozen: a changed source, geometry, or scan path is not silently accepted. If metadata has changed, a new release/plan is required.

`--plan-only` verifies metadata, configuration and frozen checkpoints without new native processing. A normal run checks actual headers before allocating scratch. Scratch estimates use the largest 12 preflight-passing ROIs plus a 50% margin and a 35 GiB persistent-output allowance; actual RAM/storage peaks may vary. If the reserve check fails, free disk or use fewer workers. Progress and ETA during native preflight and independent segment processing; per-section logs and completion hashes.

Repeat the same command to process remaining unstarted sections. Verified complete checkpoints are never recomputed. `--retry-holds` retries incomplete science workers (preflight/gates still apply); if group gates fail, review the calibration control evidence before extending/revising the plan. `--report-only` rebuilds the QC tables and HTML with no native science reprocessing. Never modify the original accepted directories.

## Outputs

- `native_preflight.csv`, `geometry_blocked.csv`, `selection_unresolved.csv`, `fullwell_calibration_gate.json`, `batch.log`, `logs/`, `chosen.csv`.
- Full native per-segment bubble objects, masks, spectral tables, HDR and coherent-layer candidates under `scans/` and `ALHIC-2501/`. Original v12.1 products are referenced in place. Intermediate linear cubes are removed after successful checkpoint creation, following the accepted pipeline.
- `review/fullwell_status.csv`: pass/hold provenance and median metrics, including illumination configuration. `review/partition_manifest.csv`: exact paths and SHA-256 for all large per-scan scientific products. Full hyperspectral and object files remain partitioned by section to avoid multi-gigabyte duplication. Combined profiles and section spectra in `review/` include illumination group and transfer-scope fields. Per-section 5 mm optical index uses all 224-record bins with fixed 56-band denominator, no interpolation. Section 318 is included in full.
- `review/fullwell_measured_QC.html`: self-contained measured QC report with sampled actual HDR and reference-panel registration images, depth profiles and complete section-status table. It is a QC report, not the final full-well synchronized customer viewer; the accepted last-20-m v5 viewer remains untouched.
- `$HOME/RC4_fullwell_QC_*.tar.gz`: compact upload package (primary bubble and optical profiles, layers, section spectra, QC, partition manifest, measured overview). Large individual-object/spectral/native-image partitions stay on Jetstream. No automatic multi-GB delivery archive is created.

## Validation

`validation_fullwell.log` documents four new local regression tests: actual archived full-well selection and deterministic native metadata preparation with detector/shape/profile settings exactly equal to v12.1, measured manual coefficient coverage and simulated group-gate isolation, simulated native header bounds rejection, and numerical reproduction of the optical index across all 3,756 measured accepted bins (841,344 records). `validation_inherited_regression.log` includes four rerun detector/area/registration tests plus the pinned detector-to-physics-to-spectral subprocess integration on synthetic input. These are not new native full-well results; actual earlier-section automatic calibration and native execution on Jetstream remain pending. Cross-illumination optical equivalence and geological layer specificity are not certified.
