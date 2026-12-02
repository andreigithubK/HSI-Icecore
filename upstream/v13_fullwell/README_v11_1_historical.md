# RC4 v11.1 — coherent tilted-band detector trial (2026-11-19)

## Recommended: replay only the layer stage of completed v11 segments

```
cd "$HOME"
unzip -q RC4_v11_1_parallel.zip
RC4_WORKERS=4 bash RC4_v11_1_parallel/run_layers_only.sh --sections 322
```

The first mandatory benchmark is HSIUM-2162 / ALHIC2501-322. The replay requires a completed v11 scan and its original `scans/HSIUM-2162/layer_linear_source.npz`, `strict_depth_map_rc3.csv`, `HDR_flags.png`, `native_flags.png` and completion manifest. It verifies SHA-256 for those files. Source data and results are read-only. It uses the saved strict linear 600–750 nm signal and exact saturation exclusion, not the HDR image or old candidates. The default input root is the original v11 root; override with `RC4_V11_ROOT=/absolute/path` if needed. Each replay creates a separate timestamped directory and a self-contained measured HTML plus CSVs in an uploadable tar.gz archive. No bubble, panel or spectral recomputation. A HOLD exits nonzero but makes the partial report archive. Once section 322 is reviewed, remove `--sections 322` to replay all 22 deepest-core sections with parallel workers.

## Full integrated v11.1 (alternative, if v11 has not been run)

```
RC4_WORKERS=4 bash RC4_v11_1_parallel/run_jetstream.sh
```

New isolated root `$OUTPUT_ROOT/_rc4_runs/ALHIC2501_v11_1_parallel_last20`; specified by RC4_V11_1_ROOT if needed. The engine, bubble settings, panel calibration, spectral extraction, fixed gamma 2.1 and default red overlay are unchanged from v11. Each independent segment worker uses the new layer search on the strict linear calibrated data. The main layer CSV now contains only blind threshold-qualified candidates. `layer_guided_benchmark.csv` and `layer_benchmark.json` are separate. The original v11 still serves as baseline; this release retains its historical documentation and old layer source file but does not call the old search in the worker. Full integration has only had its layer function tested locally; the spectral package needed for the complete v11 regression was unavailable here. Native Jetstream execution is pending.

## Algorithm

Area-average valid native input in 4-row × 2-column blocks. Scan slopes up to ±75 degrees in native image coordinates, shearing the image to align candidate traces. Aggregate eight spatial blocks across 7–93% of the ROI width. Search Gaussian row scales 8, 16, 32, 64, 96 and 128 native pixels; compare the center with two flanks at 3 sigma. Require both flanks to give the same sign in at least 6 of 8 blocks and enough valid support. Normalize aggregate contrast by local winsorized RMS with a robust per-slope scale floor. Score >=3.5 is exploratory, NOT a calibrated multiple-testing p-value. Reject traces/flanks that touch the first or last 25 mm plus filter support. Suppress near duplicates by both endpoint distances; flag possible opposite-sign sidelobes and narrow traces (<140 px) for separate review. Zero candidates is legitimate. No forced per-section quota. Angles remain native image angles, not physical inclinations. Optical features are not geological confirmations. A narrow ROI with too little context can still cause false detections.

## Actual measured-preview test

22 embedded measured JPEG previews from RC4 v10.1 depth-synchronized viewer: 150 blind candidates versus 3,191 original detector candidates (different detector/source preprocessing; not a precision estimate). Of these 150, 13 possible side lobes, 9 additional narrow-trace flags, 128 other unvalidated candidates. Saturation mask for this LOCAL proxy test is approximated from JPEG red flags. Native replay uses the exact stored validity and saturation masks. No spatially resampled screenshot is used as input.

Positive control: user-marked dark band in HSIUM-2162, approximate full-width endpoints 310.3476 to 310.4685 m. Native angle ~73.4 degrees. At the blind score threshold 3.5, the preview test DID NOT recover this feature. The location-constrained diagnostic with endpoint tolerance 10 mm and score threshold 2.0 recovered a dark trace at center 310.408203 m; full-width endpoints 310.353069 and 310.463336 m; angle 71.90274 degrees; score 2.418819; 6/8 blocks positive on both flanks. This is a guided match, NOT a successful automatic detection. This benchmark was used during development and is not independent validation. The native linear run must determine if automatic recovery passes. Even a pass on this known example needs additional annotated positives and negatives before scientific acceptance.

## Tests

`python test_coherent.py` ran locally: synthetic weak dark-line recovery, constant-image zero candidates, edge exclusion, actual integrated layers function using isolated synthetic calibrated arrays, verified read-only replay, HTML and rejection of an altered input hash. `eval_measured_preview.py` ran against all 22 archived measured images. See `new_validation.log`. Older `validation.log` was renamed `validation_v11_historical.log`; it belongs to v11 only. No native ENVI science data were processed locally.
