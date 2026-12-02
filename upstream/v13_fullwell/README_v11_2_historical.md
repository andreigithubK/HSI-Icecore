# RC4 v11.2 — native linear, multi-cue layer detector

Incremental release from v11.1. No change to the radiometric panel calibration, bubble detector, physics, spectral extraction or primary gamma 2.1 saturation-on rendering. The only scientific algorithm change is the layer search; the executor remains full segment-level parallel.

## Recommended run: layer-only replay, without recomputation

Transfer the ZIP to Jetstream, extract in `$HOME`:

```bash
cd "$HOME"
unzip -q RC4_v11_2_parallel.zip
RC4_WORKERS=4 bash RC4_v11_2_parallel/run_layers_only.sh
```

Default input: `${OUTPUT_ROOT}/_rc4_runs/ALHIC2501_v11_parallel_last20` from existing `lab_paths.env`. Override input with `RC4_V11_ROOT=/absolute/path/to/completed/v11/root`. Optionally select `--sections 321 322 323 340`. Each source array, depth map, and flag image is checked against its completion record before reading. Output goes to a timestamped `~/RC4_multicue_layers_v11_2_*.tar.gz`. A HOLD will not modify the source run; upload the result archive for review. The replay is the preferred route; do not repeat all bubble/spectral analysis for a layer-only revision.

A new full isolated run, if explicitly needed: `RC4_WORKERS=4 bash RC4_v11_2_parallel/run_jetstream.sh` uses `ALHIC2501_v11_2_parallel_last20`. Prior results remain separate. Full run requires existing RC3 environment and native cubes. Native full integrated run has not been repeated locally.

## Detector

- Original strong linear coherent-band search: score >=3.5, six of eight spatial blocks. Both polarities retained.
- Additional dark-band route: linear score >=2.0, log intensity score >=2.4, local log-intensity variance score >=2.4. All must display a dark-band contrast, six of eight blocks per cue, both flanks, and maximum pairwise endpoint discrepancy <=12 native rows. Local variance uses a 9x9 neighborhood and at least 95% valid samples; no saturated pixels are inserted into statistics. These thresholds are development settings, not calibrated significance or independent tests. The log median is a conditioning constant only; no image normalization applied to calibrated spectra or rendered output.
- Same angle grid, spatial multiscale band search, edge guards and duplicate suppression as v11.1. No annotation or DataID in blind candidate selection. The marked feature is compared to the resulting traces afterwards. Output retains actual linear response units and distinct log/texture scores.
- The strong bright seam route remains unchanged. Strong and weak routes are explicit in CSV. Opposite-contrast side lobes and narrow traces are flagged, not silently accepted as geological layers.

## Actual measured verification

Four supplied native optical arrays and exact depth maps; all 16 checked input file hashes matched original manifests. All 39 strong v11.1 detections matched to numerical precision. v11.2 produced 56 candidates (11,9,15,21 in sections 321,322,323,340). One annotation match, blind at inference, in section 322, 310.408203 m and 71.902743 degrees; endpoint errors 5.47 and 5.16 mm. Bright seam in section 340 detected at 326.351943 m. Other features unlabelled; 13 additional candidates in section 340 need visual inspection. Synthetic constant and dark band tests, mask-aware texture, integrated layer function and checksum-guarded read-only replay passed. See validation_v11_2.log and validation_integration_v11_2.log. Test thresholds were selected using the marked development band, so its recovery does not establish independent sensitivity or false alarm rate. Full 22-section run not tested yet.
