# RC4 viewer guide — Standard and Scientific viewers

**The Standard viewer is the default.** Run `tools/build_rmca_viewer.py` without a viewer-mode option. It produces `ALHIC-2501_RC4_public.html`, with no CSV download controls, compressed measured HDR/Telea images, all numerical plotting values, and all interactive controls, including the background stretch, gamma and local layer contrast. **Request `--scientific` explicitly** for `RC4_fullwell.html` with higher-resolution images and CSV export controls. Only the requested HTML is retained. Both live modes retain the full aggregate scientific CSV tables and completion checks outside the HTML. The Standard HTML retains embedded numerical plotting values; omitting download controls does not remove those values.

## Default: Standard viewer

From the repository root, with the independent science and RMCA directories already available:

```bash
.venv/bin/python -u tools/build_rmca_viewer.py \
  --root "$WELL_OUT" --rmca-manifest "$RMCA_OUT/acquisition_manifest.csv" \
  --output "$VIEW_OUT" --workers 12
```

Use a new output directory for each build. `viewer_summary.json` records `viewer_mode`, `viewer_file`, `viewer_sha256` and coverage counts. Default mode temporarily builds the scientific HTML and uses the verified Standard viewer converter, removing the temporary source afterwards. Missing images or a Standard HTML >=95 MiB fail the conversion rather than silently publishing an incomplete viewer. No raw-cube processing is repeated.

## Optional: scientific viewer

```bash
.venv/bin/python -u tools/build_rmca_viewer.py \
  --root "$WELL_OUT" --rmca-manifest "$RMCA_OUT/acquisition_manifest.csv" \
  --output "$HOME/RC4_scientific_$(date +%Y%m%d_%H%M%S)" --workers 12 --scientific
```

For an existing scientific viewer, `tools/build_public_rmca_viewer.py` remains a standalone converter. The compact archive diagnostic mode (`--review-input --scientific`) is not a publishable Standard viewer. Open the HTML in a desktop browser; no web server needed.

## Display and scientific interpretation

Use the depth range, track selector, raw/median/MAD modes and layer score filter to explore profiles. Display bins (default 0.30 m; selectable 0.05–5 m) use median and unscaled MAD with at least three finite observations, within each acquisition and contiguous valid run. Missing windows and acquisition gaps are not interpolated. Axial orientation is raw-only. Select a depth to view measured HDR, the bubble-removed background, local profiles, layer traces and section spectra. In a gap the detail panel retains its previous selection and the gap is identified. Quality flags and acquisition inventory distinguish holds from measured zeros.

Background modes:

- **Original Telea:** the embedded bubble-hole-inpainted image, without further enhancement.
- **Contrast stretch (default):** section-wide 2nd and 98th percentiles, clipped normalization followed by x^gamma. Gamma choices 1.0, 0.65 (default), 0.45.
- **Local layer contrast:** nominal 5 mm transverse × 1.5 mm axial box smoothing, subtract a 60 mm axial trend, then scale signed residuals symmetrically using the 97th percentile of their absolute magnitude. Kernel sizes are discretized on the embedded image grid. Gamma is disabled in this mode and Original Telea.

Enhancement operates on the section image before cropping, is cached for the current selection, and affects only the background display. The HDR, depth cursor, layer traces, scientific values and spectra are unchanged. Neither HDR nor enhanced background is calibrated linear radiance or detector evidence.

## Outputs and integrity

Both live builds verify the original RMCA manifest hash, selected completion product hashes, geometry and spectral support. The Standard derivative fits images within 220 × 2,000 px at JPEG quality 78, with no cropping; scientific derivatives fit within 430 × 3,600 px at JPEG quality 85. The Standard viewer converter removes seven CSV controls and their handlers and checks that the entire non-image payload hash is preserved. The original background image SHA records source provenance, not the derivative's digest. Backgrounds are display-only; the live builder verifies their shape and records a build-time SHA, separately from completion-hashed products.

`fullwell_inventory.csv` and `fullwell_{bubble,optical,spectrum,layers,geometry}.csv.gz` are retained for either live mode. The inventory includes original metadata rows and holds. Aggregates include provenance columns and original scientific fields; the original object tables and per-bin spectra remain in the section runs. The compact `--review-input --scientific` diagnostic mode uses measured review thumbnails without live hash verification, bulk scientific aggregates, retained Telea or paired per-bin optical index; it is not a substitute for live generation.

## Historical comparison (brief, read-only)

Compare the old tracked v6.1 HTML with the accepted new Standard HTML, which retains the same numerical payload as the scientific one. The old HTML is a comparison reference only, never a science input. From repository root:

```bash
git show 8cfa30f4093f8ee1af37bf1d738ff412334c7354:viewer/ALHIC-2501_RC4_v6_1.html > "$HOME/historical_v6_1.html"
export BENCH_OUT="$HOME/RC4_historical_$(date +%Y%m%d_%H%M%S)"
.venv/bin/python -u tools/benchmark_rmca_viewers.py \
  --old "$HOME/historical_v6_1.html" \
  --new "$VIEW_OUT/ALHIC-2501_RC4_public.html" \
  --output "$BENCH_OUT"
```

The benchmark reports common and unmatched acquisition counts, per-common-acquisition geometry and layer counts, top/bottom ROI differences, and matched valid physical/optical measurements (full common well and last 20 m). Matching is same DataID, mutually nearest depth samples within 2.5 mm, one-to-one, with no interpolation. Metrics are stratified by new calibration regime; compare medians, bias, MAE, RMSE, median ratio and Pearson correlation where appropriate. Axial angle differences use modulo 180°. Historical provisional BLUE/NIR windows are included as flagged, not ground truth; old status remains in matched values. Layer totals are not layer matches. Counts in overlapping windows are not unique bubbles. No automatic science acceptance threshold or cross-regime radiometric equivalence is assumed.

Review `benchmark_review.html`, `benchmark_summary.json`, `benchmark_metrics.csv`, `section_geometry.csv`, `matched_values.csv.gz` and `last20_comparison.png` when present. The historical reference is retained in the prior Git commit. The actual historical comparison completed on Jetstream; see [release validation](RELEASE_R72.md). The viewer-mode and benchmark mechanics were tested offline; the Standard viewer passed visual acceptance and live default-mode generation. Post-publication independent installation remains a separate gate.
