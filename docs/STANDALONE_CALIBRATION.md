# Standalone calibration audit (RC4 r7.2)

This command starts with the original metadata (CSV, XLSX or ODS) and ENVI main and DARKREF files. It uses the published register, measure_scan and coefficients functions in the local checkout. No prior results, private code, frozen standards or external environment are read. Both acquisitions must belong to the same core and have positive top and bottom illumination. It requires a metadata ROI and uses its upper row as the panel search limit. The automatic registration retains the original scanner-specific three-strip geometry; use reviewed per-acquisition coordinates with `--panel-rois` if necessary. A general scanner layout is not certified.

## Execute

After the public installer succeeds, from the repository root:

```bash
.venv/bin/python -m unittest discover -s tests -p test_calibration_audit.py -v
.venv/bin/python tools/calibration_audit.py \
  --metadata /data/icecores/July2026.ods \
  --hsi-root /data/icecores/July2026 \
  --anchor HSIUM-2195 --scan HSIUM-2010 \
  --output "$HOME/RC4_r72_calibration_audit_$(date +%Y%m%d_%H%M%S)"
```

For a new well substitute its actual metadata, raw directory and selected anchor/scan IDs. `--scan` may be repeated. This command is sequential; use [RMCA](RMCA.md) for the parallel well-wide audit. Optional panel ROI JSON maps DataID to `{"white":[row0,row1,col0,col1],"grey50":[...],"dark_grey":[...]}` with zero-based half-open native coordinates. Inspect the actual overlay even when supplying manual ROIs.

## Outputs and acceptance

- `calibration_review.html`: self-contained measured panel overlays, spectral curves, transfer curves, original scanner settings/log evidence and status.
- `panels/<DataID>/metadata_evidence.json`: spreadsheet settings, relevant ENVI fields, capture logs and header SHA256. A missing setting in the header/log is not confirmation.
- `panel_spectra.csv`: actual dark-subtracted measured target statistics and eligibility, original thresholds (>=99% valid, <=0.5% saturated, >=20 DN median).
- `provisional_common_gain.csv`: nominal white anchor median dark-subtracted response per exposure; only eligible white bands retained, no grey substitution. This is an explicit provisional gain definition; exact equivalence to the prior common gain generation has not been established. Relative response only, not absolute reflectance/transmissivity.
- `panels/<DataID>/transfer.csv`: per-band same-panel response ratios; `provisional_coefficients.csv` only when original RC4 `coefficients()` accepts coverage and panel agreement. Original 10% spread, 100-band coverage and 80% visible coverage rules are unchanged. Fixed 24-band detector and layer-grid coverage also reported; no preview estimates permitted in science.
- `calibration_audit.json`: review status. New diagnostic policy flags `HOLD_METADATA_REVIEW` when nominal settings match and at least two panels with >=20 matched bands in 430–960 nm all have median transfer below 0.5 or above 2.0. This is an intentionally conservative audit flag, not a validated scientific threshold, metadata correction or calibration rejection based on physics. No automatic exposure adjustment. This audit writes provisional coefficients only; explicit reviewed test approval is required for science processing.

For HSIUM-2010 the initial measured medians were approximately 0.29–0.31 despite matching spreadsheet settings. Compare acquisition logs and ENVI settings; inspect nearby same-setting acquisitions if exposure/gain cannot be confirmed. A weak WHITEREF does not establish the main scan illumination. Do not change metadata based only on the panel ratio. Resolve the discrepancy and visually approve anchor/transfer registration before promoting calibration. A separate instrumental WHITEREF/DARKREF SNR diagnostic does not replace in-image panel calibration.

## Measured validation and scope

The integrated command ran on Jetstream on original ALHIC-2501 inputs, including a ten-acquisition control set and independent section processing. The control set retained 207–209 strict bands and all mandatory detector/layer bands. HSIUM-2010 was initially held relative to the nominal anchor; the later separate low-illumination cohort is documented in [full-well science](RMCA_WELL_SCIENCE.md). That recovery does not validate absolute radiometry or guarantee detection completeness. Review actual panel registration and spectral evidence on each new core. See [release evidence](RELEASE_R72.md).
