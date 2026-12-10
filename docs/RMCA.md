# Full-well radiometric metadata consistency audit (RMCA)

Run before full-well scientific processing. This is a read-only audit of the original metadata and native ENVI acquisitions, not a production-calibration approval. No historical archive, mask, gain table or prior processing output is required. Use the installed r7.2 checkout. The command uses the public panel registration/measurement and coefficient functions already in the repository.

```bash
.venv/bin/python -m unittest discover -s tests -p test_rmca.py -v
export RMCA_OUT="$HOME/RC4_RMCA_$(date +%Y%m%d_%H%M%S)"
.venv/bin/python -u tools/rmca.py \
  --metadata /data/icecores/July2026.ods \
  --hsi-root /data/icecores/July2026 \
  --well-id ALHIC-2501 --anchor HSIUM-2195 \
  --workers 12 --output "$RMCA_OUT"
```

For a new well substitute its ID, paths and an explicitly reviewed top+bottom reference acquisition. `--geometry-only` performs metadata and header validation without reading panel pixels. Optional `--selection selection.json` maps Tube_Section strings to one DataID each; unresolved duplicates are not silently selected. Geometry-ready alternate acquisitions are still measured for the audit. Top-only, bottom-only and standard acquisitions remain in the inventory but are excluded from this science path. All original metadata values are preserved in the manifest; aliases are normalized only in derived rows. Conflicting aliases and duplicate DataIDs are held. The output must not overlap inputs or the source checkout. Use a fresh output directory for each audit.

## Audit method

Measure each geometry-ready scan once (12 parallel processes, one numerical-library thread per process). Use the native top-margin reference panel ROIs and matching DARKREF, no full science cube. Panel eligibility and coefficient coverage use the existing RC4 functions. Group by exact numeric TopLight, BottomLight, Exposure and FrameRate. Compare only matching 224-band wavelength grids. Within each group, for each panel and usable band in 430–960 nm compute the median log response across acquisitions. Each scan's panel score is the median log deviation across at least 20 available bands, exponentiated for plots. The provisional audit flags panel scores outside max(4 × robust MAD, ln(1.1)) of their panel-group center or a factor-of-two deviation from the cohort. At least two supported panels and three measured acquisitions are required; two flagged panels produce a hold, one flagged panel requires review. These are new diagnostic thresholds, not changed detector thresholds or certified metadata-error criteria. Coherent shifts affecting a whole group may escape a within-group audit; contaminated cohorts and differing target placement can also affect scores.

The explicitly supplied anchor is used only in its own acquisition configuration. Other groups receive a provisional candidate nearest the group median, if available; they are held for anchor review. Relative gains are not put on a common cross-group scale. A flagged anchor blocks its group. Existing strict coefficient and fixed detector/layer-grid checks still apply. No noise fallback can override missing strict radiometric coverage. No calibration or metadata correction is inferred from a ratio.

## Outputs and disposition

- `geometry_manifest.csv` — one row per original well record, including exclusions, geometry failure reasons and selection status.
- `acquisition_manifest.csv` — full geometry, panel, cohort and calibration disposition. `REVIEW_REQUIRED` is a numerical candidate, not automatic scientific approval; all HOLD statuses require resolution. `HOLD_ANCHOR_REVIEW` is normal for a different nominal configuration.
- `summary.json`, `run_inputs.json`, `source_provenance.json` — counts, policy, metadata hash, source hashes and commit.
- `measurements/<source_record>/` — measured registration PNG, native panel coordinates, spectra and source-header hashes, plus transfer and provisional coefficients where calculated.
- `groups/Gnnn/` — cohort scores, plots relative to the cohort and the anchor, group-specific gain and calibration audit JSON. Relative symlinks in `panels/` link to the measured outputs; they must be preserved if relocating the full run. A group is structurally compatible with the independent section runner, but the manifest and measured panel registrations must be reviewed before any explicit test approval. The [ALHIC-2501 batch adapter](RMCA_WELL_SCIENCE.md) consumes this tree; cross-configuration radiometric equivalence is not established.
- `rmca_review.html` — self-contained filterable manifest, measured group plots and measured registration thumbnails. Full-resolution images remain in the run tree.

An exit code of zero means the audit completed, not that every acquisition passed. Review the counts, failure reasons, plots, anchor eligibility and acquisition-selection ambiguity. The measured ALHIC-2501 audit and subsequent 253-acquisition batch completed on Jetstream with 12 workers; see [release evidence](RELEASE_R72.md). The original spreadsheet and ENVI data must remain unchanged.

For a compact review archive (does not contain the complete calibration tree), set `RMCA_OUT` to your completed audit directory:

```bash
(cd "$RMCA_OUT" && find . -type f \( \
  -name 'summary.json' -o -name 'run_inputs.json' -o \
  -name 'source_provenance.json' -o -name '*manifest.csv' -o \
  -name 'rmca_review.html' -o -name 'cohort_scores.csv' -o \
  -name 'calibration_audit.json' \) -print0 | \
  tar --null -T - -czf "$RMCA_OUT.review.tar.gz")
```

Retain the full output on the processing host. The self-contained report includes measured registration thumbnails.
