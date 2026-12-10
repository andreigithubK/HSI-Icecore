# RC4 r7.2 — measured release record

This source release candidate consolidates the independent raw-to-viewer workflow and the historical comparison. It retains the previously validated native science algorithms and thresholds. The release is **provisional scientific processing**, not production calibration or geological confirmation. No new raw processing is required to package the accepted result.

## Measured Jetstream evidence (December 9, 2026)

- Reference environment: Linux, Python 3.12.13; original ALHIC-2501 ODS and ENVI inputs, no historical gain or science outputs as inputs. Source installation and independent section processing succeeded.
- RMCA inventory 1,036 records. Full-well run: 253/253 selected acquisitions completed; 229.638712 m usable ROI length over a 0–326.8 m nominal well range (70.3%); 46,316 physical windows, of which 34,408 valid (74.3%); 2,669 tilted-layer candidates.
- All 253 sections had measured strict support for required detector/layer grids; 186 passed the reference noise diagnostic, 67 used the fixed-grid fallback (including all 14 low-light acquisitions). Noise fallback does not restore lost sensitivity. All 14 low-light scans were processed using their measured separate anchor, adding 12.98 m of ROI coverage.
- Public viewer visually accepted by the operator; live default-mode build PASS: 253 acquisitions, 506 measured images, seven CSV controls removed, 75,508,395 bytes; public SHA-256 `5b18a42ffc618ff0098df00d69ac2d57eb16fd9b9120c972c36615b72dbc2797`, numerical/non-image payload SHA-256 `024556e52aa98ec4afaa729d33ee6dbc692e199259dc394d43b9b5446e180da1`. The scientific option remains explicit. Full live scientific-mode build with the final CLI was not separately re-executed; earlier live full viewer and offline mode tests passed. Approved public HTML contains acquisition notes and diagnostic paths; distribution requires data-owner approval.

## Source acceptance

The local release preparation ran 77 unit tests on Jetstream: 75 passed, two expected private-input tests skipped, zero failures. The synthetic metadata geometry example passed. The optional legacy Node test was skipped because Node was not installed. This is source acceptance, separate from the measured results above. The operator verified the public viewer visually. The clean post-publication clone and measured replay remain pending.

## Historical measured comparison (not ground truth)

Same DataID and mutually nearest physical depth samples within 2.5 mm; no interpolation. 299 old acquisitions, 253 new, 245 common, 54 historical-only and 8 new-only. 741,816 matched field values (66,661 in last 20 m). The old-only reasons are not yet attributed individually. Of 242 common registered geometries, 231 agree at both ROI boundaries to 1 µm and 11 differ; three lack historical registered geometry. Largest changes: top 497.6 mm, bottom 176.4 mm. All 21 last-20-m common boundaries agree. The old and new layer candidate totals on common acquisitions are 2,620 and 2,594; last 20 m 233/233. Counts do not establish individual object or layer matches.

| Last 20 m, 21 common acquisitions | Pairs | Old median | New median | RMSE | Pearson r |
|---|---:|---:|---:|---:|---:|
| Bubble density (cm⁻²) | 3302 | 44.731 | 44.738 | 1.229 | 0.9720 |
| Equivalent diameter (mm) | 3302 | 0.5171 | 0.5171 | 0.01341 | 0.9322 |
| Projected bubble fraction | 3302 | 0.21158 | 0.21077 | 0.00506 | 0.9649 |
| Orientation strength | 3302 | 0.49894 | 0.50510 | 0.03813 | 0.9522 |
| Background visible (relative) | 3339 | 0.61469 | 0.60706 | 0.01937 | 0.9970 |
| Paired optical index 550–700 nm | 3339 | 0.21575 | 0.21507 | 0.00489 | 0.9976 |

Full common G002 density correlation 0.9867, RMSE 1.253 cm⁻²; low-light correlation 0.9907 (13 common acquisitions); G003 correlation 0.9564 only where both are valid. G001 correlation 0.7797 warrants caution. The paired median diameter ratio is 1.0 in each regime. No prespecified pass thresholds; historical results are comparison references, not independent ground truth.

![Matched measured profiles in the final 20 m](images/r72_benchmark_last20.png)

*Historical and independent measurements at common matched depth windows only; no gap interpolation. Differences are conditional on shared valid support.*

## Limitations and scope

- Production calibration approval remains pending. The full-well adapter is specific to ALHIC-2501 (explicit reviewed low-light membership, G002 reference and 100 µm pitch). Metadata planning, panel calibration and the single-section CLI accept user-supplied inputs but scientific transfer to other cores/scanners is not validated. A generic batch adapter is future work.
- G003 valid physical windows only 30.1%; 8,382 low-support windows were withheld. Six acquisitions had no valid density windows. The 50% center-support criterion is unchanged. Relative optical responses across regimes are not validated on a common absolute scale. The low-light group is provisional; no absolute visible-response paired comparison exists for it.
- Bubble density is projected area-normalized; overlapping windows do not count distinct objects. Volume proxy is not gas volume or measured porosity. Tilted layers are candidate features, not confirmed geology. HDR/gamma/Telea are display products.
- The public HTML retains its plotting data and acquisition inventory. Raw cubes, original metadata spreadsheets, gain/transfer tables and scientific exports are separate from the source distribution.
- Local release staging passed before the documentation-only review. Final commit, remote publication, CI and clean post-publication independent installation must be recorded when actually completed. Do not treat a prepared package as a published release.

Start with [the r7.2 user guide](QUICKSTART_R72.md). Historical r7.1 replay scripts and Git history are retained for comparison only.
