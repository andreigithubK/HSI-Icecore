# Jetstream validation — revision 3

The uploaded native log and regression report confirm a measured section 269 replay. The original executable symlink is preserved rather than resolved to the bare interpreter. No upstream science files were modified. The report scan field was blank; identity was checked against the execution log and reproduction inputs. The sanitized report omits local paths; raw validation archive remains private. Native ROI height × width is 6495 × 294; audited geometry endpoints 254.85 and 255.88 m; native profile log depth 254.865–255.860 m.

## Next gate: v15 pilot only

Use previously established Jetstream replay.env, kept outside version control. From this revision's root:

```bash
source /absolute/path/to/replay.env
export RC4_PILOT_OUT="$(dirname "$RC4_V13_RUN")/portable_v15_pilot_$(date +%Y%m%d_%H%M%S)"
RC4_WORKERS=10 bash tools/run_v15_pilot.sh --plan-only
RC4_WORKERS=10 bash tools/run_v15_pilot.sh
cat "$RC4_PILOT_OUT/pilot_regression.json"
```

Nine checksum-gated acquisitions run with ten worker slots. The archived tenth control is not queued by the original v15 runner. The new wrapper intentionally stops before the other 136 jobs and does not assemble a full-well result. Native checks compare measured branch support, bubble masks and coordinates, recovered counts and frozen v13 input integrity. Expected recovered count 955; the wrapper passed on Jetstream (console report; raw archive pending). Real measured PNG crops are under scans/*/measured_crop.png. Retain regression report, partial status, crops and errors privately.

Viewer generation and embedded data inspection passed. See reports/jetstream_viewer_check.json. Browser interaction was not tested.
