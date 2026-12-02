# ALHIC-2501 RC4 v15 BLUE/NIR recovery

Requires the existing Jetstream v13 code and science output, original ENVI inputs
and DarkRef, frozen panel coefficients, and the pinned RC3 Python environment.
Use the same Jetstream account and paths as v13. The package uses the exact v13
review hashes and the v14 low-support selection. A v14 run is unnecessary.

## Run on Jetstream

```bash
cd "$HOME"
unzip -q RC4_fullwell_v15_blue_nir.zip
RC4_WORKERS=12 bash RC4_fullwell_v15_blue_nir/run_v15.sh
```

The default is 12 workers with one numerical-library thread per acquisition.
Nine queued pilot acquisitions replay first. It compares native support, bubble
masks, seed coordinates and recovered window counts with the archived measured
pilot. A pilot mismatch stops the extension. The tenth pilot scan remains a
local replay control because it has no original low-support windows. The
other 136 scans follow. Individual failures in the extension report HOLD.
The review still builds from verified completions, and the launcher exits 2
if any extension scan was held. Per-scan engine output and partial status are
in the uniquely named run directory. Rerunning makes a fresh run directory.

Optional `--plan-only` checks frozen inputs and prints the queue. It starts no
native scan jobs. On success the launcher prints the compact QC archive path
under the Jetstream home directory, alongside the native run log path shown
during startup. Return the QC archive for review. Per-scan native files remain
at the run directory. The disk estimate allows for three detector branches.

## Scope and measurements

- 145 acquisitions and 15,274 original LOW_SUPPORT windows are eligible.
  Retain every original PASS and EDGE_EXCLUDED row. The 22 frozen bottom-20-m
  acquisitions and the three flagged depth-scale scans are ineligible for
  recovery. The ten original v13 holds do not enter the recovery queue.
- Fixed BLUE 452.79–497.72 nm, NIR 850.06–897.29 nm, 18 strict channels
  per wing. JOINT uses all 36. Each branch uses the native 0.70 MAD
  threshold, clips on any selected saturated channel, and keeps the original
  geometry, safety margins and physical sampling.
- At each center, prefer original A support, then JOINT, then the sole usable
  wing. Retain one candidate per reconciled cross-route match within two
  pixels when the two native object masks support each other's centers.
  Record each suppression for QC. Pixels in routed support set the projected
  density denominator. Projected fraction uses the binary mask mosaic without
  summing overlapping shape areas.
- Only a LOW_SUPPORT row whose routed footprint passes the original RC4
  support threshold receives provisional geometry values. Keep unsupported
  windows as gaps. Shape distributions use a conservative full 9 x 9
  support patch check on the object's own detector. Profile size medians retain the v13 nominal-pitch convention. Object-level
  physical projected areas and the volume proxy use audited along-core and
  nominal across-core pitch. The volume proxy requires complete shape support
  in that window and the existing minimum count when there are bubbles.
- Values in the saved pilot's 955 recovered windows are provisional.
  No recovered pilot windows passed the complete shape support check for
  volume. The projected fraction uses a mask mosaic. The volume proxy
  represents neither observed porosity nor a replacement spectral product.
- The run provides a bubble-profile recovery. Optical and layer products
  retain the v13 selection and are referenced by path and checksum.

## Outputs

- `fullwell_bubble_primary_v15.csv` contains the original depth grid, density,
  projected fraction, shape metrics, and detector provenance.
- `RC4_fullwell_v15_measured_viewer.html` includes the well overview, section
  profiles, actual HDR crops with support and shape overlays, and a section
  CSV download.
- `fallback_plan.csv`, `fallback_summary.csv`, `profile_provenance.csv`,
  `routed_partition_manifest.csv`, and `frozen_v13_products.csv` describe the
  selection, outputs, and checksums. Each completed acquisition retains
  routed profiles, objects, support masks, and duplicate-match audit.

The separate measured pilot preview overlays the ten archived acquisitions
on the v13 well overview. The 955 recovered windows refer to this replay.
Native processing of the other 136 queued acquisitions is pending Jetstream.

## Validation

The package includes measured replay counts and a synthetic-cube regression
log. The synthetic test uses the pinned v13 engine, OpenCV and the same
native detector, shape, and profile subprocesses used by the launcher.
The archived measured replay matched the wing-union support and kept all
55,278 depth rows in order. It changed geometry only in the 955 recovered
pilot windows. The interactive preview's section selection, cursor and CSV
were also checked locally.
