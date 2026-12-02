# RC4 r7 portability baseline — operator runbook

Status: private measured reproducibility baseline, source review candidate
unpublished. The validated reference host is Jetstream Linux, CPython 3.12.13.
WSL/Linux equivalent mounts are supported by design but WSL itself has not
been measured-tested. No Conda or container.

## 1. Install private handoff
Extract the ZIP into a new directory. From that directory:
```bash
export RC4_BASE_PYTHON=/absolute/path/to/cpython-3.12.13
bash tools/install_venv.sh
export RC4_PYTHON="$PWD/.venv/bin/python"
```
The installer refuses to overwrite an existing venv. It installs the exact
observed package versions, checks dependencies, verifies both upstream
manifests and runs source-level tests.

## 2. Configure frozen benchmark
```bash
cp examples/portable_config.json.example portable_config.json
# Edit the absolute paths in this JSON to match your mounts.
```
Use original frozen metadata, archived run and raw ENVI/DARKREF. Set v13_code
to the bundled upstream/v13_fullwell directory. All output paths must be
fresh and disjoint from original inputs. The original frozen metadata/config
may still reference absolute data paths: preserve equivalent mounts. Do not
edit them to bypass checksum guards.

```bash
OUT=/absolute/new/output_parent
"$RC4_PYTHON" tools/rc4.py --config portable_config.json preflight --output "$OUT/native"
"$RC4_PYTHON" tools/rc4.py --config portable_config.json section --output "$OUT/native"
"$RC4_PYTHON" tools/rc4.py --config portable_config.json pilot --output "$OUT/pilot" --workers 10 --plan-only
"$RC4_PYTHON" -u tools/rc4.py --config portable_config.json pilot --output "$OUT/pilot" --workers 10
```
Expected native profile: 200 rows, 185 columns, 35,721 compared values and
zero discrepancies. Expected pilot: 9/9, 955 recovered. This is a measured
benchmark, not a full-well rerun. Compare pilot gzip files to an earlier
complete nine-scan pilot with:
```bash
"$RC4_PYTHON" tools/compare_pilot_objects.py --reference /absolute/earlier/pilot --replay "$OUT/pilot"
```
The comparison reads exact decompressed bytes. A mismatch is HOLD for
review; do not automatically attribute it to compression.

## 3. New well
Copy configs/well.example.json to well.json. Follow MULTI_WELL.md and
DATA_FORMATS.md. Supply measured well-specific calibration inputs; no
implicit reuse of ALHIC calibration. Begin with metadata-only planning,
review automatic ROI imagery if needed, then execute one approved scan.
See the well-plan and well-section CLI commands in PORTABLE_CLI.md.
End-to-end arbitrary-well recovery and full-well aggregation are not
validated. Original RC3 auto ROI retains its width; audit strict depth.

## 4. Viewer (v6.1)

See [viewer setup](VIEWER_V6_1.md) for optional background root and display modes.
Set review, hdr_root and optionally bubble_profiles in the benchmark config.
```bash
"$RC4_PYTHON" tools/rc4.py --config portable_config.json viewer --output "$OUT/viewer.html" --workers 12
```
Uses existing measured full-well review products. Static payload inspection
passed; interactive viewer acceptance and full-well replay remain open.
See LAYER_LIMITATIONS.md before interpreting layer candidates.

## 5. Repository boundary
The source-review archive intentionally excludes private inputs and frozen
manifests. It is not a standalone scientific installation. No license has
been selected. Do not push or publish; see GITHUB_RELEASE_CHECKLIST.md.
