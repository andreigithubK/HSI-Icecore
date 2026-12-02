# RC4 unified interface (revision 5)

Use the CPython 3.12.13 environment from tools/install_venv.sh. All paths in the private JSON configuration are absolute. The calling Python is always the child interpreter, not an archived executable. Never commit the filled configuration.

```bash
.venv/bin/python tools/rc4.py --config portable_config.json preflight --output /new/replay
.venv/bin/python tools/rc4.py --config portable_config.json section --output /new/replay
.venv/bin/python tools/rc4.py --config portable_config.json pilot --output /new/pilot --plan-only
.venv/bin/python tools/rc4.py --config portable_config.json pilot --output /new/pilot
.venv/bin/python tools/rc4.py --config portable_config.json recovery --output /new/recovery --plan-only
.venv/bin/python tools/rc4.py --config portable_config.json recovery --output /new/recovery
.venv/bin/python tools/rc4.py --config portable_config.json viewer --output /new/viewer.html
.venv/bin/python tools/rc4.py --config portable_config.json fullwell --output /new/fullwell --plan-only
```

The fullwell command requires an original RC3 output root, archived original workflow config, frozen v12.1 last-20m run, and noise parameters; use a fresh output directory under the allowed old-root _rc4_runs hierarchy. Native fullwell plan-only writes preparation files; it is not read-only. To execute after a plan, use a different new output directory; audited resumption requires the original CLI. Section is the fixed validation acquisition HSIUM-2010/269, not an arbitrary-input general engine. V15 pilot defaults to 10 workers, recovery/fullwell/viewer to 12. Recovery uses the full 145-acquisition queue with the nine-pilot gate first.

The original upstream v15 source is untouched. The portable adapter verifies its archive manifest, creates a temporary runtime copy, substitutes the selected interpreter for the archived interpreter, verifies the relocated v13 source against every recorded hash, selects hash-verified noise parameters, and sets the rebased child workflow interpreter. The staged copy is removed after the child finishes. No detector settings, calibration conditions, routing, thresholds or acceptance tests are changed.

Frozen config, operational metadata and ENVI plan currently retain their original absolute paths. The CLI makes path inputs explicit but does not rewrite frozen scientific inputs. Equivalent mounts remain required. Fully relocating raw input and archived configuration is a subsequent gate, requiring a manifest-verified mapping and measured replay. The v15 fresh-environment adapter passed the nine-gated pilot on Jetstream. Full recovery remains untested.

General well commands (use a new output path matching output_root for planning):

```bash
.venv/bin/python tools/rc4.py --config well.json well-plan --output /new/plan --plan-only
.venv/bin/python tools/rc4.py --config well.json well-section --scan YOUR_DATAID --output /new/section --plan-only
.venv/bin/python tools/rc4.py --config well.json well-section --scan YOUR_DATAID --output /new/section
```
