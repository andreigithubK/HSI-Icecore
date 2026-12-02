# Independent Python environment / bundled v13 source gate

The original v13 archive contains the RC3 native engine and study-specific calibration/metadata CSVs. All 78 archive-manifest entries verify; its parallel.py hash matches the successful Jetstream preflight. This is a PRIVATE staging package, not a public Git repository. The v13 subtree is ignored by Git until source/data redistribution is reviewed. No original upstream files were edited.

The successful Jetstream environment used CPython 3.12.13 and the 27 exact package versions in requirements-jetstream.txt. This is an observed freeze, not a hash-locked cross-platform dependency resolution. The source tests on the preparation host used a different interpreter and dependency inventory; the pinned fresh installation and relocated v13 measured profile regression subsequently passed on Jetstream (console evidence).

## Jetstream first independent environment test

From the private r7 directory, run:
```bash
source ../ICE_RC4_portable_20261130/replay.env
export RC4_BASE_PYTHON="$(readlink -f "$RC4_PYTHON")"
bash tools/install_venv.sh
export RC4_PYTHON="$PWD/.venv/bin/python"
export RC4_V13_CODE="$PWD/upstream/v13_fullwell"
export RC3_CODE_ROOT="$RC4_V13_CODE/engine"
export RC4_ONE_OUT="$(dirname "$RC4_V13_RUN")/portable_clean_HSIUM-2010_$(date +%Y%m%d_%H%M%S)"
bash tools/one_section.sh
bash tools/one_section.sh --execute
cat "$RC4_ONE_OUT/native_regression.json"
```

This reuses only the standalone CPython executable, not the original site-packages. The adapter checks every frozen source hash and permits a relocated source copy. It compares the bundled noise parameters with the original archived path before using the bundled copy. The original noise file and archived configuration must still be accessible for this first test. It uses the original measured ENVI mount and archived v13 run; it will not rewrite paths or archived inputs. The separately validated portable v15 adapter replaces archived interpreter references and verifies the relocated v13 source; see JETSTREAM_R6.md.

On WSL/Linux use a separate CPython 3.12.13 installation and mount equivalent archived inputs. Full relocation of archived config, raw HSI plan and noise provenance remains a separate gate. No Conda or container is needed.
