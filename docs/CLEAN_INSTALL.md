# Clean installation — RC4 r7.2 (Linux / WSL)

Git and Python 3.12 with venv support are required. The reference environment was CPython 3.12.13 on Jetstream. 

```bash
git clone https://github.com/andreigithubK/HSI-Icecore.git
cd HSI-Icecore
bash tools/install_venv.sh
.venv/bin/python examples/00_metadata_demo.py --output "$(mktemp -d)/demo"
```

The installer refuses to overwrite an existing environment, installs pinned dependencies and runs source tests. Historical tests may explicitly skip when their restricted files are unavailable. Source-only PASS and the synthetic geometry demo do not establish measured acceptance.

**The Standard viewer is the default; use `--scientific` only to request the high-quality HTML with CSV controls.** Follow the [complete independent user guide](QUICKSTART_R72.md) for actual metadata, calibration, single-section science, ALHIC-2501 batch processing and viewer generation. Full-well processing on other cores is not yet validated; read the [release record](RELEASE_R72.md).
