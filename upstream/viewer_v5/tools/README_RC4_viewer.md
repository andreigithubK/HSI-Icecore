# Build the ALHIC-2501 RC4 viewer on Jetstream

Extract the package at the RC4 checkout root. It adds a builder and its display template under `tools/`. Run it after RC4 finishes writing the review tables and the archived HDRs.

From the RC4 checkout on Jetstream:

```bash
runs=/hsidata/hsioutput/_rc4_runs
py="$HOME/HSI-icecores_rc3_lab_20260726_r10_workflow_uv/.venv/bin/python"
"$py" tools/build_rc4_viewer.py \
  --review-dir "$runs/ALHIC2501_RC4_v13_fullwell/review" \
  --out "$HOME/ALHIC2501_RC4_rebuilt_HDR.html"
```

The viewer puts bright and dark tilted-layer candidates above the bubble and
spectral tracks on their shared depth axis. Click a layer marker to move the
cursor to that candidate and see its trace on the registered HDR when available.
The Minimum layer score slider filters the saved candidates across the profile markers, HDR overlay, section candidate list, and layer CSV. Raising it keeps only candidates at or above the threshold. Set it to Off to show all candidates allowed by the Layer display setting.

The HDR and synchronized section tracks are immediately below the plot stack. Changing the depth span keeps the image width fixed and adjusts the height of the image, profiles, and layer traces together to preserve the HDR aspect ratio.

The compact v13 aggregate does not include equivalent diameter. The builder
looks for a v15 bubble table in the review directory, at the run root, or in
a sibling RC4 v15 run whose input manifest matches the v13 table. It uses the
published v15 diameter measurements and retains the provisional recovery flags.
If v15 is stored elsewhere, pass `--bubble-profiles /path/to/fullwell_bubble_primary_v15.csv`.
For a v13-only build, the builder checks the original per-scan physics tables
for measured diameters on the same depth grid and reports how many it recovered.

Run coverage includes section availability and the recorded frame rate and exposure. A collapsed Parameter dictionary at the bottom defines the default and optional tracks.

The default output embeds the rendered HDR images so the HTML travels as one file.
With `--mode directory`, the HTML references a sibling `<output stem>_HDR/`
folder. Keep the folder alongside the HTML. Both formats work offline.

The review directory supplies the acquisition status, bubble and optical
profiles, strict depth map, layer candidates and HDR manifest. The builder
loads the original PNGs using the manifest paths and checks them against the
listed SHA-256 and audited dimensions before producing display JPEGs. It
prefers plain HDR, with flagged HDR as the archive-verified alternative.
If a run has moved, pass its root or copied HDR folder using `--hdr-root`.
The builder reports every registered acquisition without a verified image.
The static overview is taken from `fullwell_profiles.png` when available.

The tool uses the RC4 Python environment and Pillow, with 12 HDR workers by
default. It holds section 22 and the three flagged frozen v13 depth scales.
The shallow recovery experiment remains in its separate QA products.
