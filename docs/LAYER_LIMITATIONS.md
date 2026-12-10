# Known layer detection limitations — RC4 r7.2

Numerical reproducibility is not geological validation. The narrow coherent
linear/multicue layer detector has demonstrable misses in HSIUM-2010
(section 269). From the existing archived measured HDR and v5 trace records:

- 18 candidates (16 strong, 2 weak dark); possible side lobes are not
  independent layers.
- Broad dark region: HDR contrast peak at 255.5421 m; apparent half-maximum
  interval 255.5015–255.5598 m, width 58.3 mm, -55.0% display brightness
  relative to a local baseline, eight of eight lateral blocks agree.
- Broad bright region: peak 255.8014 m; apparent interval 255.7868–255.8114 m,
  width 24.6 mm, +16.4% display brightness, eight of eight blocks agree.
- Neither region has a corresponding archived center trace. Some inclined
  detections may reflect bubble-texture alignments. These are review findings,
  not a ground-truth layer census.
- Measurements are based on tone-mapped HDR, not calibrated reflectance or
  true physical layer thickness. Separate spectral-only catalogue unavailable.

The example is a historical measured diagnostic, not a new r7.2 layer match. The independent release preserves the narrow detector; candidate-count agreement does not establish layer-by-layer correspondence or completeness. Broad bright/dark regions and independent spectral changes require separate scientific validation. See [scientific methods](SCIENTIFIC_METHODS.md) and [release evidence](RELEASE_R72.md).
