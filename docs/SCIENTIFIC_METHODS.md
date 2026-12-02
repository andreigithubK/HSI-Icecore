# Scientific method, provenance, and release boundaries

The full-well RC4 program analyzes registered ALHIC-2501 **top+bottom** hyperspectral acquisitions. The primary ROI is the measured `PxDimensions` rectangle in the corrected Maine metadata. `Ytop_X` and `Ybottom_X` define the usable axial domain relative to `TopDepth` and `BottomDepth`; the acquisition crop offset must be accounted for when converting pixel rows to well depth. Out-of-ROI and depth-inconsistent samples are held, not silently corrected.

The archived workflow uses source ENVI cubes with dark references and calibrated top+bottom illumination. The calibration uses same-acquisition white, 50% gray and 25% gray references on accepted unsaturated bands; agreement is checked and white, grey50 then dark-grey transfer is preferred per band; per-wavelength linearity, clipping, and SNR rejection are reflected in the frozen panel coefficients. The bottom-only directional spectroscopy experiment is distinct: its uncalibrated bottom-light measurements must not be substituted for the RC4 top+bottom radiometry.

## Bubble geometry, recovery and supported measurements

The v13 native detector produces seed coordinates, valid center support masks, shape masks and physical sample-window profiles. A 5 mm profile step appears in the archived full-well measurements. The density denominator is based on measured valid support, not arbitrary image width. Physical along-core pixel pitch comes from audited depth mapping; the nominal across-core pitch is handled separately. Low-support and edge-excluded bins remain flagged.

v15 adds a **provisional** recovery when the broad-band detector lacks usable support. The BLUE branch uses 452.79–497.72 nm and NIR 850.06–897.29 nm, 18 strict bands per wing; the JOINT branch combines both. MAD threshold stays at 0.70. Spectral clipping is tested per branch. Original valid v13 support wins; duplicated cross-route detections are reconciled by native shape support. Projected fraction uses the union mask mosaic; incomplete shape patches cannot produce an accepted volume proxy. In the archived ten-scan measured pilot, 955 windows were recovered and **zero** recovered volume windows were accepted. These results must not be conflated with an all-well recovery.

## Optical products, layers and visualization

RC4 spectral/background tracks are kept separate from bubble morphology. An HDR preview is a tone-mapped image derived from real HSI measurements; it is not an unstretched raw DN representation. The v5 viewer overlays independently calculated tilted-layer *candidates* on measured HDR imagery, with a score threshold slider. Layer candidates and upper-/lower-light anisotropy are diagnostics; they are not extra source acquisitions or established layer boundaries. Viewer plots must have labeled axes and documented units. Where support is insufficient, leave the corresponding well-depth gaps visible.

## Acceptance sequence

1. Source and input hashes, corrected metadata, top+bottom selection, geometry and ROI passed.
2. Native one-scan measured replay from the ENVI input completed in clean Linux/WSL with explicit paths.
3. Exact archived native baseline per-scan comparison passed (depth, density, support, size and flags).
4. Review optical/layer products and measured HDR rendering, then run v15 pilot gate and full recovery separately.
5. Verify code/data provenance, legal license and source permissions; only then prepare a public repository release.

No simulated data or schematic viewer may be called a measured preview. The included original measured HTML is explicitly labeled as **archived**.
