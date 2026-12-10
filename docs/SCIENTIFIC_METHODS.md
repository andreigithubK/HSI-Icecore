# Scientific methods — independent RC4 r7.2

The workflow extracts projected bubble-feature statistics, matrix and bubble-pixel spectra and tilted-layer candidates from combined top+bottom VNIR hyperspectral acquisitions. Measurements are mapped to physical depth. The native RC4 engine and thresholds are reused; the calibration and run contracts are built independently from original metadata and raw ENVI main/DARKREF files.

## 1. Geometry and acquisition eligibility

Select the reviewed `PxDimensions` ROI inside the physical marker domain. If physical marker rows y₀, y₁ correspond to depths z₀, z₁, the linear axial mapping is z(y) = z₀ + (y − y₀)(z₁ − z₀)/(y₁ − y₀). Apply it to native image rows, including the ROI offset, rather than stretching the crop to the original physical endpoints. The across-track pitch is supplied independently (100 µm for ALHIC-2501); axial pitch comes from the depth mapping. Invalid or missing geometry is held; unscanned gaps remain gaps. See [metadata schema](MULTI_WELL.md).

## 2. Radiometric calibration and strict spectral coverage

Subtract the matching camera DARKREF. Register the white, grey50 and dark-grey in-image references. Construct a provisional wavelength-dependent common gain from the reviewed anchor's eligible white-panel median dark-subtracted response divided by exposure. Derive per-scan transfer from matching panels and require agreement (relative spread ≤10%) and strict calibrated coverage (normally at least 100 bands and 80% of anchor-usable visible bands). Apply signed dark subtraction and divide by gain and exposure with the scan transfer incorporated in the calibrated response. The result is a **relative camera-response quantity**, not absolute reflectance or transmissivity. No uncalibrated or preview-interpolated bands enter science. See [calibration audit](STANDALONE_CALIBRATION.md).

The RMCA compares acquisition cohorts by actual panel measurements and nominal illumination, exposure and frame rate. Separate reviewed regime anchors are used where appropriate. Partial spectral coverage in the low-illumination regime relaxes aggregate coverage only, not strict support for mandatory grids or panel agreement. See [RMCA](RMCA.md) and [batch policy](RMCA_WELL_SCIENCE.md). Cross-regime radiometric equivalence has not been validated. The separate bottom-only directional spectroscopy experiment is not a calibrated input to this workflow.

## 3. Bubble-feature detection and geometry

The native detector uses 24 fixed bands sampled across the anchor-usable 550–900 nm range. All selected bands must be strictly calibrated for the scan. Reference diagnostics use the in-image white panel and matching DARKREF (SNR ≥20, relative throughput ≥0.15, white saturation ≤0.001 for every fixed detector band). A failed diagnostic can be flagged `DEFAULT_FIXED_GRID` under the measured-or-default policy; it does not override missing radiometric support or prove sensitivity. The detector estimates local residual noise robustly and retains the native MAD threshold parameter 0.70. Local maxima, native segmentation and shape/quality filtering characterize projected features.

The detector supplies seed positions, usable center-search support, shape masks and physical profiles. Density is accepted seeds per usable projected area, not nominal crop area. A valid physical window requires edge safety (25 mm at the section ends), at least 50% usable center support and valid objects. Physical windows are 10 mm long at 5 mm steps; counts overlap and are not a unique-object census. Projected bubble fraction, equivalent diameter, elongation and axial orientation summarize supported feature geometry. The sphere-equivalent volume proxy uses πd³/6 per object and is normalized by projected area; it is not measured 3D gas volume or porosity. Unsupported results remain flagged or missing.

Historical v15 BLUE/NIR recovery is a separate archived algorithm (18 strict bands per wing, 452.79–497.72 and 850.06–897.29 nm, and a combined route). Its ten-scan pilot recovered 955 windows with no accepted recovered volume windows. Those products are historical comparison references, **not** an automatic fallback or a prerequisite in the independent r7.2 workflow.

## 4. Optical and layer products

Background and bubble-pixel response statistics are measured separately in 5 mm optical bins. Eligible bands are strictly calibrated and valid pixel support is required. Visible (430–700 nm), red (600–750 nm) and NIR (850–960 nm) summaries use measured values. Positive finite ratios include bubble/background visible and background NIR/visible. The viewer also derives a paired optical index R/(1+R), where R is the median of positive matched-band background/bubble ratios within 550–700 nm in a bin. The index is relative, not absolute transmission.

Tilted-layer candidates use the native calibrated linear layer source across anchor-usable 600–750 nm. The narrow coherent linear/multicue detector reports depth, inclination, polarity and score. Strong and weaker candidates need review; they are not an independently verified geological stratigraphy. See [layer limitations](LAYER_LIMITATIONS.md).

## 5. Display and verification

HDR is tone-mapped measured imagery; Telea is a bubble-hole-inpainted display background. Section-wide contrast stretch, gamma and local layer contrast are display-only. Neither changes the detector, calibration, depth registration or numerical profiles. Median/MAD display bins preserve gaps and regime boundaries. See [viewer guide](RMCA_VIEWER_GUIDE.md).

![Measured section 332 physical and optical profiles](images/r72_section332_profiles.png)

*HSIUM-2210, ALHIC-2501 section 332, independently processed from original HSI and metadata. Optical axes show relative response; unsupported density windows are not plotted as zeros.*

The measured ALHIC-2501 execution and historical paired-window comparison are documented in [release evidence](RELEASE_R72.md). Source/unit tests and numerical reproducibility do not establish independent detection completeness, calibration certification or geological truth.
