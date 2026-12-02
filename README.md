# HSI-Icecore

## From Scan to Stratigraphy
**A Reproducible Hyperspectral Workflow for Non-Destructive Ice-Core Characterization**

Hyperspectral imaging · Bubble microstructure · Depth-resolved stratigraphy

HSI-Icecore is a metadata-driven Python framework for extracting co-registered spectral and image-derived measurements of bubble abundance, size, and shape from hyperspectral ice-core scans at submillimeter spatial resolution. It extends conventional visual logging to support standardized selection of intervals for subsequent microscopy, micro-computed tomography, chemical, isotopic, and gas analyses.

Developed using the ALHIC-2501 ice core (Allan Hills, Antarctica), within the Center for Oldest Ice Exploration (COLDEX) research program.

| Profile sections | Registered HDR sections | Bubble-density windows | Layer candidates |
| :---: | :---: | :---: | :---: |
| **299** | **296** | **50,253** | **2,981** |

*Current measured RC4 viewer inventory (v15 primary bubble profiles): 55,278 profile rows, 54,965 optical rows, 50,237 diameter values. Registered image depth range: 1.463–326.795 m. Three acquisitions have held depth scales; section 22 is excluded by the viewer. Gaps are retained.*

[![Full icecore overview: measured HDR strip and depth-aligned bubble profiles from the RC4 viewer](docs/images/full_icecore_overview.png)](docs/images/full_icecore_overview.png)

*Generated from the measured viewer's registered HDR and v15 primary profile payload. Image strip is downsampled and horizontally aligned to physical depth; only 296 depth-registered acquisitions are plotted. Click the overview to inspect the full-resolution figure.*

## Scientific workflow

1. Read raw ENVI hyperspectral cubes (224 spectral bands).
2. Calibrate with reference targets and screen wavelengths using signal-to-noise ratio, relative response and saturation.
3. Identify the core-only ROI from acquisition metadata.
4. Detect bubble-like features using robust spectral residuals and local maxima, then segment and characterize objects.
5. Map measurements to physical depth and summarize in 1-cm windows stepped every 0.5 cm.
6. Derive geophysical indicators and rank candidate intervals for follow-up sampling.

## 1. Imaging and calibration

<table>
<tr><td width="50%"><img src="docs/images/icespec_scanner.jpg" alt="IceSpec scanner photograph" width="100%"/></td><td width="50%"><img src="docs/images/dark_field_geometry.png" alt="Oblique dark-field illumination geometry" width="100%"/></td></tr>
<tr><td>IceSpec push-broom scanning system</td><td>Top and bottom oblique illumination geometry</td></tr>
</table>

- Specim FX10e VNIR camera, 224 bands, approximately 432–1004 nm.
- Nominal transverse sampling: 0.1 mm/pixel.
- Oblique dark-field illumination records scattered light; top illumination emphasizes surface features, while bottom illumination emphasizes bubbles and internal structure.
- The poster's bubble scans use 100% bottom and 50% top illumination. RC4 production uses combined top+bottom acquisitions only.

Raw frames include the ice, reference targets, holder/background and end strips. Metadata supplies the expected core geometry; intensity, texture, connected components and morphology support ROI refinement. RC4 prioritizes audited pixel coordinates and holds unsuitable or uncertain geometry for review.

![Reference targets and core ROI](docs/images/core_roi.png)

### Usable spectral window

Reference-based relative response and signal-to-noise estimates provide wavelength screening. Let W and D denote the white-target and camera dark-reference signals and N the combined wavelength-dependent noise.

- Relative response: R(λ) = (raw − D)/(W − D)
- Reference SNR: |W − D|/N
- Relative throughput: T(λ) = (W − D)/max(W − D), not absolute transmission.

Poster screening: SNR ≥ 20, T ≥ 0.15, saturation ≤ 0.1%. The HSIUM-1033 example retains **197 bands over 437–970 nm**, with median reference SNR **100.2**. This is instrument-reference SNR, not the SNR of ice-core features.

![Measured reference SNR and selected wavelength range](docs/images/reference_snr.png)

## 2. Bubble-object measurements

The poster detector forms a broadband image from the usable bands, removes the local median background, and detects residual peaks above 0.7 robust standard deviations (σ = 1.4826 × MAD). Local maxima, watershed segmentation and component/quality filtering separate and characterize neighboring features. The poster reports a minimum accepted equivalent diameter of 0.195 mm; these are optical image-feature measurements, not a direct gas census.

<table>
<tr><td width="38%"><img src="docs/images/bubble_detection.png" alt="Measured bubble detection example" width="100%"/></td><td width="62%"><img src="docs/images/bubble_geometry.png" alt="Bubble geometry and volume proxy definitions" width="100%"/></td></tr>
<tr><td>Bubble-feature detections</td><td>Projected geometry and measurement definitions</td></tr>
</table>

- Abundance: count density and projected area fraction.
- Geometry: equivalent diameter, elongation, orientation angle and orientation strength.
- Sphere-equivalent volume proxy: V* = πd³/6. This emphasizes larger objects; it is not a measured three-dimensional gas volume.
- Spectral measurements: bubble-center and surrounding-ice spectra, spectral contrast, slope, extrema and blue/NIR ratios.

![Measured bubble and surrounding-ice spectra and spectral contrast](docs/images/bubble_spectra.png)

Background-ice spectra characterize the surrounding matrix independently of bubble-centered measurements. In RC4, gated Blue/NIR recovery can supplement the primary detector where broadband measurements lack usable support. Recovered measurements retain provisional support and quality flags.

## 3. Depth profiles and candidate intervals

Audited metadata maps each valid image row to physical depth. Sections are aligned on a common icecore depth axis, with unscanned intervals left as gaps, without interpolation. The portable implementation accounts for the acquisition-crop offset and audited endpoints.

The standard profiles use **1 cm windows stepped every 0.5 cm**. Four partly decorrelated scoring families represent:

| Family | Measurements |
| --- | --- |
| Abundance and volume | Density, projected area fraction, volume proxy |
| Size, shape and orientation | Diameter, elongation, orientation strength |
| Bubble-center spectra | Optical contrast and spectral descriptors |
| Background-ice spectra | Matrix optical and spectral response |

The poster's local anomaly method compares each window with neighboring measurements within ±10 cm of the same scan, excluding the central ±1.25 cm. Robust deviations from the local median are normalized by MAD; regression accounts for geometry and acquisition effects. Candidate intervals require one family score ≥ 2.5 or two ≥ 2.0 after artifact rejection. Adjacent windows are merged and ranked by anomaly strength and multi-family support. The poster describes this anomaly-ranking approach; its historical interval totals are not substituted for the current viewer’s tilted-layer candidate count.

Candidate intervals are priorities for laboratory investigation, not confirmed geological layer boundaries. Continuous full-icecore change-point analysis, multivariate segmentation and independent stratigraphic interpretation remain research directions.

## 4. From raw scan to interactive profiles

**[Download the interactive measured ALHIC-2501 viewer](viewer/ALHIC-2501_RC4_v6_1.html)** (save the HTML locally, then open it in a browser). This v6.1 public viewer includes 296 registered HDR images and 296 bubble-removed background images as web-size derivatives, all background contrast modes, and complete numerical profile payloads.


<table>
<tr><td width="28%"><img src="docs/images/raw_hsi.png" alt="Raw hyperspectral scan with calibration target and core" width="100%"/></td><td width="72%"><img src="docs/images/processed_section.png" alt="Poster example of registered bubble, background and layer features" width="100%"/></td></tr>
<tr><td>Raw HSI scan and ROI</td><td>Poster example of registered features and profiles</td></tr>
</table>

The current portable RC4 viewer aligns measured HDR, bubble-removed background and profile tracks on a shared depth axis. Background display modes include original Telea reconstruction, contrast stretch and local layer contrast. The layer score control filters existing candidates; display enhancement does not modify scientific measurements.

![Measured RC4 section 269 with registered HDR and bubble profiles](docs/images/section269_measured.png)

*Archived RC4 example, ALHIC-2501 section 269 (HSIUM-2010), 254.863–255.858 m. Image horizontally enlarged for profile comparison; invalid windows are not filled.*

## Reproducibility and software status

RC4 r7.1 is the portable scientific software baseline. The measured viewer inventory was originally extracted from the archived v5 build (30 November 2026). The supplied v6.1 measured viewer is included with resized imagery; all numerical profile payloads and layer coordinates are preserved. The following checks are independent of the viewer inventory figures above.

| Benchmark | Result |
| --- | --- |
| Native measured replay, HSIUM-2010 | 200 rows; 185 columns; 35,721 compared values; zero discrepancies at stated tolerances |
| Gated Blue/NIR recovery replay | 9 acquisitions; 955 recovered windows, matching the expected total |
| Portable viewer v6.1 | Source tests passed; full measured interactive acceptance pending |

The measured reference environment was clean Jetstream Linux, Python 3.12.13. Full-icecore fresh replay, independent scientific validation on other cores, and reliable automatic layer-boundary detection remain ongoing work.

## Getting started

- [Clean installation](docs/CLEAN_INSTALL.md)
- [Reproduce one measured section](docs/REPRODUCE_ONE_SECTION.md)
- [Portable CLI and configuration](docs/PORTABLE_CLI.md)
- [New-core metadata](docs/MULTI_WELL.md) and [data formats](docs/DATA_FORMATS.md)
- [Interactive viewer](docs/VIEWER_V6_1.md)
- [Scientific methods](docs/SCIENTIFIC_METHODS.md) and [layer limitations](docs/LAYER_LIMITATIONS.md)

Measured replay requires authorized access to raw ENVI data, reference scans, corrected metadata and archived run products. The source-review candidate does not distribute these private inputs.

## Research team

**Mikhail N. Zhizhin**¹, **Andrei V. Kurbatov**², **Mabel Ince**³, **Hayley Beaudoin**², **Curtis D. Labombard**⁴, **Geoffrey Hargreaves**⁴, **Richard Nunn**⁴.

¹ Colorado School of Mines · ² University of Maine · ³ Columbia University · ⁴ USGS

Contacts: [Andrei Kurbatov](mailto:akurbatov@maine.edu) · [Mikhail Zhizhin](mailto:mzhizhin@mines.edu).

### Citation

Kurbatov, A. V., Breton, D. J., Hargreaves, G., LaBombard, C., Nunn, R., Rumsey, R., and Zhizhin, M. (2025). *IceSpec: An ice-core hyperspectral imaging framework.* Past Global Changes Magazine, 33(2), 50–51. [https://doi.org/10.22498/pages.33.2.50](https://doi.org/10.22498/pages.33.2.50).

[University of Maine Climate Change Institute publication page](https://climatechange.umaine.edu/2025/10/29/icespec-an-ice-core-hyperspectral-imaging-framework-pages-magazine-2025-kurbatov-a-v-breton-d-j-hargreaves-g-labombard-c-nunn-r-rumsey-r-and-zhizhin-m/).

### Acknowledgments

NSF Center for Oldest Ice Exploration (COLDEX), NSF Science and Technology Center Program and Office of Polar Programs, award OPP 2019719.



## Release status

RC4 r7.1 source release under the repository’s GPL-3.0 license. The scientific figures are included with redistribution approval. Raw cubes, private metadata, calibration files and archived run products are not distributed. See [release checklist](docs/GITHUB_RELEASE_CHECKLIST.md) for remaining scientific validation limits.
