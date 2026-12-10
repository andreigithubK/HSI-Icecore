# HSI-Icecore: From scan to stratigraphy

**Hyperspectral imaging for non-destructive characterization of ice cores**

HSI-Icecore maps the internal structure of ice cores using hyperspectral imagery. It measures bubble abundance, size, shape and orientation, the spectral properties of bubbles and surrounding ice, and the depth and inclination of internal layers. These measurements complement visual logging and help select intervals for microscopy, micro-computed tomography, chemical, isotopic and gas analyses.

The open-source Python software is portable and designed for application to multiple ice cores. Acquisition metadata, hyperspectral images and reference measurements define the geometry and calibration of each core. The workflow produces images, spectra and quantitative profiles on a common depth axis.

The application presented here is the ALHIC-2501 ice core from Allan Hills, Antarctica, studied within the Center for Oldest Ice Exploration (COLDEX) research program.

**[Explore the interactive ALHIC-2501 results](viewer/ALHIC-2501_RC4_public.html)** — download the HTML file and open it in a browser.

## Instrument and acquisition

<table>
<tr><td width="50%"><img src="docs/images/icespec_scanner.jpg" alt="IceSpec scanner" width="100%"/></td><td width="50%"><img src="docs/images/dark_field_geometry.png" alt="Top and bottom oblique illumination geometry" width="100%"/></td></tr>
<tr><td>IceSpec push-broom scanning system</td><td>Oblique dark-field illumination</td></tr>
</table>

The Specim FX10e camera records 224 spectral bands from approximately 432 to 1004 nm. The nominal sampling across the core is 100 µm per pixel. Oblique illumination from above and below the ice reveals bubbles, interfaces and internal structure through scattered light. The quantitative analysis uses scans acquired with both light sources operating. Each scan includes reference panels, and a separate dark-reference recording measures the camera signal in the absence of light.

## Processing workflow

**Metadata review → reference-panel measurements → noise assessment and radiometric calibration → bubble analysis → background and spectra → layer detection → depth profiles and visualization.**

### 1. Metadata review and depth registration

Check scan identifiers, illumination, exposure time, frame rate, physical depth markers and the boundaries of the ice in each image. Review missing or inconsistent records and select the acquisitions suitable for analysis.

Map image rows to physical depth using the measured positions of the section's top and bottom markers. The region of interest (ROI) may occupy only part of that interval. Its depth limits and sampling along the core are calculated from its position in the original image.

<img src="docs/images/core_roi.png" alt="Reference targets and core-only region of interest" width="400" />

*Reference panels and the region of interest containing the ice.*

### 2. Reference-panel measurements and radiometric consistency

Locate the white (100%), grey (50%) and dark-grey (25%) reflectance reference panels. Subtract the camera dark signal and measure the response of each panel at every wavelength.

Compare acquisitions made with the same illumination, exposure and frame rate. Differences in panel response reveal changes in illumination or instrument response. Acquisitions with different illumination conditions are grouped for separate calibration.

![Measured reference panel registration](docs/images/r72_reference_registration.png)

*Reference-panel measurements in repeated scans.*

![Measured white panel response relative to a reference acquisition](docs/images/r72_panel_response.png)

*Ten scans have similar white-panel responses. Another scan, made with the same recorded settings, has only about 31% of the reference signal.*

### 3. Noise assessment and radiometric calibration

Evaluate the camera response and noise as functions of wavelength. The reference measurements are assessed using a minimum signal-to-noise ratio of 20, a minimum relative throughput of 15% and a maximum white-panel saturation of 0.1%.

For each group of acquisitions, use a reference scan to calculate wavelength-dependent calibration coefficients. Panel measurements transfer the calibration to individual scans. This yields relative optical intensity values corrected for the camera dark signal, exposure and spectral response.

Bubble detection uses 24 bands selected from 550–900 nm. Layer detection uses spectral bands between 600 and 750 nm. Details of wavelength selection and calibration quality checks are described in the [calibration guide](docs/STANDALONE_CALIBRATION.md).

![Measured white reference and dark-reference diagnostics](docs/images/r72_noise_spectrum.png)

*Reference signal, noise and signal-to-noise ratio as functions of wavelength (section 332).* 

### 4. Bubble detection and geometry

Identify bubbles as local intensity peaks above fluctuations in the surrounding ice. Separate neighboring features by segmentation and measure their projected outlines. Exclude saturated and unusable image regions.

Bubble density is calculated as the number of detected bubbles per unit area of ice where image quality permits reliable detection. The other measurements include projected bubble area fraction, equivalent diameter, elongation, orientation angle and orientation strength. The volume of a sphere with the measured equivalent diameter provides an estimate of the contribution of bubble size.

![Bubble detection and area used for measurements](docs/images/r72_bubble_support.png)

*Section 332: image of the ice, saturation mask, detected bubbles and the area used for density measurements.*

### 5. Background ice and spectral measurements

Measure the spectra of bubbles and surrounding ice separately in 5 mm depth intervals. Calculate their intensity summaries in the visible (430–700 nm), red (600–750 nm) and near-infrared (850–960 nm) ranges, as well as their spectral contrast. A relative optical index compares the background and bubble responses between 550 and 700 nm.

Reconstruct an image of the surrounding ice by filling the areas occupied by detected bubbles using the Telea inpainting method. Contrast enhancement of this image reveals fine structures that may be obscured by bubbles. Spectral measurements are calculated from the original calibrated image.

![Measured spectra of bubble pixels and surrounding ice](docs/images/r72_bubble_background_spectrum.png)

*Section 332: relative optical spectra of bubbles and surrounding ice.*

### 6. Detection of internal layers

Identify coherent inclined bright and dark structures in the calibrated imagery. Each layer candidate is characterized by its depth, inclination, contrast type (bright or dark), and detection score. The positions of the candidates are displayed on the images for visual interpretation and selection of intervals for stratigraphic studies.

![Depth and inclination of candidate layers](docs/images/r72_layer_candidates.png)

*Depth and inclination of detected layer candidates. Colors distinguish the acquisition conditions described below.*

### 7. Depth profiles and visualization

Calculate bubble statistics in 10 mm windows at 5 mm intervals along the core. Measurements require at least half of the window area to be usable for bubble detection. Exclude the first and last 25 mm of each section from these statistics. Optical measurements are calculated in 5 mm bins.

Align bubble statistics, spectral measurements, images of the original and bubble-removed ice, and detected layers on a common physical depth axis. The interactive viewer provides full-core profiles, local images and spectra, layer overlays, and median and median absolute deviation summaries. Gaps between acquisitions remain visible.

![Measured profiles for section 332](docs/images/r72_section332_profiles.png)

*Section 332: physical and optical profiles aligned with depth.*

## Application to ALHIC-2501

The analysis includes 253 acquisitions, spanning 229.64 m of analyzed ice within the 326.8 m core depth range.

| Processed acquisitions | Valid bubble-statistics windows | Layer candidates |
| ---: | ---: | ---: |
| 253 | 34,408 of 46,316 | 2,669 |

[![Measured physical profiles along ALHIC-2501](docs/images/r72_well_physical_profiles.png)](docs/images/r72_well_physical_profiles.png)

*Bubble measurements along the core. Nominal illumination is 50% from above and 100% from below. Blue: exposure setting 1, 30 frames/s; green: exposure setting 1, 46.29 frames/s; pink: exposure setting 2, 30 frames/s; orange: reduced measured illumination. Exposure values are instrument settings.*

## Getting started

HSI-Icecore runs on Linux and Windows Subsystem for Linux (WSL). To analyze an ice core, provide its original ENVI hyperspectral scans, camera dark references and acquisition metadata.

- [Installation and complete processing workflow](docs/QUICKSTART_R72.md)
- [Input data and metadata](docs/DATA_FORMATS.md) · [Adapting to another core](docs/MULTI_WELL.md)
- [Scientific methods](docs/SCIENTIFIC_METHODS.md) · [Calibration](docs/STANDALONE_CALIBRATION.md) · [Layer limitations](docs/LAYER_LIMITATIONS.md)
- [Interactive viewer guide](docs/RMCA_VIEWER_GUIDE.md) · [Executable examples](examples/README.md)

The source code is distributed under the GPL-3.0 license.

## Research team

**Mikhail N. Zhizhin**¹, **Andrei V. Kurbatov**², **Mabel Ince**³, **Hayley Beaudoin**², **Curtis D. Labombard**⁴, **Geoffrey Hargreaves**⁴, **Richard Nunn**⁴.

¹ Colorado School of Mines · ² University of Maine · ³ Columbia University · ⁴ USGS

Contacts: [Andrei Kurbatov](mailto:akurbatov@maine.edu) · [Mikhail Zhizhin](mailto:mzhizhin@mines.edu).

### Citation

Kurbatov, A. V., Breton, D. J., Hargreaves, G., LaBombard, C., Nunn, R., Rumsey, R., and Zhizhin, M. (2025). *IceSpec: An ice-core hyperspectral imaging framework.* Past Global Changes Magazine, 33(2), 50–51. [https://doi.org/10.22498/pages.33.2.50](https://doi.org/10.22498/pages.33.2.50).

[University of Maine Climate Change Institute publication page](https://climatechange.umaine.edu/2025/10/29/icespec-an-ice-core-hyperspectral-imaging-framework-pages-magazine-2025-kurbatov-a-v-breton-d-j-hargreaves-g-labombard-c-nunn-r-rumsey-r-and-zhizhin-m/).

### Acknowledgments

NSF Center for Oldest Ice Exploration (COLDEX), NSF Science and Technology Center Program and Office of Polar Programs, award OPP 2019719.
