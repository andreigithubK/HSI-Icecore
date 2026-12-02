# Data and provenance contract

## Inputs

- ENVI header and binary capture, plus matching DARKREF header and binary in capture/ for each measured acquisition. Native sensor clipping is DN 4095. Wavelength vector and channel order must match the frozen calibration.
- Operational metadata CSV: DataID (unique), CoreID, CoreDir, Tube_Section, DirName, TopLight, BottomLight, Exposure, FrameRate, PxDimensions and audited ROI depth endpoints; see original v13 plan and calibration validation.
- ROI uses zero-based half-open rows/columns. Only top+bottom acquisitions are eligible. The plan contains 309 geometry-passing selected acquisitions; full-well science status contains 277 provisional passes, 22 frozen reused, 10 holds.
- Frozen v13 archive: context.json, chosen.csv, panel coefficients, shared contracts and quality arrays, per-scan science products, review CSV files, reprocessing manifest. SHA-256 protects the exact original artifacts. Do not supply substitutes.

## Output tables

- Native physics profile CSV: depth_center_m is the regression key; 5 mm step, 10 mm window; other native fields include bubble counts, physical size, shape, orientation and spectral summaries. Keep numeric units in field names.
- v13 review: fullwell_bubble_primary.csv, fullwell_status.csv, optical profiles, tilted-layer candidates and partition_manifest.csv. A HOLD or EDGE_EXCLUDED is not a zero measurement.
- v15 routing: routed_profile.csv, routed_objects.csv.gz, seam_matches.csv, native_routes.npz, measured_crop.png and complete.json. Recovery preserves originally valid windows and reports provisional new support; unsupported windows remain missing.
- Viewer: self-contained HTML with archived-HDR checksum verification before embedding resized JPEGs. Embedded images are display products, not calibrated science arrays. The parameter dictionary in the viewer template documents plotted track definitions.

## Principal quantities

| Parameter | Meaning |
|---|---|
| Depth (m) | Registered well-depth coordinate, derived from corrected ROI mapping |
| Bubble density (cm^-2) | Valid bubble center count divided by measured usable projected area |
| Projected bubble fraction | Bubble-covered fraction of eligible projected support; v15 uses reconciled mask mosaic |
| Equivalent diameter (mm) | Diameter derived from measured projected bubble area |
| Elongation | Ratio of fitted object axes |
| Orientation strength | Concentration of accepted object orientations |
| Volume proxy (mm^3/cm^2) | Geometry-derived proxy, not measured porosity; requires complete support |
| Median ± MAD | Depth-bin median and median absolute deviation, not confidence interval |
| Optical response and ratios | Relative calibrated camera response, not absolute transmissivity |
| Layer score | Candidate strength for diagnostic filtering; not verified geological layer identity |

The original viewer template remains the authoritative detailed parameter dictionary. Raw ENVI, study metadata and calibration data are private inputs until redistribution is authorized.
