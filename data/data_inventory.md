# Input coverage of the 25 public oil-spill sets held

Only one set supplies all three audit inputs: **(C)** object coordinates, **(T)** acquisition time to the hour, **(S)** calibrated σ⁰. A ✓ means supplied by the released set, ✗ absent. Bracketed numbers follow the reference list of the released report.

## Counting rule

The workspace `data/` holds 29 top-level dataset directories; four are not independent public sets, leaving **25**: `sentinel1_grd_safe/` (16-scene SAFE subset), `sentinel1_grd_archives/` (full 1,063-product archive), `mpsr_huntington/` (single-event MPSR subset), `skytruth_cerulean_api_snapshot_2026_12_29/` (third-party API snapshot).

## Coverage

| # | Directory (public set) | C | T | S | Role / reason it cannot run the full three-bound audit |
|---:|---|:-:|:-:|:-:|---|
| 1 | `eastern_mediterranean_oil_slicks_2019` — Yang & Singha [2], [7] | ✓ | ✓ | ✓ | **Audited throughout**; calibrated σ⁰ recovered from the paired Sentinel-1 IW GRD products |
| 2 | `cantarell` — Garcia [8] | ✓ | ✓ | ✗ | Bound 3 signal check (contrast–wind relation); pre-computed window statistics, no recalibrated σ⁰ |
| 3 | `noaa_mpsr_oil_spill_reports` — NOAA MPSR [16] | ✓ | ✓ | ✗ | Bound 2 label check; polygons and hourly times, no imagery or calibration |
| 4 | `krestenitis_oil_spill_detection` — OSDD [9] | ✗ | ✗ | ✗ | JPG patches and masks only, no geo/time metadata |
| 5 | `global_oil_spill_events_2015_2024` — ScienceDB [11] | ✓ | ✗ | ✗ | Event table has 00:00:00 times; no calibrated σ⁰ |
| 6 | `airborne_hyperspectral_spilled_oil_types` | ✗ | ✗ | ✗ | UAV hyperspectral class labels, no SAR σ⁰ or hourly metadata |
| 7 | `black_sea_sentinel1a_oil_spill_dataset` | ✗ | ✗ | ✗ | Rotated PNG tiles and masks, no coordinates or times |
| 8 | `brine_sentinel1_browse_oil_non_oil` | ✗ | ✗ | ✗ | Browse JPEG tiles, uncalibrated |
| 9 | `caroline_bezengi_wreck_oil_leak_rates_2026` | ✓ | ✗ | ✗ | Event-level oiling / drift simulation, not a calibrated SAR tile set |
| 10 | `csiro_sentinel1_sar_oil_non_oil` | ✗ | ✗ | ✗ | 400×400 grayscale JPEG tiles, image-level labels only |
| 11 | `emsa_cleanseanet_detections_feedback_2015_2025` | ✓ | ✗ | ✗ | Detection catalogue + member-state feedback; no per-detection hourly time or σ⁰ |
| 12 | `globalosd_sar_oil_slick_points` | ✓ | ✗ | ✗ | Point coordinates and acquisition dates only, no hourly time or σ⁰ |
| 13 | `gulfoilsar_persian_gulf_2021_2022` | ✓ | ✓ | ✗ | GeoPackage polygons with 82 attributes, no calibrated σ⁰ shipped |
| 14 | `lados_aerial_oil_spill_dataset` | ✗ | ✗ | ✗ | UAV RGB semantic segmentation, non-SAR |
| 15 | `mackenzie_river_oil_spill_cleanup_uav_2022_2024` | ✗ | ✗ | ✗ | UAV orthomosaics / DSM / point clouds, no segmentation labels |
| 16 | `mados_marine_debris_oil_spill` | ✗ | ✗ | ✗ | Sentinel-2 multispectral tiles, sparse pixel labels |
| 17 | `nga_spill_sentinel1_oil_spill` | ✓ | ✗ | ✗ | Georeferenced VV/VH dB tiles and masks, no hourly acquisition timestamps |
| 18 | `noaa_enhanced_oil_spill_catalog_1967_2023` | ✗ | ✗ | ✗ | Text-derived incident spill volumes, no SAR imagery |
| 19 | `norse2015_radar_oil_spill_experiment` | ✓ | ✗ | ✗ | UAVSAR hand-drawn masks and drifter tracks; raw SAR not included |
| 20 | `oil_spill_detection_results_uoh_2025` | ✓ | ✗ | ✗ | Binary detection outputs for seven events, not human labels or σ⁰ |
| 21 | `oil_spill_drone_port_rgb` | ✗ | ✗ | ✗ | UAV RGB segmentation, non-SAR |
| 22 | `oil_spill_segmentation_ramirez_2021` | ✓ | ✗ | ✗ | Sigma0_VV_db GeoTIFF pairs, no hourly time or object coordinates |
| 23 | `qposd_quad_polarization_oil_spill` | ✗ | ✗ | ✗ | UAVSAR T-matrix .mat scenes and RGB masks, no geographic object coordinates |
| 24 | `refined_deep_sar_oil_spill_sos` | ✗ | ✗ | ✗ | Corrected SOS pixel masks, no geo/time metadata |
| 25 | `sentinel1_sar_oil_spill_dataset_2024` | ✗ | ✗ | ✗ | Zenodo Parts I–III GeoTIFF/mask pairs, no coordinates or acquisition times |

Dong et al. [10] is cited from the report only and is not held in `data/`, so it is not counted among the 25.

## MPSR count convention

2,720 = parseable per-report zip packages (2,738 report stems in the 2018-03-06 – 2026-12-23 window; 18 stems have only `.txt`/`.jpg` surrogates and are excluded). 2,715 match an ERA5 hour and appear in `results/tables/mpsr_report_wind.csv`; the full report table is not distributed. The 54 Sentinel-1 reports above 8 m s⁻¹ fall on **21 unique 0.25° ERA5 cells** (the §IV convention) and **25 unique 0.05° sampling cells** (the census convention); the top two 0.05° cells hold 27/54 = 50%.
