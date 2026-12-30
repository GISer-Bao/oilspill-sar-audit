# data/

Data contract for **Release 1.90**. Every number is recomputable from the shipped tables; no imagery is needed.

## Shipped

| Path | Content | Used for |
|---|---|---|
| `refs/pangaea_980773_meta.tsv` | 5,515 metadata records (3,225 oil objects, 2,290 oil-free blocks) | block wind census, Fig.5 oil boxes |
| `refs/pangaea_980773_README.pdf` | dataset README | licence and field definitions |
| `refs/Oil_Stats_manual_windows_16bits_800x600.csv` | Cantarell 67-column feature table (385 rows) | §IV band census, 24 image-level regression points |
| `results/tables/mpsr_report_wind.csv` | 2,715 NOAA MPSR reports with 0.05° cell, ERA5 wind, sensor group, analyst wind | §IV third corpus |
| `results/tables/mpsr_band_census.csv` | 15 rows (3 sensor groups × 5 bands) | §IV band counts and shares |
| `results/reports/mpsr_wind_census.txt` | human-readable MPSR census | §IV numbers and stated limits |

Units: *block* = one 640×640 annotated tile, *object* = one bounded slick, *patch* = 6.4 km nominal ground-range cell. 412 records list two products (284 oil-object, 128 oil-free) because tiles straddle frames; excluding them leaves 3,527 evaluation blocks (1,365 oil, 2,162 oil-free) and 2,941 objects. The wind census covers 3,650 blocks, including 123 cross-frame oil-free blocks.

## Not shipped

| Data | Size | How to obtain |
|---|---|---|
| Sentinel-1 IW GRD (VV+VH), 1,063 products / 409 overpasses | ~1.9 TB | Copernicus Data Space Ecosystem, by product name in `results/tables/pangaea_scenes.csv`; `src/grd_fetch.py` resumes. Only VH is used |
| Cantarell release | 429 MB | Zenodo doi:10.5281/zenodo.22728926 (v0.2.1); only its 67-column table is needed, shipped in `refs/` |
| ERA5 10 m wind | — | Copernicus CDS / Open-Meteo (Hersbach et al. 2020); 0.25° grid at block centres; values materialised in `results/tables/block_wind.csv` |
| NOAA MPSR per-report zips, 2018-03 to 2026-12 (2,738 stems, 2,720 parseable zips) | hundreds of MB | NOAA OSPO `products/ocean/marinepollution/archive/`; 18 stems have only `.txt`/`.jpg`. Place as `<year>/` under `data/noaa_mpsr_oil_spill_reports/reports/`, run `src/mpsr_global_wind_census.py --dry-run`, then a full run to rebuild the three MPSR outputs |

## Minimum imagery

Recalculation needs no imagery. Re-running tiling/calibration (`src/grd_to_patches.py`) needs the 16 products named in `results/tables/patch_index/` (13 overpasses; 154 oil and 62,552 oil-free patches, not wind-stratified). Fig.5 was rendered from each SAFE's `preview/quick-look.png` (uncalibrated amplitude, independently stretched, not cross-comparable) and `preview/map-overlay.kml`. Those products are not distributed, but the panel statistics are (`results/tables/panel_contrast.json`). The three scenes are

1. `20191015T035216_20191015T035241_029464_035A19_207B` — 0.41 m s⁻¹, n_oil = 27, Δσ⁰ = +0.90 dB
2. `20190104T155638_20190104T155703_025330_02CD9D_AC3C` — 4.13 m s⁻¹, n_oil = 4, Δσ⁰ = −4.24 dB
3. `20190324T035850_20190324T035915_015491_01D05D_576D` — 17.03 m s⁻¹, n_oil = 0, Δσ⁰ = undefined

All five figures ship in `results/figures/` as final renders; the data behind them is recomputable from `results/tables/`.

## MPSR grid convention

`mpsr_report_wind.csv` carries 0.05° sampling cells (`cell_lat`, `cell_lon`); the census reports **25 locations** on that grid (top two hold 27/54 = 50%). The **21 locations** in §IV are the same 54 Sentinel-1 reports above 8 m s⁻¹ rounded to the 0.25° ERA5 grid. Both are right; check which grid a recomputation uses.

## Open-Meteo cache

The 62 response JSONs (136.6 MB) are not distributed: all numbers are recomputed from `results/tables/block_wind.csv`. `python src/block_wind_census.py --manifest <path>` writes that deterministic 62-chunk request list (cells, dates, response SHA1 tags); re-fetching needs network, offline recomputation does not.

## Licences

PANGAEA 980773 CC-BY-4.0; Cantarell per its Zenodo record; this repository MIT (code) and CC-BY-4.0 (text, figures).
