# oilspill-sar-audit

Feasibility audit of the Sentinel-1 SAR oil-spill archive PANGAEA 980773: before training a
wind-conditioned detector, can this archive support the comparison it would be tested on?
No detector is trained, no imagery is needed, and every number recomputes from `results/`
(result → file → script: `docs/REPRODUCIBILITY.md`).

## What it measured

| Question | Answer |
|---|---|
| Annotated at what wind? | **99.0% of oil blocks below 8 m s⁻¹**; only 14 oil blocks (82 oil-free) at or above → two usable bands |
| Can 1 dB similarity and a 3 m s⁻¹ wind difference coexist? | 535 qualifying pairs over 465 scenes; DEFF 4.67, n_eff 114.6; 929 pairs needed where 199 would do, 284 at the worst corner |
| Is the two-band contrast detectable? | Δμ 2.035 dB, F1_max 0.636, swing `A_upper = 0.1764 × Δa`, against F1 noise 2 sd(F1) = 0.06–0.20 |
| A second region? | Cantarell, 385 polygons / 24 images: image-level OLS **+0.2718 ± 0.0472 dB/(m s⁻¹)** |
| A three-scene figure? | 0.41 / 4.13 / 17.03 m s⁻¹ → Δσ⁰ +0.90 / −4.24 / undefined dB: the sign flips |
| A third corpus? | NOAA MPSR, 752 Sentinel-1 reports: 54 (7.18%) above 8 m s⁻¹, none above 12 |

## Contents

```
data/refs/        PANGAEA metadata + README, Cantarell feature table
results/figures/  fig1-fig5 (.png + .pdf, 600 dpi)
results/tables/   12 canonical tables + patch_index/ (16 scene files)
results/reports/  2 reports without a CSV counterpart
src/              14 scripts
docs/             REPRODUCIBILITY.md: result → values → files → generator
```

Scripts by job — scenes and wind: `pick_scenes.py`, `find_revisit_pairs.py`, `block_wind_census.py`;
criteria and power: `g1b_interval_criterion.py`, `g1b_effective_n.py`, `detectability_probe.py`;
cross-region and third corpus: `cantarell_band_census.py`, `export_cantarell_points.py`,
`mpsr_global_wind_census.py`; figures and indices: `panel_contrast.py`, `grd_fetch.py`,
`grd_to_patches.py`, `make_patch_index.py`; asset gate: `check_assets.py`.

## Run

```bash
python -m pip install -r requirements.txt
python src/check_assets.py                     # artifacts, 600 dpi figures, no absolute paths
python src/detectability_probe.py --index "results/tables/patch_index/*.csv" --outdir results/_rebuild
python src/g1b_interval_criterion.py --pairs results/tables/revisit_pairs_dw0.csv --outdir results/_rebuild
python src/panel_contrast.py --scenes 207B AC3C 015491      # the three Fig. 5 panels
```

- Builders default to `--outdir results/`; use `results/_rebuild` (git-ignored) to keep shipped
  tables intact. `panel_contrast.py` has no `--outdir` and writes its two files in place.
- Network is needed only by `block_wind_census.py`, `mpsr_global_wind_census.py` and `grd_fetch.py`;
  `g1b_effective_n.py` runs a minute or more, silently.
- Scripts resolve paths from their own location, so they run from any directory. No absolute path is
  stored in the repository.

## Known gaps

- Table III by band: `pairs_feasibility_predicted.csv` is not shipped; the 284.4 total is
  recomputable from `results/tables/g1b_interval_criterion.csv`.
- Fig. 5 pixels: re-rendering needs the 16 SAFE quick-looks and `map-overlay.kml`; panel statistics
  are unaffected. NOAA MPSR raw zips and per-product geolocation grids are likewise not shipped.

## Licence

Code MIT; text and figures CC-BY-4.0; third-party data keep their own licences (`data/README.md`).
Citation metadata: `CITATION.cff`.
