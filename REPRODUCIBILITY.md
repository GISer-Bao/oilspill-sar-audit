# Result provenance

This file maps the released results to their authoritative derived tables and generators. `python tools/check_numbers.py` re-derives the numeric values from the shipped CSV/JSON (Tier A) and checks report tokens, the 10 figure files, and the path/layout contracts (Tier B).

| Topic | Key values | Authoritative files | Generator |
|---|---|---|---|
| Scenes & annotations | 1,063 products / 409 overpasses; 5,515 records = 3,225 oil + 2,290 oil-free; 412 straddling (284 oil-object + 128 oil-free); 3,527 evaluation blocks / 2,941 objects | `results/tables/pangaea_scenes.csv`, `data/refs/pangaea_980773_meta.tsv` | `src/pick_scenes.py`, `src/block_wind_census.py` |
| Revisit pairs | 535 pairs (465 scenes, 56 components, max degree 17, mean 2.30); DEFF 4.6692, n_eff 114.6 vs 199 (0.58×); 929 required, 232 scene-disjoint ceiling, factor of 1.7 short; 284 worst-corner pairs, 18.1 pp at 80% power | `results/tables/revisit_pairs_dw0.csv`, `results/tables/g1b_interval_criterion.csv`, `results/reports/g1b_effective_n.txt` | `src/g1b_effective_n.py`, `src/find_revisit_pairs.py`, `src/g1b_interval_criterion.py` |
| Band capacity | 3,650 blocks (1,365 oil / 2,285 oil-free); oil 408 / 943 / 12 / 2 / 0 across bands; 14 oil and 82 oil-free ≥ 8 m s⁻¹; 99.0% of oil < 8 | `results/tables/block_wind.csv`, `results/reports/block_wind_census.txt` | `src/block_wind_census.py` |
| Detectability | 154 oil / 62,552 oil-free patches; Δμ = 2.035 dB, F1_max = 0.636; A_upper = 0.1764 × (a_c − a_o); 2s(F1) = 0.0545 / 0.0359; required a_c − a_o = 0.20–0.31 dB/(m s⁻¹) | `results/tables/patch_index/*.csv`, `results/tables/detectability_probe.csv` | `src/detectability_probe.py` |
| Cross-region (Cantarell) | 385 polygons / 24 images / 22 grid cells; band medians −4.405 / −4.247 / −2.713 dB; 24-image OLS +0.2718 ± 0.0472; split OLS +0.3499 ± 0.0629 (n = 19) / +0.2915 ± 0.4227 (n = 5) | `data/refs/Oil_Stats_manual_windows_16bits_800x600.csv`, `results/tables/cantarell_polys.csv`, `results/tables/cantarell_image_points.csv` | `src/cantarell_band_census.py`, `src/export_cantarell_points.py` |
| Scene contrasts | 0.41 / 4.13 / 17.03 m s⁻¹; n_oil = 27 / 4 / 0; Δσ⁰(p10) = +0.90 / −4.24 / undefined dB | `results/tables/panel_contrast.json`, `results/tables/patch_index/` | `src/panel_contrast.py --scenes 207B AC3C 015491` |

**Pair-screen parameters.** Wind + centre-distance only: `|Δw| × 0.66 ≥ 3 m s⁻¹` and centre distance ≤ 60 km; 0.66 is the median of four measured frame-to-grid ratios (0.40–0.93).

**Figures** (`results/figures/fig1..5.png`, `.pdf`): `fig1`–`fig4` from `src/make_figures_1.43.py` + `src/make_figures_1.4.py` (PNG regeneration byte-identical; PDFs differ only in `CreationDate`); `fig5` from `src/make_fig_imagery_1.32.py` + `src/make_fig_imagery_1.8.py`, requiring unshipped SAFE `preview/quick-look.png` and `preview/map-overlay.kml` (`data/README.md`).
