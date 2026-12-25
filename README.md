# oilspill-sar-audit

## Purpose

Data and code released for Hua Li, Bin Zhang, and Ling Wang, *Sea-State Conditioning Cannot Be Tested on a Low-Wind-Label SAR Oil-Spill Archive: Bounds from Labels and Physics* (submitted to **IEEE Geoscience and Remote Sensing Letters**, manuscript v3 1.45; shipped figures match `figures_1.44/`).

The purpose of this directory is to make every number, table, and figure in the letter reproducible from the derived tables shipped here, without downloading the original Sentinel-1 imagery. Only results that support the letter's claims are included; internal exploratory checks and parameter-sweep outputs are excluded. `REPRODUCIBILITY.md` gives the claim-by-claim mapping from the manuscript to its authoritative files and generators.

## Directory structure

71 files, ~24 MB:

```
.
├── README.md                     this file: purpose, layout, use cases, usage
├── REPRODUCIBILITY.md            result → key values → authoritative files → generator
├── CITATION.cff                  citation metadata
├── LICENSE                       MIT (code), CC-BY-4.0 (text and figures)
├── requirements.txt              Python dependencies for re-plotting and table rebuilding
├── .gitignore
├── .github/workflows/audit.yml   runs the gate on every push/PR
├── tools/
│   └── check_numbers.py          standard-library reproducibility gate (Tier A/B)
├── data/
│   ├── README.md                 data contract, download routes, unshipped inputs
│   └── refs/                     3 public input files (PANGAEA metadata + README, Cantarell feature table)
├── src/                          16 analysis and figure scripts
└── results/
    ├── figures/                  fig1–fig5, each as .png and .pdf (10 files, identical to figures_1.44/)
    ├── tables/                   10 canonical CSV/JSON derived tables
    │   └── patch_index/          16 per-scene patch index CSVs
    ├── reports/                  6 canonical human-readable reports quoted by the letter
    └── cache/
        └── om_manifest.json      deterministic Open-Meteo re-fetch list
```

Scripts in `src/` resolve `../data` and `../results` relative to the repository root. Files inside canonical reports and `results/tables/panel_contrast.json` quote paths in the author's workspace layout (`results/<file>.csv`, `data/<file>.csv`); in this repository they map to `results/tables/<file>.csv` and `data/refs/<file>.csv`. All numeric values are identical.

## Use cases

- **Audit the manuscript numbers**: re-derive every quantitative claim of the abstract, §I–§IV, Tables I–II, and Figs. 1–5 directly from the shipped CSV/JSON, offline.
- **Reproduce the figures**: re-plot Figs. 1–4 at IEEE print size (600 dpi, 8 pt type) and verify byte-identical PNGs; re-derive the Fig. 5 panel statistics and the 24 Cantarell regression points.
- **Rebuild derived tables**: regenerate block wind, patch detectability, and pair-graph statistics from the public inputs in `data/refs/`.
- **Integrate into CI**: `audit.yml` runs the same gate on every push/PR and fails on any mismatch.

## How to use

Run all commands from the repository root.

**1) Check every number (no third-party packages required)**

```bash
python tools/check_numbers.py
```

The gate prints `PASS`/`FAIL` per item with its source and exits non-zero on any `FAIL` (68 checks in Tier A/B). `python tools/check_numbers.py --md-table` emits a stable Markdown table; `--json` emits machine-readable output. Tier A recomputes from CSV/JSON without reading reports; Tier B checks canonical report tokens, the 10 shipped figure files (600 dpi / IEEE print width), the absence of local absolute paths and legacy markers, and that only manuscript-result files ship. Manuscript-string checks (Tier C/D) are reported as `N/A` because drafts are not distributed.

**2) Re-plot Figures 1–4**

```bash
python -m pip install -r requirements.txt
python src/make_figures_1.44.py
```

PNG outputs are byte-identical to `results/figures/fig1.png`–`fig4.png`; regenerated PDFs differ only in the embedded `CreationDate` metadata.

**3) Re-derive the 24 Cantarell regression points and Fig. 5 panel contrasts (optional)**

```bash
python src/export_cantarell_points.py
python src/panel_contrast.py --scenes 207B AC3C 015491
```

**4) Rebuild derived tables into an isolated directory (optional)**

```bash
python src/block_wind_census.py --meta data/refs/pangaea_980773_meta.tsv --outdir results/_rebuild --cache-dir results/_rebuild/_om_cache
python src/detectability_probe.py --index "results/tables/patch_index/*.csv" --outdir results/_rebuild
python src/g1b_effective_n.py --pairs results/tables/revisit_pairs_dw0.csv --outdir results/_rebuild
```

`block_wind_census.py` fetches Open-Meteo winds over the network (`results/cache/om_manifest.json` records the deterministic 62-chunk request list); offline re-computation of all other numbers needs no network access.

To re-plot Fig. 5 from the original Sentinel-1 SAFE products, the unshipped `preview/quick-look.png` and `preview/map-overlay.kml` are required; `data/README.md` lists the exact products and download routes.
