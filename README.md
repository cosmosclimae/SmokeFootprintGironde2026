# Beyond the fire perimeter — smoke, heat and outdoor activity during the July 2026 Gironde–Landes wildfires

[![DOI](https://img.shields.io/badge/data-Zenodo%20⟨DOI⟩-blue)](https://doi.org/10.5281/zenodo.22018689⟩)
[![License: MIT](https://img.shields.io/badge/code-MIT-green)](LICENSE)
[![License: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-lightgrey)](https://creativecommons.org/licenses/by/4.0/)

Reproducible pipeline and manuscript for:

> **⟨Authors⟩ (2026).** *Beyond the fire perimeter: how transported wildfire smoke constrains outdoor physical activity far beyond the burned area (Gironde–Landes, July 2026).* Submitted to *Air Quality, Atmosphere & Health*.
> Data snapshot: Zenodo **⟨DOI⟩**.

This repository quantifies how far, and how, the July 2026 Saumos + Biscarrosse wildfires constrained outdoor activity through **transported smoke** rather than fire itself. It combines **ERA5-Land** (wet-bulb globe temperature, WBGT) with **CAMS** regional PM₂.₅ at hourly resolution over 25–31 July 2026, gates exceedances to the modelled fire plume, benchmarks the gridded field against **Atmo** surface monitors, and adds an independent **TROPOMI** UV-Aerosol-Index plume check.

Headline result: the activity-relevant smoke footprint (EEA *Poor*, hourly PM₂.₅ > 50 µg m⁻³) reaches ≈ **×149** the burned area (≈ ×139 on the EU 2030 daily limit; ≥ ×121 even against the larger operational fire perimeter) — two orders of magnitude beyond the ~340 km² that burned.

---

## Contents

```
.
├── README.md                     ← this file
├── LICENSE                       ← MIT (code)
├── environment.yml               ← conda environment
├── config.yaml                   ← paths, episode window, thresholds
├── Snakefile                     ← workflow DAG
├── scripts/
│   ├── build_aligned.py          ← ERA5-Land + CAMS → data/interim/aligned.nc
│   ├── delineate_burned_area.py  ← CEMS polygons → 340 km² (dissolve/union, EPSG:3035)
│   ├── compute_relay_cellday.py  ← cell-day heat/smoke relay on the grid
│   ├── validate_matched_aggregation.py  ← station vs grid (matched aggregations, contingency)
│   ├── compute_relay_at_stations.py     ← observed-PM₂.₅ relay at stations (OBS vs CAMS)
│   ├── plot_relay_maps.py        ← categorical relay maps
│   ├── figures.py                ← Figures 1, 3, 4, 5
│   └── plot_tropomi_vs_footprint.py     ← Figure 2 (TROPOMI UVAI + CAMS plume)

---

## Data

The data are **not** stored in Git. They live in the companion Zenodo record:

**Zenodo:** https://doi.org/10.5281/zenodo.22018689

At the top level of the Zenodo record:

| File | What it is |
|------|------------|
| `raw.zip` | All raw inputs (ERA5-Land, CAMS, Atmo, CEMS, TROPOMI) — unzip into `data/raw/` |
| `aligned.nc` | **The key reproducible artifact**: hourly cube (WBGT, PM₂.₅, O₃, fire tracer…) over the domain, 25–31 July 2026 |
| `relay_cellday.nc`, `relay_at_stations.csv`, `validation.csv`, `validation_contingency.csv`, `relay_diurnal.csv` | Intermediate results |
| `fig1_decoupling.png` … `fig5_validation.png` | Final figures |

Download `aligned.nc` (and, if you want the full rebuild, `raw.zip`) into `data/interim/` and `data/raw/` respectively — see [`data/README.md`](data/README.md).

### Original sources (if you rebuild from scratch)

| Dataset | Provider / access | Product identifier |
|---------|-------------------|--------------------|
| ERA5-Land (hourly) | Copernicus CDS | ⟨dataset name + version⟩ |
| CAMS European air quality **analysis** (PM₂.₅, PM₁₀, O₃, wildfire tracer) | Copernicus ADS | ⟨model, cycle, analysis vs forecast⟩ |
| Surface PM₂.₅ (validation) | Atmo Occitanie + Atmo Nouvelle-Aquitaine | validated hourly, background (*fond*) stations |
| Burned area | Copernicus EMS Rapid Mapping | **EMSR899** (Saumos), **EMSR902** (Biscarrosse), layer `observedEventA`, acquisition ⟨date⟩ |
| TROPOMI UV Aerosol Index | Copernicus Sentinel-5P / Data Space Ecosystem | AER_AI 340/380 nm, overpass 26 Jul 2026 (~12 UTC) |

## Layout expected by the pipeline


data/
├── raw/         ← inputs (unzip raw.zip here)
│   ├── era5land/    ERA5-Land hourly fields
│   ├── cams/        CAMS analysis PM2.5 / PM10 / O3 / wildfire tracer
│   ├── atmo/        occitanie_pm25_horaire.csv, na_pm25_horaire.csv
│   ├── cems/        EMSR899_*_observedEventA*, EMSR902_*_observedEventA*
│   └── tropomi/     uvai_2026-07-26.tiff (…27, …28, …29)
└── interim/     ← aligned.nc + intermediate results + figures
    ├── aligned.nc
    ├── relay_cellday.nc
    ├── relay_at_stations.csv
    ├── validation.csv
    ├── validation_contingency.csv
    ├── relay_diurnal.csv
    └── fig1_decoupling.png … fig5_validation.png

---

## Environment

```bash
# create and activate the environment
conda env create -f environment.yml
conda activate climae-feu

# Snakemake is included in the environment; if you instead run it via pipx,
# the GeoTIFF reader falls back to rasterio/PIL, but tifffile is recommended:
#   pipx inject snakemake tifffile
```

Tested on Linux / WSL2 (Ubuntu 24), Python 3.11.

---

## Reproduce

There are **two entry points**. Both use the same `config.yaml`.

### Path A — short (recommended): start from `aligned.nc`

No need to download the multi-GB raw inputs. Put `aligned.nc` (and the light CSVs, if you want to skip recomputation) in `data/interim/`, then:

```bash
# regenerate the intermediate results from aligned.nc
snakemake -c1 relay_cellday validate_matched relay_at_stations

# regenerate the figures
snakemake -c1 figures          # Figures 1, 3, 4, 5
snakemake -c1 tropomi          # Figure 2 (needs data/raw/tropomi/uvai_2026-07-26.tiff)
```

This reproduces every number and figure in the paper from the aligned cube.

### Path B — full: rebuild everything from raw inputs

```bash
# 1. unzip raw.zip into data/raw/  (see data/README.md)
# 2. build the aligned cube, then run the whole DAG
snakemake -c1 build_aligned
snakemake -c1                   # runs the complete workflow to all targets
```

`snakemake -c1 --dag | dot -Tpng > dag.png` renders the dependency graph.

---

## Pipeline overview

| Rule | Output | What it does |
|------|--------|--------------|
| `build_aligned` | `data/interim/aligned.nc` | Regrids/aligns ERA5-Land + CAMS to a common hourly grid; computes WBGT (Stull 2011 wet-bulb + Hajizadeh 2017 globe) |
| `delineate_burned_area` | 340 km² (`config`) | Dissolves/​unions CEMS `observedEventA` polygons (EPSG:3035) → burned-area denominator |
| `relay_cellday` | `relay_cellday.nc` | Per cell × calendar day: heat-only / smoke-only / same-day relay, longest window free of either constraint |
| `validate_matched` | `validation.csv`, `validation_contingency.csv` | Station vs co-located grid on matched aggregations (daily, NowCast, hourly); peak ratios; POD/FAR/CSI |
| `relay_at_stations` | `relay_at_stations.csv` | Same-day relay recomputed at stations from **observed** PM₂.₅ vs CAMS |
| `figures` | `fig1,3,4,5*.png` | Spatial footprint, diurnal structure, categorical relay maps, station comparison |
| `tropomi` | `fig2_tropomi.png` | TROPOMI UVAI + CAMS fire-tracer plume overlay (independent plume check) |

### Key methods

- **WBGT**: Stull (2011) wet-bulb + Hajizadeh et al. (2017) globe temperature (CosmosClimae standard).
- **Plume gating**: exceedances retained only where the CAMS wildfire tracer ≥ 2 µg m⁻³ (`pmwf_conc`), separating the fire plume from regional background / mineral dust.
- **Thresholds**: EEA hourly EAQI (Moderate > 15, Poor > 50, Very Poor > 90), EU 2030 daily limit (25, calendar-day), WHO 24 h (15), U.S. EPA NowCast (35.5 / 55.5 / 125.5).
- **Amplification** *A* = footprint area / burned area, reported against **340 km²** (CEMS scar) with **420 km²** (operational perimeter) as a conservative lower bound.
- **Relay** = heat and smoke on the same calendar day at *distinct* hours (grid `both`-same-hour ≈ 0); recomputed at stations where observed peaks are higher.
- **Independent check**: TROPOMI Sentinel-5P UV Aerosol Index (altitude-weighted column) vs the modelled surface plume — qualitative, trajectory-level.


## Licenses

- **Code**: MIT (see [LICENSE](LICENSE)).
- **Data & figures**: CC BY 4.0.
- Derived products contain **modified Copernicus Atmosphere Monitoring Service (CAMS)**, **Copernicus Climate Change Service (ERA5-Land)**, **Copernicus EMS** and **Copernicus Sentinel-5P** information (2026), and validated observations from **Atmo Occitanie** and **Atmo Nouvelle-Aquitaine**. Neither the European Commission nor ECMWF is responsible for any use of this information.

## Acknowledgements

Produced by **CosmosClimae** (climae.io). Thanks to the Copernicus services (CDS, ADS, EMS, Data Space Ecosystem) and the regional Atmo networks for open data.
