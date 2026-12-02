# SmokeFootprintGironde2026

Analysis code for the manuscript:

> Defrance, D. *How far does wildfire smoke reach? PM2.5 exceedance footprint versus burned area in the July 2026 Gironde–Landes fires.* Under revision in *Air Quality, Atmosphere & Health*.

The pipeline compares the area where transported smoke raised PM2.5 above activity-relevant thresholds with the area burned by the Saumos and Biscarrosse fires (south-western France, 25–31 July 2026). It combines the CAMS European air-quality analysis, the CAMS wildfire PM10 tracer (plume gating), ERA5-Land wet-bulb globe temperature (WBGT), CEMS burned-area polygons, Atmo Nouvelle-Aquitaine and Atmo Occitanie monitors, and the Sentinel-5P TROPOMI UV Aerosol Index.

## Archives

- Code: https://doi.org/10.5281/zenodo.24733894 (v1.0.0; later versions are listed on the Zenodo record)
- Input data and intermediate results: https://doi.org/10.5281/zenodo.24733942

## Repository layout

```
Snakefile             workflow (all rules)
config/config.yaml    domain, dates, thresholds, data paths
environment.yml       conda environment
scripts/              one script per rule
```

## Installation

```
conda env create -f environment.yml
conda activate climae-feu
```

## Data

Download `raw.zip` from the data record above and unzip it. It contains `raw/` with the sub-folders `era5land/`, `cams/`, `cems/`, `atmo/` and `tropomi/`. Set `paths.raw` in `config/config.yaml` to that `raw/` folder; intermediate results are written next to it in `interim/`.

The download rules (`download_era5land`, `download_cams_analysis`, `download_cams_wildfire`) re-retrieve ERA5-Land and CAMS through `cdsapi` and need a Copernicus CDS/ADS key. CAMS near-real-time analyses are later replaced by reanalyses, so use the archived files to reproduce the published numbers.

## Running

```
snakemake -c1            # whole workflow
snakemake -c1 figures    # one target
```

`scripts/plot_workflow.py` draws the workflow schematic and is run on its own (`python scripts/plot_workflow.py`).

## Main steps and outputs (`interim/`)

| Rule | Script | Output |
|---|---|---|
| compute_wbgt | compute_wbgt.py | hourly WBGT, shade and sun (Stull 2011 wet bulb, Hajizadeh 2017 globe temperature) |
| align_grids | align_grids.py | CAMS and ERA5-Land on a common 0.1° grid (`aligned.nc`) |
| compute_masks | compute_masks.py | hourly hazard masks, including the US EPA NowCast |
| compute_burned_area | compute_burned_area.py | burned area from CEMS EMSR899 and EMSR902 (340.1 km²) |
| amplification_tables | compute_amplification_tables.py | Table 2 and Table S1: ungated and plume-gated amplification factor, coincidence fraction |
| footprint_duration | compute_footprint_duration.py | footprint by exceedance duration; sensitivity to the tracer threshold w0 |
| validate_stations | validate_stations.py | station–grid comparison, contingency scores, ROC |
| validate_matched | validate_matched_aggregation.py | comparison at matched averaging periods (hourly, NowCast, daily) |
| relay_at_stations | compute_relay_at_stations.py | same-day heat and smoke at stations, observed vs CAMS |
| relay_cellday | compute_relay_cellday.py | same-day heat and smoke, cell-day basis |
| compute_relay | compute_relay.py | diurnal profiles |
| tropomi | plot_tropomi_vs_footprint.py | TROPOMI UVAI vs footprint figure |
| figures | figures.py | manuscript figures 1, 3, 4 and 5 |

`compute_footprint.py`, `compute_attribution.py` and `figure_linkedin.py` come from the first version of the analysis and are kept for traceability; they are not used for the revised manuscript.

Footprints are computed on ERA5-Land land cells only. Stations are restricted to PM2.5 and times are UTC.

## Versions

- v1.0.1: land mask harmonised to ERA5-Land in `figures.py` and `compute_relay_cellday.py`; new rule `amplification_tables` (Table 2, Table S1); README rewritten.
- v1.0.0: code accompanying the first revision.

## Licence

MIT (code). Input data remain subject to their providers' terms: Copernicus Climate Change Service (ERA5-Land), Copernicus Atmosphere Monitoring Service (CAMS), Copernicus Emergency Management Service, Copernicus Sentinel-5P data processed by the Copernicus Data Space Ecosystem, Atmo Nouvelle-Aquitaine and Atmo Occitanie.
