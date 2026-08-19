# =====================================================================
# Pipeline WBGT × fumée — épisode Gironde/Landes juillet 2026
# Brique 1/5 : RÉCUPÉRATION DES DONNÉES
# (2: WBGT | 3: régrillage+masques | 4: empreinte+A | 5: L(x,t)+figures)
#
# Lancer depuis la racine du projet :
#   snakemake -c1            # tout
#   snakemake -c1 download_cams_analysis   # une règle
# =====================================================================

from pathlib import Path

configfile: "config/config.yaml"

RAW    = config["paths"]["raw"]
MONTHS = list(config["months"].keys())

# interim = frère de raw (ex. .../data/raw -> .../data/interim),
# sauf si tu définis paths: interim dans le config.
INTERIM = config["paths"].get("interim", str(Path(RAW).parent / "interim"))


rule all:
    input:
        expand(f"{RAW}/era5land/era5land_{{ym}}.nc", ym=MONTHS),
        f"{RAW}/cams/cams_analysis.nc",
        f"{RAW}/cams/cams_pm10_wildfire.nc",
        f"{INTERIM}/wbgt_hourly.nc",
        f"{INTERIM}/aligned.nc",
        f"{INTERIM}/masks.nc",
        f"{INTERIM}/footprint_A.csv",
        f"{INTERIM}/footprint.nc",
        f"{INTERIM}/relay_diurnal.csv",
        f"{INTERIM}/attribution.csv",
        f"{INTERIM}/attribution.nc",
        f"{INTERIM}/fig1_decoupling.png",
        f"{INTERIM}/fig3_diurnal.png",
        f"{INTERIM}/fig4_Lmap.png",
        f"{INTERIM}/fig5_validation.png",
        f"{INTERIM}/validation.csv",
        f"{INTERIM}/validation_scatter.png",
        f"{INTERIM}/burned_area.csv",
        f"{INTERIM}/validation_contingency.csv",
        f"{INTERIM}/roc_calibration.csv",
        f"{INTERIM}/roc_curve.png",
        f"{INTERIM}/relay_cellday.nc",
        f"{INTERIM}/relay_cellday_summary.csv",
        f"{INTERIM}/validation_matched.csv",
        f"{INTERIM}/relay_at_stations.csv",
        f"{INTERIM}/fig2_tropomi.png",


# --- ERA5-Land-T (CDS) : entrées WBGT, par mois --------------------------
rule download_era5land:
    output:
        f"{RAW}/era5land/era5land_{{ym}}.nc"
    params:
        dataset   = config["era5land"]["dataset"],
        variables = config["era5land"]["variables"],
        area      = config["area"],
        month_cfg = lambda wc: config["months"][wc.ym],
        url = config["urls"]["cds"],
    retries: 2
    script:
        "scripts/download_era5land.py"


# --- CAMS analyse (ADS) : O3, PM2.5, PM10 total (assimilé) ---------------
rule download_cams_analysis:
    output:
        f"{RAW}/cams/cams_analysis.nc"
    params:
        dataset   = config["cams"]["dataset"],
        model     = config["cams"]["model"],
        variables = config["cams"]["analysis_variables"],
        area      = config["area"],
        start     = config["start_date"],
        end       = config["end_date"],
        url = config["urls"]["ads"],
    retries: 2
    script:
        "scripts/download_cams_analysis.py"


# --- CAMS forecast (ADS) : pm10_wildfires (plausibilité feu) -------------
rule download_cams_wildfire:
    output:
        f"{RAW}/cams/cams_pm10_wildfire.nc"
    params:
        dataset  = config["cams"]["dataset"],
        model    = config["cams"]["model"],
        variable = config["cams"]["wildfire_variable"],
        area     = config["area"],
        start    = config["start_date"],
        end      = config["end_date"],
        url = config["urls"]["ads"],
    retries: 2
    script:
        "scripts/download_cams_wildfire.py"


# --- Brique 2 : WBGT horaire (ombre & soleil) ---------------------------
rule compute_wbgt:
    input:  expand(f"{RAW}/era5land/era5land_{{ym}}.nc", ym=MONTHS)
    output: f"{INTERIM}/wbgt_hourly.nc"
    script: "scripts/compute_wbgt.py"   # Stull 2011 + Hajizadeh 2017

# --- Brique 3 : ALignement et pollution

rule align_grids:
    input:
        wbgt = f"{INTERIM}/wbgt_hourly.nc",
        cams = [f"{RAW}/cams/cams_analysis.nc", f"{RAW}/cams/cams_pm10_wildfire.nc"],
    output: f"{INTERIM}/aligned.nc"
    script: "scripts/align_grids.py"

# --- Brique 4 : Mask

rule compute_masks:
    input:  f"{INTERIM}/aligned.nc"
    output: f"{INTERIM}/masks.nc"
    script: "scripts/compute_masks.py"

rule compute_footprint:
    input:  f"{INTERIM}/masks.nc"
    output:
        csv = f"{INTERIM}/footprint_A.csv",
        nc  = f"{INTERIM}/footprint.nc",
    params:
        burned_km2 = config["burned_km2"],
        start = config["smoke_window"]["start"],
        end   = config["smoke_window"]["end"],
    script: "scripts/compute_footprint.py"

rule compute_relay:
    input:  f"{INTERIM}/masks.nc"
    output: csv = f"{INTERIM}/relay_diurnal.csv"
    params:
        start = config["smoke_window"]["start"],
        end   = config["smoke_window"]["end"],
    script: "scripts/compute_relay.py"

rule compute_attribution:
    input:
        aligned = f"{INTERIM}/aligned.nc",
        masks   = f"{INTERIM}/masks.nc",
    output:
        csv = f"{INTERIM}/attribution.csv",
        nc  = f"{INTERIM}/attribution.nc",
    params:
        start = config["smoke_window"]["start"],
        end   = config["smoke_window"]["end"],
        plume_thr = 2.0,
        burned_km2 = config["burned_km2"],
    script: "scripts/compute_attribution.py"

rule figures:
    input:
        masks       = f"{INTERIM}/masks.nc",
        aligned     = f"{INTERIM}/aligned.nc",          # <-- AJOUT (EEA horaire + gating)
        relay_csv   = f"{INTERIM}/relay_diurnal.csv",
        validation  = f"{INTERIM}/validation.csv",
        contingency = f"{INTERIM}/validation_contingency.csv",
        relay_stations = f"{INTERIM}/relay_at_stations.csv",   # <-- AJOUT (Fig 4c)
        burned_poly = [
            f"{RAW}/cems/EMSR899_AOI01_GRA_MONIT01_observedEventA_v2.shp",
            f"{RAW}/cems/EMSR902_AOI01_GRA_PRODUCT_observedEventA_v1.shp",
        ],
    params:
        start = config["smoke_window"]["start"],
        end   = config["smoke_window"]["end"],
        burned_km2 = config["burned_km2"],
    output:
        fig1 = f"{INTERIM}/fig1_decoupling.png",   # Fig 1 (spatial)
        fig2 = f"{INTERIM}/fig3_diurnal.png",      # Fig 3 (diurnal)
        fig3 = f"{INTERIM}/fig4_relaymap.png",     # Fig 4 (relay maps)
        fig4 = f"{INTERIM}/fig5_validation.png",   # Fig 5 (validation)
    script: "scripts/figures.py"


rule compute_burned_area:
    input:
        polygons = [
            f"{RAW}/cems/EMSR899_AOI01_GRA_MONIT01_observedEventA_v2.shp",       # EFFIS, ou EMSR899 observedEventA.shp
            f"{RAW}/cems/EMSR902_AOI01_GRA_PRODUCT_observedEventA_v1.shp",  # EFFIS, ou EMSR902 observedEventA.shp
        ],
    output:
        csv = f"{INTERIM}/burned_area.csv",
    script: "scripts/compute_burned_area.py"

# ---------------------------------------------------------------------
# (D) NOUVELLE — validation en agregations appariees + bootstrap
#     ⚠️ regle col_* sur le schema de TES CSV (memes que validate_stations.py)
# ---------------------------------------------------------------------
rule validate_matched:
    input:
        aligned  = f"{INTERIM}/aligned.nc",
        stations = [
            f"{RAW}/atmo/occitanie_pm25_horaire.csv",
            f"{RAW}/atmo/na_pm25_horaire.csv",
        ],
    output:
        csv = f"{INTERIM}/validation_matched.csv",
    params:
        pm_var = "pm2p5_conc",
        start  = config["smoke_window"]["start"],
        end    = config["smoke_window"]["end"],
        thr    = [15.0, 25.0, 50.0],
        nboot  = 2000,
        burned_km2 = config["burned_km2"],
        tz_shift_hours = 0,   # mets -2 si les dates Atmo sont en heure locale (UTC+2 ete)
    script: "scripts/validate_matched_aggregation.py"
 
# ---------------------------------------------------------------------
# (E) NOUVELLE — relais aux stations (OBS vs CAMS) : CAMS = plancher
# ---------------------------------------------------------------------
rule relay_at_stations:
    input:
        aligned  = f"{INTERIM}/aligned.nc",
        stations = [
            f"{RAW}/atmo/occitanie_pm25_horaire.csv",
            f"{RAW}/atmo/na_pm25_horaire.csv",
        ],
    output:
        csv = f"{INTERIM}/relay_at_stations.csv",
    params:
        start = config["smoke_window"]["start"],
        end   = config["smoke_window"]["end"],
        heat_thr  = 28.0,
        smoke_thr = [15.0, 25.0, 50.0],
        min_free  = 3,
        tz_shift_hours = -2,   # idem : -2 si heure locale
    script: "scripts/compute_relay_at_stations.py"

rule relay_cellday:
    input:
        aligned = f"{INTERIM}/aligned.nc",
        # dept_shp = f"{RAW}/shp/departements.geojson",   # OPTIONNEL (agregation dept)
    output:
        nc  = f"{INTERIM}/relay_cellday.nc",
        csv = f"{INTERIM}/relay_cellday_summary.csv",
        # dept_csv = f"{INTERIM}/relay_by_department.csv", # si dept_shp fourni
    params:
        start = config["smoke_window"]["start"],
        end   = config["smoke_window"]["end"],
        heat_thr  = 28.0,
        smoke_thr = [15.0, 25.0, 50.0],
        min_free  = 3,
        # dept_name = "nom",
    script: "scripts/compute_relay_cellday.py"

rule tropomi:
    input:
        aligned = f"{INTERIM}/aligned.nc",
        uvai    = f"{RAW}/tropomi/uvai_2026-07-26.tiff",   # GeoTIFF EPSG:4326 (Copernicus Browser)
    output:
        fig = f"{INTERIM}/fig2_tropomi.png",
    params:
        day = "2026-07-26",
    script: "scripts/plot_tropomi_vs_footprint.py"
