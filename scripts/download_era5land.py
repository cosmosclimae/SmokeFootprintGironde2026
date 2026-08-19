"""Télécharge les variables ERA5-Land nécessaires au WBGT, pour un mois.

Une seule clé ECMWF (token) sert CDS et ADS ; seule l'URL change. On force
l'URL du service et on résout la clé depuis CDSAPI_KEY ou ~/.cdsapirc.
"""
import os
from pathlib import Path
import cdsapi


def _client(url):
    """cdsapi.Client avec URL forcée par service + clé unique partagée."""
    key = os.environ.get("CDSAPI_KEY")
    if not key:
        rc = Path.home() / ".cdsapirc"
        if rc.exists():
            for ln in rc.read_text().splitlines():
                if ln.strip().startswith("key:"):
                    key = ln.split(":", 1)[1].strip()
                    break
    if not key:
        raise RuntimeError("Clé absente : export CDSAPI_KEY ou 'key:' dans ~/.cdsapirc")
    return cdsapi.Client(url=url, key=key)


p  = snakemake.params            # noqa: F821 (injecté par Snakemake)
mc = p.month_cfg
days = [f"{d:02d}" for d in range(mc["day_start"], mc["day_end"] + 1)]

_client(p.url).retrieve(
    p.dataset,
    {
        "variable": list(p.variables),
        "year":  str(mc["year"]),
        "month": f"{mc['month']:02d}",
        "day":   days,
        "time":  [f"{h:02d}:00" for h in range(24)],
        "area":  list(p.area),          # [N, O, S, E]
        "data_format": "netcdf",
        "download_format": "unarchived",
    },
    snakemake.output[0],             # noqa: F821
)

# NOTE : si "not available" pour juillet 2026, le consolidé traîne 2-3 mois.
#        Bascule `era5land.dataset` (config) vers l'entrée ERA5-Land-T du
#        catalogue CDS (latence ~5 j) et relance.
# NOTE : surface_solar_radiation_downwards est CUMULÉ depuis 00 UTC
#        -> déaccumulation en W/m² dans compute_wbgt, pas ici.
