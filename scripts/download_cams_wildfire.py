"""CAMS European AQ — pm10_wildfires (PLAUSIBILITÉ d'attribution feu).

/!\\ Forecast SEULEMENT (pas d'analyse), EXPÉRIMENTAL, PM10 uniquement.
Situe le panache modélisé, JAMAIS une mesure d'exposition.
Run 00 UTC, leadtimes 0..23 = les 24 h du jour. Même clé ECMWF ; URL = ADS.
"""
import os
from pathlib import Path
import cdsapi


def _client(url):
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


p = snakemake.params            # noqa: F821

_client(p.url).retrieve(
    p.dataset,
    {
        "variable": [p.variable],
        "model": [p.model],
        "level": ["0"],
        "type":  ["forecast"],
        "date":  [f"{p.start}/{p.end}"],
        "time":  ["00:00"],
        "leadtime_hour": [str(h) for h in range(24)],   # 24 h du jour, run 00Z
        "area":  list(p.area),                           # [N, O, S, E]
        "data_format": "netcdf",
    },
    snakemake.output[0],         # noqa: F821
)
