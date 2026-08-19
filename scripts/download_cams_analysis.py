"""CAMS European AQ — ANALYSE assimilée (O3, PM2.5, PM10 total).

= exposition réellement analysée. Même clé ECMWF que CDS ; URL = ADS.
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
        "variable": list(p.variables),
        "model": [p.model],
        "level": ["0"],
        "type":  ["analysis"],
        "date":  [f"{p.start}/{p.end}"],
        "time":  [f"{h:02d}:00" for h in range(24)],   # analyse horaire
        "leadtime_hour": ["0"],                          # analyse = lead 0
        "area":  list(p.area),                           # [N, O, S, E]
        "data_format": "netcdf",
    },
    snakemake.output[0],         # noqa: F821
)

# ⚠️ VÉRIFIER la convention analyse sur le formulaire ADS ("Show API request"):
#    si retour vide, tester leadtime_hour ["0".."23"] + time ["00:00"].
