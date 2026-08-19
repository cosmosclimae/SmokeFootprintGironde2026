"""Brique 5 (analyse) — RELAIS diurne chaleur / fumée.

Répond à : quand le WBGT redevient vivable, la fumée prend-elle le relais ?

Entrée : data/interim/masks.nc  (m_wbgtsun_28 = chaleur, m_pm25_555 = fumée-NowCast)
Sorties :
  - data/interim/relay_diurnal.csv : par heure UTC, fraction du domaine terrestre
      liée par chaleur-seule / fumée-seule / les-deux / au-moins-une
  - console : extension de fenêtre (heures ajoutées par la fumée) + part de relais pur

Note : temps en UTC ; heure locale France été = UTC+2.
"""
import numpy as np
import xarray as xr
import pandas as pd

HEAT = "m_wbgtsun_28"      # contrainte chaleur (WBGT soleil >= 28)
SMOKE = "m_pm25_25"        # contrainte fumée (NowCast PM2.5 >= 25 : OMS IT-4 / EAQI Poor)


def main():
    ds = xr.open_dataset(snakemake.input[0])              # noqa: F821
    # fenêtre d'analyse (jours fumée) — évite de diluer avec les jours propres
    w0 = getattr(snakemake.params, "start", None)         # noqa: F821
    w1 = getattr(snakemake.params, "end", None)           # noqa: F821
    if w0 and w1:
        ds = ds.sel(time=slice(w0, w1))
        print(f"fenêtre d'analyse : {w0} -> {w1}  ({ds.sizes['time']} h)")

    heat = ds[HEAT] == 1
    smoke = ds[SMOKE] == 1
    land = ds[HEAT].notnull()

    heat_only  = (heat & ~smoke).where(land)
    smoke_only = (~heat & smoke).where(land)
    both       = (heat & smoke).where(land)
    either     = (heat | smoke).where(land)

    # --- profil diurne : moyenne spatiale (terre) par heure UTC ---
    def diurnal(x):
        return x.groupby("time.hour").mean(("time", "latitude", "longitude"))
    prof = pd.DataFrame({
        "hour_utc": diurnal(heat_only)["hour"].values,
        "heat_only":  diurnal(heat_only).values,
        "smoke_only": diurnal(smoke_only).values,
        "both":       diurnal(both).values,
        "either":     diurnal(either).values,
    })
    prof.to_csv(snakemake.output.csv, index=False)         # noqa: F821

    # --- extension de fenêtre par maille (heures) ---
    heat_h  = heat.sum("time").where(land)
    either_h = either.sum("time")
    smoke_h = smoke.where(land).sum("time")
    relay_h = (smoke & ~heat).where(land).sum("time")      # fumée quand chaleur vivable
    ext = (either_h - heat_h)                              # heures ajoutées par la fumée

    tot_smoke = float(smoke_h.sum())
    relay_frac = float(relay_h.sum()) / tot_smoke if tot_smoke > 0 else float("nan")

    affected = smoke_h > 0                                 # mailles touchées par la fumée
    n_aff = int(affected.sum())
    ext_aff = ext.where(affected)

    print("=== relais diurne chaleur/fumée ===")
    print(f"mailles touchées par la fumée : {n_aff}")
    print(f"extension de fenêtre (h) sur ces mailles — médiane {float(ext_aff.median()):.1f} "
          f"/ moyenne {float(ext_aff.mean()):.1f} / max {float(ext.max()):.0f}")
    print(f"part des heures-fumée quand la chaleur est vivable : {relay_frac*100:.0f}%")
    # heures de pointe de chaque contrainte
    hh = prof.loc[prof.heat_only.idxmax(), "hour_utc"]
    if prof.smoke_only.max() > 0:
        sh = prof.loc[prof.smoke_only.idxmax(), "hour_utc"]
        print(f"pic chaleur-seule à {int(hh)}h UTC ; pic fumée-seule à {int(sh)}h UTC")
    print(prof.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
