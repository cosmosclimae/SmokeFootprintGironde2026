"""Brique attribution — coïncidence empreinte-fumée ↔ panache de feu modélisé.

NE PRÉSENTE JAMAIS pmwf_conc comme une mesure. On quantifie seulement que la
PM2.5 analysée qui déclenche l'empreinte coïncide avec le panache PM10-feu
MODÉLISÉ (forecast, expérimental). Formulation cible :
  « les concentrations PM2.5 analysées dépassent le seuil d'activité dans des
    zones simultanément couvertes par le panache d'aérosols de feu modélisé ».

Entrées : aligned.nc (pmwf_conc, pm2p5_conc), masks.nc (m_pm25_25, nowcast_pm25)
Sorties  : attribution.csv (métriques) + attribution.nc (champ de coïncidence, carte)
"""
import numpy as np
import xarray as xr
import pandas as pd

R = 6371.0  # km


def cell_area_km2(ds):
    """Aire exacte de chaque maille (km²), variable avec la latitude."""
    lat = ds["latitude"].values
    lon = ds["longitude"].values
    dlat = abs(lat[1] - lat[0])
    dlon = abs(lon[1] - lon[0])
    up = np.deg2rad(lat + dlat / 2.0)
    dn = np.deg2rad(lat - dlat / 2.0)
    a1 = (R ** 2) * np.deg2rad(dlon) * np.abs(np.sin(up) - np.sin(dn))
    return xr.DataArray(a1, dims="latitude", coords={"latitude": ds["latitude"]})


def gated_A(pm_bool, plume_bool, area, burned):
    """Empreinte union (km²) et A où PM dépasse ET panache présent à la même heure."""
    ever = (pm_bool & plume_bool).any("time")
    km2 = float((ever * area).sum())
    return km2, km2 / burned


def ungated_A(pm_bool, area, burned):
    ever = pm_bool.any("time")
    km2 = float((ever * area).sum())
    return km2, km2 / burned


def main():
    al = xr.open_dataset(snakemake.input.aligned)             # noqa: F821
    mk = xr.open_dataset(snakemake.input.masks)               # noqa: F821
    w0 = getattr(snakemake.params, "start", None)             # noqa: F821
    w1 = getattr(snakemake.params, "end", None)               # noqa: F821
    plume_thr = float(getattr(snakemake.params, "plume_thr", 2.0))  # noqa: F821
    if w0 and w1:
        al = al.sel(time=slice(w0, w1))
        mk = mk.sel(time=slice(w0, w1))

    land = mk["m_pm25_25"].notnull()
    smoke = (mk["m_pm25_25"] == 1)                # empreinte fumée (PM2.5-NowCast >= 25)
    plume = (al["pmwf_conc"] >= plume_thr) & land  # panache modélisé présent (booléen)

    # coïncidence maille-heure
    n_smoke = float(smoke.sum())
    n_under = float((smoke & plume).sum())
    coin_ch = n_under / n_smoke if n_smoke else float("nan")

    # coïncidence spatiale (mailles jamais/déjà touchées)
    smoke_ever = smoke.any("time")
    plume_ever = plume.any("time")
    n_scells = float(smoke_ever.sum())
    coin_cells = float((smoke_ever & plume_ever).sum()) / n_scells if n_scells else float("nan")

    # co-variation TEMPORELLE : moyennes journalières de domaine (isole l'évolution
    # jour à jour PM2.5 <-> traceur feu ; c'est la corrélation à reporter)
    pm_d = al["pm2p5_conc"].where(land).mean(("latitude", "longitude")).resample(time="1D").mean()
    wf_d = al["pmwf_conc"].where(land).mean(("latitude", "longitude")).resample(time="1D").mean()
    r_daily = float(np.corrcoef(pm_d.values, wf_d.values)[0, 1]) if pm_d.size > 2 else float("nan")
    # r pooled maille-heure (dilué par les sources non-feu ; secondaire, NE PAS mettre en avant)
    a = al["pm2p5_conc"].where(land).values.ravel()
    b = al["pmwf_conc"].where(land).values.ravel()
    m = np.isfinite(a) & np.isfinite(b)
    r_pool = float(np.corrcoef(a[m], b[m])[0, 1]) if m.sum() > 10 else float("nan")

    # gradient de coïncidence par seuil : plus le seuil PM2.5 est haut,
    # plus l'empreinte est exclusivement attribuable au feu (le fond ne monte pas).
    grad = []
    for var, lab in [("m_pm25_15", "15"), ("m_pm25_25", "25"),
                     ("m_pm25_355", "35.5"), ("m_pm25_555", "55.5"), ("m_pm25_1255", "125.5")]:
        if var in mk:
            sm = (mk[var] == 1)
            ns = float(sm.sum())
            grad.append((lab, round(100 * float((sm & plume).sum()) / ns, 0) if ns else float("nan")))

    # === A_smoke ATTRIBUTION-GATED : empreinte PM ∩ panache feu (le A principal corrigé) ===
    area = cell_area_km2(mk)
    burned = float(getattr(snakemake.params, "burned_km2", 420.0))  # noqa: F821
    primary_pm = "m_pm25_25_24h" if "m_pm25_25_24h" in mk else "m_pm25_25"
    pm_primary = (mk[primary_pm] == 1)

    # (a) sensibilité au seuil de présence panache (0.5/1/2/5) sur le PM principal
    sens = []
    for pt in [0.5, 1.0, 2.0, 5.0]:
        pl = (al["pmwf_conc"] >= pt) & land
        km2, A = gated_A(pm_primary, pl, area, burned)
        sens.append((pt, km2, A))
    # (b) référence NON gatée (montre ce que le gating retire)
    u_km2, u_A = ungated_A(pm_primary, area, burned)
    # (c) A gaté à travers les seuils PM, au plume_thr principal
    plume_main = (al["pmwf_conc"] >= plume_thr) & land
    pm_grad = []
    for var, lab in [("m_pm25_15_24h", "24h>=15"), ("m_pm25_25_24h", "24h>=25"),
                     ("m_pm25_25", "nc>=25"), ("m_pm25_355", "nc>=35.5"), ("m_pm25_555", "nc>=55.5")]:
        if var in mk:
            km2, A = gated_A((mk[var] == 1), plume_main, area, burned)
            pm_grad.append((lab, km2, A))
    km2_primary, A_smoke_primary = gated_A(pm_primary, plume_main, area, burned)

    rows = [
        dict(metric="coincidence maille-heure @seuil principal (25)", value=round(coin_ch * 100, 1), unit="%"),
        dict(metric="coincidence spatiale (mailles fumée sous panache)", value=round(coin_cells * 100, 1), unit="%"),
        dict(metric="part fumée NON sous panache (non attribuable)", value=round((1 - coin_ch) * 100, 1), unit="%"),
        dict(metric="seuil de présence panache utilisé", value=plume_thr, unit="µg/m3"),
    ] + [dict(metric=f"coincidence @PM2.5>={lab}", value=v, unit="%") for lab, v in grad]

    rows += [
        dict(metric=f"A_smoke GATED ({primary_pm}, plume>={plume_thr}) — empreinte", value=round(km2_primary, 1), unit="km2"),
        dict(metric=f"A_smoke GATED ({primary_pm}, plume>={plume_thr})", value=round(A_smoke_primary, 1), unit="x"),
        dict(metric=f"A_smoke UNGATED ({primary_pm}) — référence", value=round(u_A, 1), unit="x"),
    ]
    rows += [dict(metric=f"A_smoke sensibilité plume>={pt}", value=round(A, 1), unit="x") for pt, _, A in sens]
    rows += [dict(metric=f"A_smoke gaté PM {lab} (plume>={plume_thr})", value=round(A, 1), unit="x") for lab, _, A in pm_grad]
    pd.DataFrame(rows).to_csv(snakemake.output.csv, index=False)   # noqa: F821

    out = xr.Dataset({
        "smoke_footprint": smoke_ever.astype("float32"),
        "plume_extent":    plume_ever.astype("float32"),
        "coincidence":     (smoke_ever & plume_ever).astype("float32"),
        "smoke_gated":     (pm_primary & plume_main).any("time").astype("float32"),
    })
    out.to_netcdf(snakemake.output.nc)                             # noqa: F821

    print("=== attribution ===")
    print(f"seuil présence panache = {plume_thr} µg/m³")
    print(f"coincidence maille-heure @25 : {coin_ch*100:.0f}%  (fumée sous panache modélisé)")
    print(f"part NON attribuable @25     : {(1-coin_ch)*100:.0f}%  (fond ambiant, à déclarer)")
    print("gradient coïncidence par seuil (plus haut = plus feu-spécifique) :")
    for lab, v in grad:
        print(f"    PM2.5>={lab:6s} -> {v:.0f}%")
    print(f"\n=== A_smoke attribution-gated ({primary_pm}) ===")
    print(f"A_smoke (plume>={plume_thr}) = ×{A_smoke_primary:.0f}   [ungated = ×{u_A:.0f}]")
    print("sensibilité seuil traceur :  " + " · ".join(f"plume>={pt}:×{A:.0f}" for pt, _, A in sens))
    print("à travers les seuils PM   :  " + " · ".join(f"{lab}:×{A:.0f}" for lab, _, A in pm_grad))


if __name__ == "__main__":
    main()
