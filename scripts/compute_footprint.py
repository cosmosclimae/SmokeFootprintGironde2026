"""Brique 4/5 — EMPREINTE + facteur d'amplification spatiale A.

A = (surface où la pratique outdoor devient déconseillée) / (surface brûlée)

Entrée : data/interim/masks.nc
Sorties :
  - data/interim/footprint_A.csv   : table A (union & pic) par scénario de seuils
  - data/interim/footprint.nc      : champ d'union (n'importe quelle heure) pour la carte

Deux mesures d'empreinte :
  - union : maille déconseillée à AU MOINS une heure de l'épisode (le titre)
  - pic   : max sur les heures de la surface déconseillée instantanée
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
    a1 = (R ** 2) * np.deg2rad(dlon) * np.abs(np.sin(up) - np.sin(dn))   # km²/maille (par lat)
    return xr.DataArray(a1, dims="latitude", coords={"latitude": ds["latitude"]})


def union_bool(ds, names):
    """OU logique des masques listés (NaN mer -> False)."""
    acc = None
    for n in names:
        b = ds[n].fillna(0) >= 1
        acc = b if acc is None else (acc | b)
    return acc


def footprints(mask_bool, area):
    ever = mask_bool.any("time")                                  # union temporelle
    union_km2 = float((ever * area).sum())
    ts = (mask_bool * area).sum(("latitude", "longitude"))        # surface(t)
    peak_km2 = float(ts.max())
    return union_km2, peak_km2


def main():
    ds = xr.open_dataset(snakemake.input[0])                      # noqa: F821
    burned = float(snakemake.params.burned_km2)                   # noqa: F821
    w0 = getattr(snakemake.params, "start", None)                 # noqa: F821
    w1 = getattr(snakemake.params, "end", None)                   # noqa: F821
    if w0 and w1:
        ds = ds.sel(time=slice(w0, w1))
        print(f"fenêtre d'analyse : {w0} -> {w1}  ({ds.sizes['time']} h)")
    area = cell_area_km2(ds)

    # scénarios : combos (union WBGT|O3|PM) + aléas seuls
    combos = {
        "principal  W28|O3_180|PM25":    ["m_wbgtsun_28", "m_o3_180", "m_pm25_25"],
        "OMS-AQG    W28|O3_180|PM15":     ["m_wbgtsun_28", "m_o3_180", "m_pm25_15"],
        "strict     W30|O3_240|PM55.5":   ["m_wbgtsun_30", "m_o3_240", "m_pm25_555"],
    }
    singles = {
        "WBGT>=28": ["m_wbgtsun_28"], "WBGT>=30": ["m_wbgtsun_30"],
        "O3>=180": ["m_o3_180"], "O3>=240": ["m_o3_240"],
        "PM25 24h>=15 (OMS AQG)": ["m_pm25_15_24h"],
        "PM25 24h>=25 (AAQD 2030)": ["m_pm25_25_24h"],
        "PM25nc>=15 (NowCast)": ["m_pm25_15"], "PM25nc>=25 (NowCast)": ["m_pm25_25"],
        "PM25nc>=35.5 (USG)": ["m_pm25_355"], "PM25nc>=55.5 (Unhealthy)": ["m_pm25_555"],
        "PM25nc>=125.5": ["m_pm25_1255"],
    }

    rows = []
    for label, names in {**combos, **singles}.items():
        mb = union_bool(ds, names)
        u_km2, p_km2 = footprints(mb, area)
        rows.append(dict(scenario=label, union_km2=round(u_km2, 1), peak_km2=round(p_km2, 1),
                         A_union=round(u_km2 / burned, 1), A_peak=round(p_km2 / burned, 1)))
    tab = pd.DataFrame(rows)
    tab.to_csv(snakemake.output.csv, index=False)                 # noqa: F821

    # champ d'union du combo principal -> carte (brique 5)
    ever_primary = union_bool(ds, combos["principal  W28|O3_180|PM25"]).any("time")
    out = xr.Dataset({"unadvised_union": ever_primary.astype("float32")})
    out["cell_area_km2"] = area
    out.to_netcdf(snakemake.output.nc)                            # noqa: F821

    # récap console
    pr = tab[tab.scenario.str.startswith("principal")].iloc[0]
    band = tab[tab.scenario.str.startswith(("principal", "OMS-AQG", "strict"))]
    print(f"surface brûlée = {burned:.0f} km²")
    print(f"empreinte union (principal) = {pr.union_km2:.0f} km²  ->  A = ×{pr.A_union:.0f}")
    print(f"bande A_union (strict..loose) = ×{band.A_union.min():.0f} … ×{band.A_union.max():.0f}")
    print(tab.to_string(index=False))


if __name__ == "__main__":
    main()
