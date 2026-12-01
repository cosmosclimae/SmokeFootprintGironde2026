"""REVISION AQAH (R4.1, R4.2) — empreinte par durée de dépassement + sensibilité du gating.

Sorties :
  footprint_duration.csv  : A (km² / surface brûlée) gaté panache, par seuil horaire PM2.5
                            et durée minimale cumulée (h), + empreinte instantanée maximale ;
                            + seuil journalier UE 25 µg/m³ par nombre de jours.
  gating_sensitivity.csv  : A selon w0 (0 = non gaté) pour EEA Poor horaire et UE 25 journalier,
                            + percentiles du traceur feu hors épisode (justification de w0).

Entrées : aligned.nc (pm2p5_conc, pmwf_conc), masks.nc (masque terre via m_pm25_25).
"""
import numpy as np
import pandas as pd
import xarray as xr

R = 6371.0  # km


def cell_area_km2(ds):
    lat = ds["latitude"].values
    lon = ds["longitude"].values
    dlat = abs(lat[1] - lat[0])
    dlon = abs(lon[1] - lon[0])
    a1 = (R ** 2) * np.deg2rad(dlon) * np.abs(
        np.sin(np.deg2rad(lat + dlat / 2.0)) - np.sin(np.deg2rad(lat - dlat / 2.0)))
    a = xr.DataArray(a1, dims="latitude", coords={"latitude": ds["latitude"]})
    return a.broadcast_like(ds["longitude"]).transpose("latitude", "longitude")


def main():
    sm = snakemake  # noqa: F821
    P = sm.params
    al = xr.open_dataset(sm.input.aligned)
    mk = xr.open_dataset(sm.input.masks)
    land = mk["m_pm25_25"].notnull().any("time")
    burned = float(P.burned_km2)
    area = cell_area_km2(al)

    def A(ever):
        return float((area * ever.where(land, False)).sum()) / burned

    ep = al.sel(time=slice(P.start, P.end))
    pm, wf = ep["pm2p5_conc"], ep["pmwf_conc"]
    plume = wf >= float(P.plume_thr)

    # --- 1. durée de dépassement (horaire, gaté) ---------------------------------
    rows = []
    for thr in P.hourly_thr:
        ex = (pm > thr) & plume & land
        nh = ex.sum("time")
        row = {"basis": "hourly", "threshold_ugm3": thr}
        for h in P.min_hours:
            row[f"A_ge_{h}h"] = round(A(nh >= h), 1)
        inst = float((area * ex).sum(("latitude", "longitude")).max()) / burned
        row["A_peak_instantaneous"] = round(inst, 1)
        rows.append(row)
    # jour civil, seuil UE 2030
    dm = pm.resample(time="1D").mean()
    pld = plume.resample(time="1D").max()
    nd = ((dm >= 25.0) & pld & land).sum("time")
    rows.append({"basis": "calendar_day", "threshold_ugm3": 25.0,
                 **{f"A_ge_{d}d": round(A(nd >= d), 1) for d in (1, 2, 3)}})
    pd.DataFrame(rows).to_csv(sm.output.duration, index=False)

    # --- 2. sensibilité au seuil du traceur w0 -----------------------------------
    srows = []
    for w0 in [0.0] + list(P.plume_sens):
        pl = (wf >= w0) if w0 > 0 else xr.ones_like(wf, dtype=bool)
        a_poor = A(((pm > 50.0) & pl).any("time"))
        pl_d = pl.resample(time="1D").max()
        a_eu = A(((dm >= 25.0) & pl_d).any("time"))
        srows.append({"w0_ugm3": w0, "gated": w0 > 0,
                      "A_EEA_poor_hourly": round(a_poor, 1), "A_EU25_daily": round(a_eu, 1)})
    sens = pd.DataFrame(srows)

    # percentiles du traceur hors épisode (cellules terre, toutes heures)
    def pct(sl):
        v = al["pmwf_conc"].where(land).sel(time=slice(*sl)).values.ravel()
        v = v[np.isfinite(v)]
        return {f"p{q}": round(float(np.percentile(v, q)), 2) for q in (50, 90, 95, 98, 99)} | {
            "frac_ge_w0_pct": round(100 * float((v >= float(P.plume_thr)).mean()), 2)}

    base = pd.DataFrame([{"period": "pre_" + "_".join(P.pre), **pct(P.pre)},
                         {"period": "post_" + "_".join(P.post), **pct(P.post)}])
    with open(sm.output.sensitivity, "w") as f:
        sens.to_csv(f, index=False)
        f.write("\n")
        base.to_csv(f, index=False)

    print(pd.DataFrame(rows).to_string(index=False))
    print(sens.to_string(index=False))
    print(base.to_string(index=False))


if __name__ == "__main__":
    main()
