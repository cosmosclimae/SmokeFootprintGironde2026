"""REVISION AQAH — Table 2 and Supplementary Table S1.

Ever-exceeded amplification factor A = footprint area / burned area, ungated and
plume-gated (CAMS wildfire tracer >= w0 in the same hour, or on the same day for
calendar-day thresholds), with the coincidence fraction kappa = share of exceedance
cell-hours (cell-days) occurring under the plume. Land cells = ERA5-Land land mask.

Input : aligned.nc (pm2p5_conc, pmwf_conc, wbgt_sun)
Output: amplification_tables_2_S1.csv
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


def nowcast_pm(conc, n=12):
    """US EPA NowCast along 'time' (same implementation as compute_masks.py)."""
    win = conc.rolling(time=n, min_periods=1).construct("w")
    cmax = win.max("w")
    cmin = win.min("w")
    w = (cmin / cmax).where(cmax > 0, 0.0).clip(0.5, 1.0)
    age = xr.DataArray(np.arange(n)[::-1], dims="w")
    weights = w ** age
    valid = win.notnull()
    num = (weights * win.where(valid, 0.0)).sum("w")
    den = (weights * valid).sum("w")
    return (num / den).where(den > 0)


def main():
    sm = snakemake  # noqa: F821
    P = sm.params
    al = xr.open_dataset(sm.input.aligned)
    land = al["wbgt_sun"].notnull().any("time")
    area = cell_area_km2(al)
    burned = float(P.burned_km2)
    w0 = float(P.plume_thr)

    nc_full = nowcast_pm(al["pm2p5_conc"])          # NowCast on the full series
    ep = al.sel(time=slice(P.start, P.end))
    pm, wf = ep["pm2p5_conc"], ep["pmwf_conc"]
    plume = wf >= w0
    nc = nc_full.sel(time=slice(P.start, P.end))

    def A(ever):
        return float((area * (ever & land)).sum()) / burned

    def row(table, basis, thr, ex, pl):
        ex = ex & land
        exg = ex & pl
        kappa = 100.0 * float(exg.sum()) / max(float(ex.sum()), 1.0)
        return {"table": table, "basis": basis, "threshold_ugm3": thr,
                "A_ungated": round(A(ex.any("time")), 1),
                "A_plume_associated": round(A(exg.any("time")), 1),
                "coincidence_pct": round(kappa, 1)}

    rows = []
    for thr in P.eaqi_thr:                                   # hourly, strict >
        rows.append(row("Table 2", "hourly EAQI (>)", thr, pm > thr, plume))
    dm = pm.resample(time="1D").mean()
    pld = plume.resample(time="1D").max()
    for thr in P.daily_thr:                                  # calendar day, >=
        rows.append(row("Table 2", "calendar-day mean (>=)", thr, dm >= thr, pld))
    for thr in P.nowcast_thr:                                # NowCast, >=
        rows.append(row("Table S1", "US EPA NowCast (>=)", thr, nc >= thr, plume))

    tab = pd.DataFrame(rows)
    tab.to_csv(sm.output.csv, index=False)
    print(tab.to_string(index=False))


if __name__ == "__main__":
    main()
