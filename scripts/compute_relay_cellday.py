#!/usr/bin/env python
"""Relais chaleur-fumee en CELL-DAY (par cellule x jour), aux 3 seuils PM2.5.
Snakemake I/O.
  input : aligned (pm2p5_conc horaire + wbgt_sun) ; [dept_shp optionnel]
  output: nc (cartes par pixel/seuil) , csv (synthese domaine)
  params: start, end, heat_thr, smoke_thr(list), min_free, [dept_name]
"""
import numpy as np, xarray as xr, pandas as pd

def longest_free_run(free):
    best=np.zeros(free.shape[1:],int); cur=np.zeros(free.shape[1:],int)
    for h in range(free.shape[0]):
        cur=np.where(free[h],cur+1,0); best=np.maximum(best,cur)
    return best

def main():
    sm=snakemake                                                  # noqa: F821
    al=xr.open_dataset(sm.input.aligned)
    s,e=sm.params.start, sm.params.end
    if s and e: al=al.sel(time=slice(s,e))
    heat_thr=float(getattr(sm.params,"heat_thr",28.0))
    smoke_thr=[float(x) for x in getattr(sm.params,"smoke_thr",[15.0,25.0,50.0])]
    min_free=int(getattr(sm.params,"min_free",3))
    pm=al["pm2p5_conc"]
    # REVISION AQAH: land = ERA5-Land cells (WBGT defined); CAMS PM2.5 is also defined over sea
    land=al["wbgt_sun"].notnull().any("time").values
    H=(al["wbgt_sun"]>=heat_thr); day=al.time.dt.floor("D"); days=np.unique(day.values)
    data={}; rows=[]
    for thr in smoke_thr:
        S=(pm>thr)   # REVISION AQAH: strict, as in the EAQI definition used in the text
        heat_d=np.zeros(land.shape); smoke_d=np.zeros(land.shape); relay_d=np.zeros(land.shape)
        aff_d=np.zeros(land.shape);  no3h_d=np.zeros(land.shape);  minwin=np.full(land.shape,np.nan)
        for d in days:
            sel=(day.values==d); Hd=H.isel(time=sel).values; Sd=S.isel(time=sel).values; Cd=Hd|Sd
            hasH=Hd.any(0); hasS=Sd.any(0); aff=Cd.any(0); lfw=longest_free_run(~Cd)
            heat_d+=(hasH&~hasS); smoke_d+=(hasS&~hasH); relay_d+=(hasH&hasS)
            aff_d+=aff; no3h_d+=(aff&(lfw<min_free)); minwin=np.fmin(minwin,np.where(aff,lfw,np.nan))
        for a in (heat_d,smoke_d,relay_d,aff_d,no3h_d,minwin): a[~land]=np.nan
        T=int(thr)
        data[f"heat_days_{T}"]=(("latitude","longitude"),heat_d)
        data[f"smoke_days_{T}"]=(("latitude","longitude"),smoke_d)
        data[f"relay_days_{T}"]=(("latitude","longitude"),relay_d)
        data[f"affect_days_{T}"]=(("latitude","longitude"),aff_d)
        data[f"no3h_days_{T}"]=(("latitude","longitude"),no3h_d)
        data[f"minwin_{T}"]=(("latitude","longitude"),minwin)
        with np.errstate(invalid="ignore",divide="ignore"):
            data[f"relayfrac_{T}"]=(("latitude","longitude"),np.where(aff_d>0,relay_d/aff_d,np.nan))
        tot=np.nansum(aff_d)
        rows.append(dict(smoke_thr=thr,affected_celldays=int(tot),
            relay_pct=100*np.nansum(relay_d)/tot,heatonly_pct=100*np.nansum(heat_d)/tot,
            smokeonly_pct=100*np.nansum(smoke_d)/tot,no3h_pct=100*np.nansum(no3h_d)/tot,
            cells_with_any_relay=int(np.nansum(relay_d>0))))
    xr.Dataset(data,coords=dict(latitude=al.latitude,longitude=al.longitude)).to_netcdf(sm.output.nc)
    summ=pd.DataFrame(rows); summ.to_csv(sm.output.csv,index=False); print(summ.to_string(index=False))
    # option : agregation par departement
    dep_shp=getattr(sm.input,"dept_shp",None)
    if dep_shp:
        import geopandas as gpd; from rasterio import features, transform as rio_t
        out=xr.open_dataset(sm.output.nc); dep=gpd.read_file(dep_shp).to_crs("EPSG:4326")
        lat=al.latitude.values; lon=al.longitude.values
        tr=rio_t.from_bounds(lon.min(),lat.min(),lon.max(),lat.max(),len(lon),len(lat))
        name=getattr(sm.params,"dept_name","nom"); drows=[]
        for thr in smoke_thr:
            T=int(thr); rl=out[f"relay_days_{T}"].values; af=out[f"affect_days_{T}"].values
            for _,r in dep.iterrows():
                m=features.geometry_mask([r.geometry],out_shape=rl.shape,transform=tr,invert=True)
                a=np.nansum(af[m]); x=np.nansum(rl[m])
                drows.append(dict(dept=r[name],smoke_thr=thr,affected=int(a),
                                  relay_pct=100*x/a if a>0 else np.nan))
        pd.DataFrame(drows).to_csv(getattr(sm.output,"dept_csv","relay_by_department.csv"),index=False)

if __name__=="__main__": main()
