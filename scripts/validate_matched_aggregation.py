#!/usr/bin/env python
"""Stations vs maille CAMS sur AGREGATIONS APPARIEES (horaire/NowCast/journalier)
+ contingence par seuil + bootstrap par station. Snakemake I/O.
Loader Atmo auto (Occitanie ','/x,y WGS84 ; NA ';'/x_reglementaire L93 ; filtre 'Fond').
  input : aligned, stations(list CSV)
  output: csv
  params: pm_var,start,end,thr(list),nboot,burned_km2,[tz_shift_hours]
"""
import numpy as np, xarray as xr, pandas as pd

def load_stations_atmo(files, background_only=True, tz_shift_hours=0):
    """Charge les CSV Atmo (Occitanie ','+x/y WGS84 ; NA ';'+x_reglementaire L93).
    Auto : separateur, decimale, CRS, filtre 'Fond', metrique horaire, dedup (station,time)."""
    import numpy as np, pandas as pd
    frames=[]
    for path in files:
        with open(path,encoding="utf-8",errors="replace") as fh: first=fh.readline()
        sep=";" if first.count(";")>first.count(",") else ","
        df=pd.read_csv(path,sep=sep,dtype=str,encoding="utf-8",engine="python")
        low={c.lower().strip():c for c in df.columns}
        g=lambda *n: next((low[x] for x in n if x in low),None)
        c_st=g("code_station","nom_station"); c_tm=g("date_debut","date","date_fin")
        c_val=g("valeur","value"); c_inf=g("influence"); c_met=g("metrique")
        c_x,c_y=g("x"),g("y"); c_xl,c_yl=g("x_l93","x_reglementaire"),g("y_l93","y_reglementaire")
        num=lambda s: pd.to_numeric(s.astype(str).str.replace(",",".",regex=False),errors="coerce")
        # REVISION AQAH: les exports Atmo Occitanie contiennent tous les polluants
        # (NO2, NOX, NO, PM10, PM2.5, O3, SO2, H2S) -> ne garder que le PM2.5,
        # sinon des stations sans PM2.5 entrent dans l'analyse et le dedoublonnage
        # (station,time) moyenne le PM2.5 avec les autres polluants.
        c_pol=g("nom_poll")
        if c_pol:
            df=df[df[c_pol].astype(str).str.contains(r"2[.,]5",regex=True,na=False)].reset_index(drop=True)
        out=pd.DataFrame(index=df.index)
        out["station"]=df[c_st].astype(str)
        out["time"]=pd.to_datetime(df[c_tm],errors="coerce")
        if tz_shift_hours: out["time"]=out["time"]+pd.to_timedelta(tz_shift_hours,unit="h")
        out["pm"]=num(df[c_val])
        out["influence"]=df[c_inf].astype(str) if c_inf else ""
        out["metrique"]=df[c_met].astype(str) if c_met else ""
        if c_x and c_y and num(df[c_x]).abs().median()<180:
            out["lon"]=num(df[c_x]).values; out["lat"]=num(df[c_y]).values
        elif c_xl and c_yl:
            from pyproj import Transformer
            tr=Transformer.from_crs(2154,4326,always_xy=True)
            lo,la=tr.transform(num(df[c_xl]).values,num(df[c_yl]).values); out["lon"]=lo; out["lat"]=la
        else: out["lon"]=np.nan; out["lat"]=np.nan
        frames.append(out)
    allst=pd.concat(frames,ignore_index=True)
    if background_only:
        allst=allst[allst["influence"].str.contains("fond",case=False,na=False)]
    # garder la metrique horaire si plusieurs metriques presentes
    hmask=allst["metrique"].str.contains("horaire",case=False,na=False)
    if hmask.any(): allst=allst[hmask]
    allst=allst.dropna(subset=["time","pm","lat","lon"])
    # DEDUP (station,time) -> moyenne : evite "duplicate labels" au reindex
    allst=(allst.sort_values("time")
                .groupby(["station","time"],as_index=False)
                .agg(pm=("pm","mean"),lat=("lat","first"),lon=("lon","first")))
    return allst

def nowcast(series):
    v=series.values.astype(float); out=np.full(len(v),np.nan)
    for i in range(len(v)):
        w=v[max(0,i-11):i+1][::-1]; w=w[np.isfinite(w)]
        if len(w)<2: out[i]=v[i] if np.isfinite(v[i]) else np.nan; continue
        wt=max(np.nanmin(w)/np.nanmax(w),0.5) if np.nanmax(w)>0 else 0.5
        num=sum((wt**k)*w[k] for k in range(len(w))); den=sum(wt**k for k in range(len(w)))
        out[i]=num/den if den else np.nan
    return pd.Series(out,index=series.index)

def agg_metrics(o,g):
    o=np.asarray(o,float); g=np.asarray(g,float); m=np.isfinite(o)&np.isfinite(g)
    if m.sum()<3: return dict(n=int(m.sum()),bias=np.nan,rmse=np.nan,r=np.nan,peak_ratio=np.nan)
    return dict(n=int(m.sum()),bias=float(np.mean(g[m]-o[m])),rmse=float(np.sqrt(np.mean((g[m]-o[m])**2))),
                r=float(np.corrcoef(o[m],g[m])[0,1]),peak_ratio=float(np.nanmax(o[m])/max(np.nanmax(g[m]),1e-6)))

def main():
    sm=snakemake                                                  # noqa: F821
    P=sm.params; pmv=getattr(P,"pm_var","pm2p5_conc")
    thr=[float(x) for x in getattr(P,"thr",[15.0,25.0,50.0])]
    nboot=int(getattr(P,"nboot",2000)); burned=float(getattr(P,"burned_km2",340.1))
    tzs=int(getattr(P,"tz_shift_hours",0))
    ds=xr.open_dataset(sm.input.aligned).sel(time=slice(P.start,P.end)); grid=ds[pmv]
    st=load_stations_atmo(list(sm.input.stations),tz_shift_hours=tzs)
    st=st[(st.time>=pd.Timestamp(P.start))&(st.time<=pd.Timestamp(P.end+" 23:00"))]
    print(f"[stations] {st.station.nunique()} stations de fond, {len(st)} obs horaires")
    rows=[]; pr_now={}
    for s,dfs in st.groupby("station"):
        dfs=dfs.sort_values("time").drop_duplicates("time").set_index("time"); la,lo=dfs["lat"].iloc[0],dfs["lon"].iloc[0]
        if not np.isfinite(la): continue
        cell=grid.sel(latitude=la,longitude=lo,method="nearest").to_series()
        o_raw=dfs["pm"].reindex(cell.index); g_raw=cell
        for basis,(o,g) in [("hourly",(o_raw,g_raw)),("nowcast",(nowcast(o_raw),nowcast(g_raw))),
                            ("daily",(o_raw.resample("1D").mean(),g_raw.resample("1D").mean()))]:
            r=agg_metrics(o.values,g.values); r.update(station=s,basis=basis); rows.append(r)
            if basis=="nowcast": pr_now[s]=r["peak_ratio"]
    res=pd.DataFrame(rows); res.to_csv(sm.output.csv,index=False)
    print("=== medianes par agregation ==="); print(res.groupby("basis")[["bias","rmse","r","peak_ratio"]].median().to_string())
    for t in thr:
        H=M=FA=0
        for s,dfs in st.groupby("station"):
            dfs=dfs.sort_values("time").drop_duplicates("time").set_index("time"); la,lo=dfs["lat"].iloc[0],dfs["lon"].iloc[0]
            if not np.isfinite(la): continue
            cell=grid.sel(latitude=la,longitude=lo,method="nearest").to_series()
            o=nowcast(dfs["pm"].reindex(cell.index)).values; g=nowcast(cell).values
            m=np.isfinite(o)&np.isfinite(g); o,g=o[m]>=t,g[m]>=t
            H+=int((o&g).sum()); M+=int((o&~g).sum()); FA+=int((~o&g).sum())
        pod=H/(H+M) if H+M else np.nan; far=FA/(H+FA) if H+FA else np.nan
        print(f"  NowCast>={t}: POD={pod:.2f} FAR={far:.2f} (H={H} M={M} FA={FA})")
    pr=np.array([v for v in pr_now.values() if np.isfinite(v)])
    if len(pr):
        boot=np.array([np.median(np.random.choice(pr,len(pr),replace=True)) for _ in range(nboot)])
        lo,med,hi=np.percentile(boot,[2.5,50,97.5]); print(f"\nBootstrap ratio-pic median NowCast: {med:.2f} [IC95 {lo:.2f}-{hi:.2f}]")
        land=np.isfinite(grid.isel(time=0)).values; R=6371.0
        dl=float(abs(ds.latitude.values[1]-ds.latitude.values[0]))
        a=(R**2)*np.deg2rad(dl)*np.abs(np.sin(np.deg2rad(ds.latitude.values+dl/2))-np.sin(np.deg2rad(ds.latitude.values-dl/2)))
        a2=np.repeat(a[:,None],ds.longitude.size,axis=1); A=lambda ev: float((np.where(land,ev,False)*a2).sum())/burned
        print(f"  A(EEA>=50) brute x{A((grid>=50).any('time').values):.0f} ; corrige x{A((grid*med>=50).any('time').values):.0f} "
              f"[x{A((grid*lo>=50).any('time').values):.0f}-x{A((grid*hi>=50).any('time').values):.0f}]")

if __name__=="__main__": main()
