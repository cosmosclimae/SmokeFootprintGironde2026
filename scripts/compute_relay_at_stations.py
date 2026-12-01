#!/usr/bin/env python
"""Relais chaleur-fumee AUX STATIONS : fumee OBSERVEE vs fumee CAMS, memes points/jours.
Argument : CAMS sous-estime la PM2.5 -> le relais CAMS est un PLANCHER ; les obs en
montrent davantage. Snakemake I/O.
  input : aligned (pm2p5_conc + wbgt_sun), stations(list CSV)
  output: csv (par seuil : % station-days en relais, OBS vs CAMS)
  params: start,end,heat_thr,smoke_thr(list),min_free, col_* (comme validate_matched)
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

def day_relay(h,s):
    has_h=np.nanmax(h)>0 if len(h) else False; has_s=np.nanmax(s)>0 if len(s) else False
    free=~((h>0)|(s>0)); best=cur=0
    for f in free: cur=cur+1 if f else 0; best=max(best,cur)
    return bool(has_h and has_s), best, bool(has_h or has_s)

def main():
    sm=snakemake                                                  # noqa: F821
    P=sm.params; heat_thr=float(getattr(P,"heat_thr",28.0))
    smoke_thr=[float(x) for x in getattr(P,"smoke_thr",[15.0,25.0,50.0])]
    min_free=int(getattr(P,"min_free",3))
    cols=dict(col_time=getattr(P,"col_time","date"),col_pm=getattr(P,"col_pm","valeur"),
              col_station=getattr(P,"col_station","station"),col_lat=getattr(P,"col_lat","lat"),
              col_lon=getattr(P,"col_lon","lon"),col_type=getattr(P,"col_type",None),
              type_fond=getattr(P,"type_fond","Fond"))
    al=xr.open_dataset(sm.input.aligned).sel(time=slice(P.start,P.end))
    gpm=al["pm2p5_conc"]; gwb=al["wbgt_sun"]
    st=load_stations_atmo(list(sm.input.stations),tz_shift_hours=int(getattr(P,'tz_shift_hours',0)))
    st=st[(st.time>=pd.Timestamp(P.start))&(st.time<=pd.Timestamp(P.end+" 23:00"))]
    rows=[]
    for thr in smoke_thr:
        n_o=n_c=aff_o=aff_c=no3h_o=no3h_c=0
        for s,dfs in st.groupby("station"):
            dfs=dfs.sort_values("time").drop_duplicates("time").set_index("time"); la,lo=dfs["lat"].iloc[0],dfs["lon"].iloc[0]
            if not np.isfinite(la): continue
            wb=gwb.sel(latitude=la,longitude=lo,method="nearest").to_series()
            gp=gpm.sel(latitude=la,longitude=lo,method="nearest").to_series()
            op=dfs["pm"].reindex(wb.index)
            heat=(wb>=heat_thr).astype(float)
            so=(op>=thr).astype(float); sc=(gp>=thr).astype(float)
            for d,idx in wb.groupby(wb.index.floor("D")).groups.items():
                h=heat.reindex(idx).values; O=so.reindex(idx).values; C=sc.reindex(idx).values
                ro,wo,ao=day_relay(h,O); rc,wc,ac=day_relay(h,C)
                aff_o+=ao; aff_c+=ac; n_o+=ro; n_c+=rc
                no3h_o+=(ao and wo<min_free); no3h_c+=(ac and wc<min_free)
        rows.append(dict(smoke_thr=thr,
            relay_pct_OBS=100*n_o/aff_o if aff_o else np.nan,
            relay_pct_CAMS=100*n_c/aff_c if aff_c else np.nan,
            no3h_pct_OBS=100*no3h_o/aff_o if aff_o else np.nan,
            no3h_pct_CAMS=100*no3h_c/aff_c if aff_c else np.nan,
            affected_stationdays_OBS=int(aff_o)))
    res=pd.DataFrame(rows); res.to_csv(sm.output.csv,index=False); print(res.to_string(index=False))
    print("\n-> OBS >= CAMS attendu : le relais cartographie sur CAMS est un plancher.")

if __name__=="__main__": main()
