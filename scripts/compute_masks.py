"""Brique 3, étape 2 — NowCast PM2.5 + masques d'aléa + L(x,t).

Entrée : data/interim/aligned.nc  (wbgt_sun/shade, o3_conc, pm2p5_conc, pmwf_conc, ...)
Sortie : data/interim/masks.nc
  - nowcast_pm25            : NowCast EPA du PM2.5 (µg/m³)
  - pm25_24h                : PM2.5 moyenne 24 h glissante (µg/m³)
  - m_wbgtsun_28 / _30, m_wbgtshade_28 / _30 : WBGT >= seuil (bracket ombre/soleil)
  - m_o3_180 / _240         : O3 >= seuil (horaire)
  - m_pm25_15/25/355/555/1255      : NowCast PM2.5 >= seuil (sub-journalier, US AQI + relais)
  - m_pm25_15_24h / _25_24h        : PM2.5 24 h >= seuil (exposition OMS AQG / AAQD 2030)
  - unadvised_primary       : union au combo principal (WBGTsun>=28 | O3>=180 | PM2.5nc>=25)
  - L_primary               : contrainte active {0 None,1 WBGT,2 O3,3 PM,4 Multi}
Masques restreints à la terre (NaN sur mer = pas de sport en mer).
"""
import numpy as np
import xarray as xr

# --- seuils ---
WBGT_THRESH = [28.0, 30.0]                    # °C
O3_THRESH   = [180.0, 240.0]                  # µg/m³ (horaires, seuils EU info/alerte)
# PM2.5 : chaque seuil sur SA base temporelle correcte.
#  - NowCast EPA (sub-journalier ; US AQI + relais/screening) : m_pm25_XX
#      35.5 USG · 55.5 Unhealthy · 125.5 (haut Unhealthy) ; 15/25 aussi en screening sub-journalier
#  - Moyenne 24 h glissante (référence EXPOSITION) : m_pm25_XX_24h
#      15 = OMS AQG 24h · 25 = valeur limite AAQD 2030 (24h)
PM25_NOWCAST = [15.0, 25.0, 35.5, 55.5, 125.5]
PM25_24H     = [15.0, 25.0]
WBGT_PRIMARY, O3_PRIMARY, PM25_PRIMARY = 28.0, 180.0, 25.0


def _tag(thr):
    """25.0->'25', 55.5->'555', 125.5->'1255' (évite le '.0' parasite)."""
    return str(thr).replace(".0", "").replace(".", "")


def nowcast_pm(conc, n=12):
    """NowCast PM (EPA) le long de 'time'. conc (time,lat,lon) en µg/m³.

    w = clip(min/max sur n h, 0.5, 1) ; NowCast = Σ w^age·c / Σ w^age,
    age 0 = heure courante. Fenêtres partielles gérées en début de série.
    """
    win = conc.rolling(time=n, min_periods=1).construct("w")   # w: 0=ancien … n-1=courant
    cmax = win.max("w")
    cmin = win.min("w")
    w = (cmin / cmax).where(cmax > 0, 0.0).clip(0.5, 1.0)
    age = xr.DataArray(np.arange(n)[::-1], dims="w")           # n-1 … 0 (courant)
    weights = w ** age
    valid = win.notnull()
    num = (weights * win.where(valid, 0.0)).sum("w")
    den = (weights * valid).sum("w")
    return (num / den).where(den > 0)


def main():
    ds = xr.open_dataset(snakemake.input[0])                    # noqa: F821
    land = ds["wbgt_sun"].notnull()                             # domaine terrestre

    def L(da):  # restreint à la terre
        return da.where(land)

    nc = nowcast_pm(ds["pm2p5_conc"])
    pm24 = ds["pm2p5_conc"].rolling(time=24, min_periods=18).mean()   # 24 h glissant (>=75% de données)
    o3 = ds["o3_conc"]

    out = xr.Dataset()
    out["nowcast_pm25"] = L(nc).assign_attrs(units="µg m-3", long_name="NowCast PM2.5")
    out["pm25_24h"] = L(pm24).assign_attrs(units="µg m-3", long_name="PM2.5 moyenne 24 h glissante")

    for thr in WBGT_THRESH:
        k = int(thr)
        out[f"m_wbgtsun_{k}"]   = L((ds["wbgt_sun"]   >= thr)).astype("float32")
        out[f"m_wbgtshade_{k}"] = L((ds["wbgt_shade"] >= thr)).astype("float32")
    for thr in O3_THRESH:
        out[f"m_o3_{int(thr)}"] = L((o3 >= thr)).astype("float32")
    for thr in PM25_NOWCAST:                                    # NowCast (sub-journalier)
        out[f"m_pm25_{_tag(thr)}"] = L((nc >= thr)).astype("float32")
    for thr in PM25_24H:                                        # moyenne 24 h (exposition OMS/AAQD)
        out[f"m_pm25_{_tag(thr)}_24h"] = L((pm24 >= thr)).astype("float32")

    # combo principal + L(x,t)
    mw = ds["wbgt_sun"] >= WBGT_PRIMARY
    mo = o3 >= O3_PRIMARY
    mp = nc >= PM25_PRIMARY
    out["unadvised_primary"] = L((mw | mo | mp)).astype("float32")

    nb = mw.astype("int8") + mo.astype("int8") + mp.astype("int8")
    Lc = xr.where(nb >= 2, 4,                     # Multi
          xr.where(mw, 1,                          # WBGT
           xr.where(mo, 2,                         # O3
            xr.where(mp, 3, 0))))                  # PM / None
    out["L_primary"] = L(Lc).astype("float32").assign_attrs(
        flag_values="0 None,1 WBGT,2 O3,3 PM,4 Multi")

    enc = {v: {"zlib": True, "complevel": 4} for v in out.data_vars}
    out.to_netcdf(snakemake.output[0], encoding=enc)            # noqa: F821
    print("masks :", list(out.data_vars))
    # petit récap : fraction terre déconseillée au pic
    up = out["unadvised_primary"]
    frac = float(up.max("time").mean().values) * 100
    print(f"part du domaine terrestre déconseillée à un moment (combo principal) ≈ {frac:.0f}%")


if __name__ == "__main__":
    main()
