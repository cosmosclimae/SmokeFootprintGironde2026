"""Brique 2/5 — WBGT horaire (ombre & soleil) depuis ERA5-Land.

Tw : Stull (2011).   Tg : Hajizadeh et al. (2017), régression Tg ~ SR, Ta, RH.
WBGT_ombre  = 0.7*Tw + 0.3*Ta            (pas de charge solaire : Tg -> Ta)
WBGT_soleil = 0.7*Tw + 0.2*Tg + 0.1*Ta   (globe Hajizadeh)

Le bracket ombre/soleil encadre l'incertitude radiative (le rayonnement
ERA5-Land ne résout pas l'atténuation par la fumée : cf. plan v2).
"""
import numpy as np
import xarray as xr


# =====================================================================
# Coefficients Hajizadeh et al. (2017), Eq. (3) — Tg = C0 + C_SR*SR + C_Ta*Ta + C_RH*RH
#   Tg = 0.01498*rsds + 1.184*tas - 0.0789*hurs - 2.739
#   SR en W/m², Ta en °C, RH en %, Tg en °C.
# =====================================================================
HAJIZADEH = dict(C0=-2.739, C_SR=0.01498, C_Ta=1.184, C_RH=-0.0789)


def globe_temperature_hajizadeh(sr, ta, rh, coef=HAJIZADEH):
    if any(v is None for v in coef.values()):
        raise ValueError(
            "Coefficients Hajizadeh non renseignés : remplis HAJIZADEH "
            "(C0, C_SR, C_Ta, C_RH) avec ceux de ton implémentation."
        )
    return coef["C0"] + coef["C_SR"] * sr + coef["C_Ta"] * ta + coef["C_RH"] * rh


def rh_from_t_td(ta_c, td_c):
    """Humidité relative (%) via Magnus (August-Roche-Magnus, WMO)."""
    es = lambda t: 6.112 * np.exp(17.62 * t / (243.12 + t))   # hPa
    return (100.0 * es(td_c) / es(ta_c)).clip(0.0, 100.0)


def wet_bulb_stull(ta_c, rh):
    """Bulbe humide (°C) — Stull (2011). Ta en °C, RH en %. atan en radians.
    Valide RH ~5-99 %, Ta ~ -20..50 °C, pression proche du niveau de la mer."""
    return (
        ta_c * np.arctan(0.151977 * np.sqrt(rh + 8.313659))
        + np.arctan(ta_c + rh)
        - np.arctan(rh - 1.676331)
        + 0.00391838 * rh ** 1.5 * np.arctan(0.023101 * rh)
        - 4.686035
    )


def deaccumulate_ssrd(ssrd):
    """J/m² cumulés depuis 00 UTC (reset quotidien) -> flux moyen horaire W/m².

    Piège de minuit : le pas à 00:00 porte le CUMUL de la veille [00->24],
    donc la simple différence est fausse à 01:00 (grand négatif). On force
    la valeur brute à 01:00 UTC (1re heure de la fenêtre) ; 00:00 est, lui,
    correctement traité par la différence (heure 23->24 de la veille).
    Convention : flux affecté à l'heure qui SE TERMINE à l'horodatage.
    """
    hour = ssrd["time"].dt.hour
    diff = ssrd - ssrd.shift(time=1)          # correct sauf à 01:00
    hourly_J = xr.where(hour == 1, ssrd, diff)
    hourly_J = hourly_J.clip(min=0.0)         # noise / artefact de reset
    rsds = hourly_J / 3600.0                  # J m-2 (par heure) -> W m-2
    # borne de début de série -> 0, mais on garde le masque mer (NaN sur mer)
    return rsds.fillna(0.0).where(ssrd.notnull())


def load_era5land(paths):
    """Ouvre + concatène les fichiers mensuels, normalise temps/dims."""
    dsets = []
    for p in paths:
        d = xr.open_dataset(p)
        if "valid_time" in d.variables or "valid_time" in d.dims:
            d = d.rename({"valid_time": "time"})
        for extra in ("number", "expver"):
            if extra in d.dims:
                d = d.isel({extra: 0}, drop=True)
        dsets.append(d)
    ds = xr.concat(dsets, dim="time") if len(dsets) > 1 else dsets[0]
    return ds.sortby("time")


def main():
    paths = list(snakemake.input)                       # noqa: F821
    out   = snakemake.output[0]                          # noqa: F821
    ds = load_era5land(paths)

    ta_c = ds["t2m"] - 273.15                            # K -> °C
    td_c = ds["d2m"] - 273.15
    rh   = rh_from_t_td(ta_c, td_c)
    tw   = wet_bulb_stull(ta_c, rh)
    rsds = deaccumulate_ssrd(ds["ssrd"])                 # W/m²
    tg   = globe_temperature_hajizadeh(rsds, ta_c, rh)   # °C
    # Hajizadeh est calée de jour (rsds>=10 W/m²) ; la nuit elle extrapole à
    # Tg < Ta (globe plus froid que l'air, non physique). On borne Tg >= Ta :
    # de nuit Tg->Ta (WBGT soleil = ombre), de jour Tg > Ta.
    tg   = xr.where(tg < ta_c, ta_c, tg)

    wbgt_shade = 0.7 * tw + 0.3 * ta_c
    wbgt_sun   = 0.7 * tw + 0.2 * tg + 0.1 * ta_c

    res = xr.Dataset(
        {
            "wbgt_shade": wbgt_shade.assign_attrs(units="degC", long_name="WBGT ombre"),
            "wbgt_sun":   wbgt_sun.assign_attrs(units="degC", long_name="WBGT plein soleil"),
            # QC / réutilisation aval :
            "ta":   ta_c.assign_attrs(units="degC"),
            "tw":   tw.assign_attrs(units="degC"),
            "tg":   tg.assign_attrs(units="degC"),
            "rh":   rh.assign_attrs(units="%"),
            "rsds": rsds.assign_attrs(units="W m-2", long_name="rayonnement solaire horaire"),
        }
    )
    enc = {v: {"zlib": True, "complevel": 4} for v in res.data_vars}
    res.to_netcdf(out, encoding=enc)


if __name__ == "__main__":
    main()
