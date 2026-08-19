"""Brique 3, étape 1 — RÉALIGNEMENT.

Met le CAMS (O3, PM2.5, PM10, pm10_wildfire) sur la grille WBGT (ERA5-Land 0,1°)
et sur les mêmes heures, puis fusionne tout dans un seul dataset co-localisé.

Robuste aux fichiers CAMS du nouvel ADS : l'axe temps peut s'appeler `time`
(float, non décodé) OU `valid_time` (datetime64) — on prend toujours celui en
datetime64.

Sortie : data/interim/aligned.nc
"""
import numpy as np
import xarray as xr


def _decode_time(ds):
    """Décode une coord temporelle numérique.

    Gère (1) le CF standard "<unit> since <ref>" et (2) la convention CAMS
    non-CF : units="hours" + date de référence dans long_name ("... from YYYYMMDD").
    """
    import re
    unit_map = {"hours": "h", "hour": "h", "h": "h", "days": "D", "day": "D",
                "minutes": "min", "minute": "min", "seconds": "s", "second": "s"}
    for name in ("valid_time", "time"):
        if name not in ds.coords:
            continue
        t = ds[name]
        if np.issubdtype(t.dtype, np.datetime64):
            continue
        units = str(t.attrs.get("units") or t.encoding.get("units") or "").strip().lower()
        cal = t.attrs.get("calendar") or t.encoding.get("calendar") or "standard"
        vals = np.asarray(t.values)
        # (1) CF standard : "<unit> since <ref>"
        if "since" in units:
            try:
                dec = xr.coding.times.decode_cf_datetime(vals, units, cal)
                ds = ds.assign_coords({name: (t.dims, dec)})
                continue
            except Exception:
                pass
        # (2) convention CAMS : units simple + réf dans long_name "... from YYYYMMDD"
        long_name = str(t.attrs.get("long_name", ""))
        m = re.search(r"from\s*(\d{8})", long_name, re.I) or re.search(r"(\d{8})", long_name)
        if m and units in unit_map:
            ref = np.datetime64(
                f"{m.group(1)[:4]}-{m.group(1)[4:6]}-{m.group(1)[6:8]}", "ns"
            )
            import pandas as pd
            dec = ref + pd.to_timedelta(vals, unit=unit_map[units]).to_numpy()
            ds = ds.assign_coords({name: (t.dims, dec)})
            continue
    return ds


def _time_coord(ds):
    """Nom de la coordonnée temporelle réelle (datetime64)."""
    cand = [c for c in ds.coords if np.issubdtype(ds[c].dtype, np.datetime64)]
    for pref in ("valid_time", "time"):
        if pref in cand:
            return pref
    return cand[0] if cand else None


def normalize(ds):
    """Uniformise coords (latitude/longitude/time datetime) et vire les dims parasites."""
    ren = {}
    if "lat" in ds.coords and "latitude" not in ds.coords:
        ren["lat"] = "latitude"
    if "lon" in ds.coords and "longitude" not in ds.coords:
        ren["lon"] = "longitude"
    if ren:
        ds = ds.rename(ren)

    # convention longitude : CAMS est souvent en 0..360 -> ramener en -180..180,
    # sinon l'interp sur les longitudes négatives (ouest) renvoie NaN.
    if "longitude" in ds.coords and float(ds["longitude"].max()) > 180.0:
        ds = ds.assign_coords(longitude=(((ds["longitude"] + 180.0) % 360.0) - 180.0))

    # dims singleton parasites
    for d in ("level", "number", "forecast_period"):
        if d in ds.dims and ds.sizes[d] == 1:
            ds = ds.isel({d: 0}, drop=True)

    # axe temps = LA coord datetime64 (décodage CF si nécessaire)
    ds = _decode_time(ds)
    tname = _time_coord(ds)
    if tname is None:
        t = ds["time"] if "time" in ds.coords else None
        diag = (f"dtype={t.dtype}, attrs={dict(t.attrs)}, "
                f"vals[:3]={np.asarray(t.values)[:3]}") if t is not None else "pas de 'time'"
        raise ValueError(f"Temps non décodable. Coords={list(ds.coords)} ; {diag}")
    if tname != "time":
        dim = ds[tname].dims[0]
        if dim != tname:                       # valid_time est une coord sur la dim 'time'
            ds = ds.swap_dims({dim: tname})
        if "time" in ds.coords:                # vire l'ancien 'time' (float)
            ds = ds.drop_vars("time", errors="ignore")
        ds = ds.rename({tname: "time"})

    # coords scalaires résiduelles
    for c in ("level", "number", "expver", "forecast_reference_time"):
        if c in ds.coords and c not in ds.dims:
            ds = ds.drop_vars(c, errors="ignore")

    return ds.sortby("latitude").sortby("longitude").sortby("time")


def main():
    wbgt = normalize(xr.open_dataset(snakemake.input.wbgt))          # noqa: F821
    cams_files = list(snakemake.input.cams)                           # noqa: F821
    tgt_lat, tgt_lon = wbgt["latitude"], wbgt["longitude"]

    cams_regridded = []
    for f in cams_files:
        c = normalize(xr.open_dataset(f))
        c = c.interp(latitude=tgt_lat, longitude=tgt_lon, method="linear")
        c = c.assign_coords(latitude=tgt_lat, longitude=tgt_lon)      # coords identiques
        cams_regridded.append(c)
    cams = xr.merge(cams_regridded, compat="override")

    # intersection temporelle explicite (évite xr.align et ses promotions de dtype)
    common = np.intersect1d(wbgt["time"].values, cams["time"].values)
    if common.size == 0:
        raise ValueError("Aucune heure commune WBGT/CAMS — vérifie les fenêtres temporelles.")
    wbgt = wbgt.sel(time=common)
    cams = cams.sel(time=common)

    out = xr.merge([wbgt, cams], compat="override", join="override")
    enc = {v: {"zlib": True, "complevel": 4} for v in out.data_vars}
    out.to_netcdf(snakemake.output[0], encoding=enc)                 # noqa: F821
    print("aligné :", dict(out.sizes))
    print("variables :", list(out.data_vars))


if __name__ == "__main__":
    main()
