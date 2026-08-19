#!/usr/bin/env python
"""Controle panache independant : overlay georeference UVAI TROPOMI + empreinte CAMS.
Lit un GeoTIFF AER_AI (EPSG:4326, exporte du Copernicus Browser) et superpose
l'empreinte CAMS plume-gated du meme jour. Snakemake I/O ou standalone.
"""
import numpy as np, xarray as xr, tifffile, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
try:
    import cartopy.crs as ccrs, cartopy.feature as cfeature
    _CARTO=True
except Exception:
    _CARTO=False

# ---- CONFIG (ou via snakemake) ----
ALIGNED = "data/interim/aligned.nc"
UVAI_TIF = "data/raw/tropomi/uvai_2026-07-26.tiff"   # GeoTIFF EPSG:4326
DAY = "2026-07-26"
EXTENT = [-2.5, 6.5, 42.0, 46.9]
OUT = "data/interim/fig2_tropomi.png"
FIRES = {"Saumos": (44.92, -0.99), "Biscarrosse": (44.40, -1.16)}
CITIES = {"Bordeaux": (44.84, -0.58), "Toulouse": (43.60, 1.44), "Montpellier": (43.61, 3.88),
          "Limoges": (45.83, 1.26), "Poitiers": (46.58, 0.34)}

def read_uvai(path):
    pg = tifffile.TiffFile(path).pages[0]; rgb = pg.asarray().astype(float)
    if rgb.max() > 1.5: rgb = rgb/255.0
    rgb = np.clip(rgb, 0, 1)
    tg = {t.name: t.value for t in pg.tags}; ps = tg["ModelPixelScaleTag"]; tp = tg["ModelTiepointTag"]
    sx, sy = ps[0], ps[1]; X, Y = tp[3], tp[4]; H, W = rgb.shape[:2]
    return rgb, [X, X+W*sx, Y-H*sy, Y]

def main(aligned=ALIGNED, uvai=UVAI_TIF, day=DAY, out=OUT):
    try:
        sm = snakemake                                                # noqa: F821
        aligned, uvai, out = sm.input.aligned, sm.input.uvai, sm.output.fig
        day = sm.params.day
    except NameError:
        pass
    rgb, ext = read_uvai(uvai)
    al = xr.open_dataset(aligned).sel(time=day); lat, lon = al["latitude"].values, al["longitude"].values
    land = np.isfinite(al["pm2p5_conc"].isel(time=0)).values; pm = al["pm2p5_conc"]; plume = (al["pmwf_conc"] >= 2.0)
    fp = {t: (((pm >= t) & plume).any("time").values.astype(float)) for t in (25, 50)}
    for t in fp: fp[t][~land] = 0
    def deco(ax):
        for _, (la, lo) in FIRES.items(): ax.plot(lo, la, "^", ms=11, color="#ff2d2d", mec="k", mew=.7, zorder=6)
        for n, (la, lo) in CITIES.items():
            ax.plot(lo, la, "o", ms=3, color="k", zorder=6); ax.text(lo+.08, la+.05, n, fontsize=8, zorder=6)
        ax.set_xlim(EXTENT[:2]); ax.set_ylim(EXTENT[2:]); ax.set_aspect(1/np.cos(np.deg2rad(44.5)))
    # traceur CAMS a l'heure du passage (~12 UTC) : forme du panache
    trac = al["pmwf_conc"].sel(time=f"{day}T12:00").values

    fig = plt.figure(figsize=(8.6, 6.8))
    if _CARTO:
        proj = ccrs.PlateCarree(); ax = fig.add_axes([.08, .08, .88, .86], projection=proj)
        ax.set_extent(EXTENT, crs=proj); mk = dict(transform=proj)
        ax.imshow(rgb, extent=ext, origin="upper", transform=proj, zorder=1)
        ax.add_feature(cfeature.COASTLINE.with_scale("10m"), lw=.7, edgecolor="white", zorder=4)
        ax.add_feature(cfeature.BORDERS.with_scale("10m"), lw=.5, ls=":", edgecolor="white", zorder=4)
        gl = ax.gridlines(draw_labels=True, lw=.3, color="white", alpha=.4); gl.top_labels = gl.right_labels = False
    else:
        ax = fig.add_axes([.10, .10, .86, .84]); ax.imshow(rgb, extent=ext, origin="upper", zorder=1)
        ax.set_xlim(EXTENT[:2]); ax.set_ylim(EXTENT[2:]); ax.set_aspect(1/np.cos(np.deg2rad(44.5)))
        ax.set_xlabel("longitude (°E)"); ax.set_ylabel("latitude (°N)"); mk = {}
    ax.contour(lon, lat, np.nan_to_num(trac), levels=[2, 30], colors=["#00e5ff", "#ff00ff"],
               linewidths=[1.5, 2.2], zorder=5, **mk)
    for n, (la, lo) in FIRES.items(): ax.plot(lo, la, "^", ms=12, color="#ff2d2d", mec="k", mew=.7, zorder=6, **mk)
    for n, (la, lo) in CITIES.items():
        ax.plot(lo, la, "o", ms=3.5, color="w", mec="k", mew=.5, zorder=6, **mk)
        ax.text(lo+.09, la+.05, n, fontsize=9, color="white", zorder=6,
                path_effects=[__import__("matplotlib.patheffects", fromlist=["withStroke"]).withStroke(linewidth=1.6, foreground="black")], **mk)
    ax.legend(handles=[Line2D([], [], color="#ff00ff", lw=2.2, label="CAMS fire tracer ≥ 30 (plume core)"),
                       Line2D([], [], color="#00e5ff", lw=1.5, label="CAMS fire tracer ≥ 2 (gating outline)"),
                       Line2D([], [], marker="^", color="#ff2d2d", mec="k", lw=0, ms=10, label="fires")],
              fontsize=8, loc="lower left", framealpha=.92)
    ax.set_title(f"TROPOMI UV Aerosol Index + CAMS fire-tracer plume — {day}, ~12 UTC", fontsize=10.5)
    fig.savefig(out, dpi=150, bbox_inches="tight"); print("->", out)

if __name__ == "__main__": main()
