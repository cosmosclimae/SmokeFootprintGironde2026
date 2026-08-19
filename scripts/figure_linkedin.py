"""Figure LinkedIn — diptyque 'ce qui a brûlé' vs 'ce qu'on a respiré', même échelle.
Carré 1:1. Sans jargon, gros contrastes. Sortie : fig_linkedin.png
"""
import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

EXTENT = [-2.5, 6.5, 42.0, 47.5]
FIRES = {"Saumos": (44.92, -0.99), "Biscarrosse": (44.40, -1.16)}
CITIES = {"Bordeaux": (44.84, -0.58), "Toulouse": (43.60, 1.44),
          "Montpellier": (43.61, 3.88), "Limoges": (45.83, 1.26)}


def carto_ok():
    try:
        import cartopy.feature as cfeature
        list(cfeature.COASTLINE.with_scale("10m").geometries())
        return True
    except Exception:
        return False


def basemap(ax, proj):
    if proj is not None:
        import cartopy.feature as cfeature
        ax.set_extent(EXTENT, crs=proj)
        ax.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor="#dbe7f0", zorder=0)
        ax.add_feature(cfeature.LAND.with_scale("10m"), facecolor="#f4f1ea", zorder=0)
        ax.add_feature(cfeature.COASTLINE.with_scale("10m"), lw=.5, zorder=6)
        ax.add_feature(cfeature.BORDERS.with_scale("10m"), lw=.4, ls=":", zorder=6)
    else:
        ax.set_aspect(1 / np.cos(np.deg2rad(44.7)))
        ax.set_xlim(EXTENT[0], EXTENT[1]); ax.set_ylim(EXTENT[2], EXTENT[3])
        ax.set_facecolor("#dbe7f0")
    ax.set_xticks([]); ax.set_yticks([])


def cities(ax, kw):
    for n, (la, lo) in CITIES.items():
        ax.plot(lo, la, "o", ms=3, color="#333", zorder=9, **kw)
        ax.text(lo + .1, la + .05, n, fontsize=8.5, color="#333", zorder=9, **kw)


def main(masks, out):
    mk = xr.open_dataset(masks).sel(time=slice("2026-07-25", "2026-07-31"))
    lat, lon = mk["latitude"], mk["longitude"]

    use = carto_ok()
    if use:
        import cartopy.crs as ccrs
        proj = ccrs.PlateCarree(); pk = dict(projection=proj)
    else:
        proj = None; pk = {}
    kw = dict(transform=proj) if proj is not None else {}

    fig = plt.figure(figsize=(9, 9), facecolor="white")
    fig.suptitle("Le feu qu'on voit n'est pas le danger qu'on respire",
                 fontsize=18, weight="bold", y=.965, color="#111")
    axL = fig.add_axes([.04, .13, .44, .74], **pk)
    axR = fig.add_axes([.52, .13, .44, .74], **pk)

    # gauche : ce qui a brûlé
    basemap(axL, proj)
    for n, (la, lo) in FIRES.items():
        axL.plot(lo, la, marker="*", ms=26, color="crimson", mec="k", mew=.8, zorder=10, **kw)
    cities(axL, kw)
    axL.set_title("CE QUI A BRÛLÉ", fontsize=14, weight="bold", color="crimson", pad=8)
    axL.text(.5, -.05, "340 km²", transform=axL.transAxes, ha="center", va="top",
             fontsize=21, weight="bold", color="crimson")

    # droite : ce qu'on a respiré
    basemap(axR, proj)
    lay = xr.zeros_like((mk["m_pm25_25"] == 1).any("time"), dtype=float)
    for i, v in enumerate(["m_pm25_25", "m_pm25_555"], start=1):
        lay = xr.where((mk[v] == 1).any("time"), i, lay)
    land = mk["m_wbgtsun_28"].notnull().any("time")
    lay = lay.where(land & (lay > 0))
    cmap = ListedColormap(["#7fb0d6", "#08306b"])
    axR.pcolormesh(lon, lat, lay, cmap=cmap, norm=BoundaryNorm([.5, 1.5, 2.5], cmap.N),
                   shading="auto", zorder=3, **kw)
    for n, (la, lo) in FIRES.items():
        axR.plot(lo, la, marker="*", ms=15, color="crimson", mec="k", mew=.6, zorder=10, **kw)
    cities(axR, kw)
    axR.set_title("CE QU'ON A RESPIRÉ", fontsize=14, weight="bold", color="#08306b", pad=8)
    axR.text(.5, -.05, "158 000 km²", transform=axR.transAxes, ha="center", va="top",
             fontsize=21, weight="bold", color="#08306b")

    fig.text(.5, .07, "La fumée a rendu l'air déconseillé au sport sur une zone",
             ha="center", fontsize=11.5, color="#222")
    fig.text(.5, .045, "des CENTAINES de fois plus grande que le feu — "
             "jusqu'à Limoges, Poitiers, Montpellier, à 150 km des flammes.",
             ha="center", fontsize=11.5, color="#222")
    fig.text(.985, .008, "CosmosClimae · feux Saumos & Biscarrosse, juil. 2026 · PM2.5 CAMS",
             ha="right", fontsize=7.5, color="#999")

    fig.savefig(out, dpi=120, facecolor="white")
    print("écrit:", out)


if __name__ == "__main__":
    import sys
    main(sys.argv[1], sys.argv[2])
