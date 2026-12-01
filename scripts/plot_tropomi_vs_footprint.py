#!/usr/bin/env python
"""REVISION AQAH — Fig. 3 : independent plume check, TROPOMI UV Aerosol Index + CAMS fire-tracer plume.

The GeoTIFF exported from the Copernicus Browser can be either
  * an RGB rendering (jet palette over [UVAI_MIN, UVAI_MAX]) -> inverted back to UVAI, or
  * a single-band 32-bit float "analytical" export -> used as is.
UVAI_MIN / UVAI_MAX must match the display range of the Browser visualisation script
(params uvai_min / uvai_max in the Snakefile). Default Sentinel Hub / CDSE script for
AER_AI_340_380: minVal = -1, maxVal = 5, ColorRampVisualizer.createBlueRed
(https://custom-scripts.sentinel-hub.com/sentinel-5p/aer-ai-340-380/script.js).
If unknown, set them to None: the colour bar is then labelled as a relative scale.
Values outside [min, max] are saturated in the rendering, so the scale is shown with arrows.
"""
import numpy as np, xarray as xr, tifffile, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D

EXTENT = [-2.5, 6.5, 42.0, 46.9]
FIRES = {"Saumos": (44.92, -0.99), "Biscarrosse": (44.40, -1.16)}
CITIES = {"Bordeaux": (44.84, -0.58), "Toulouse": (43.60, 1.44), "Montpellier": (43.61, 3.88),
          "Limoges": (45.83, 1.26), "Poitiers": (46.58, 0.34)}
FS = 7.0
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": FS})


def read_uvai(path, vmin, vmax):
    pg = tifffile.TiffFile(path).pages[0]
    arr = pg.asarray().astype(float)
    tg = {t.name: t.value for t in pg.tags}
    sx, sy = tg["ModelPixelScaleTag"][:2]
    X, Y = tg["ModelTiepointTag"][3:5]
    H, W = arr.shape[:2]
    ext = [X, X + W * sx, Y - H * sy, Y]
    if arr.ndim == 3 and arr.shape[2] >= 3:              # RGB rendering -> invert jet
        rgb = arr[..., :3]
        if rgb.max() > 1.5:
            rgb = rgb / 255.0
        lut = matplotlib.colormaps["jet"](np.linspace(0, 1, 512))[:, :3]
        flat = rgb.reshape(-1, 3)
        idx = np.empty(len(flat), dtype=int)
        for i in range(0, len(flat), 20000):
            d = ((flat[i:i + 20000, None, :] - lut[None]) ** 2).sum(-1)
            idx[i:i + 20000] = d.argmin(1)
        t = (idx / 511.0).reshape(H, W)
        val = t if vmin is None else vmin + t * (vmax - vmin)
        relative = vmin is None
    else:                                                 # analytical float export
        val = arr if arr.ndim == 2 else arr[..., 0]
        relative = False
    return val, ext, relative


def main():
    sm = snakemake                                                     # noqa: F821
    day = sm.params.day
    vmin = getattr(sm.params, "uvai_min", None)
    vmax = getattr(sm.params, "uvai_max", None)
    uv, ext, relative = read_uvai(sm.input.uvai, vmin, vmax)

    al = xr.open_dataset(sm.input.aligned).sel(time=f"{day}T12:00")
    lat, lon = al["latitude"].values, al["longitude"].values
    trac = np.nan_to_num(al["pmwf_conc"].values)

    import cartopy.crs as ccrs, cartopy.feature as cfeature
    proj = ccrs.PlateCarree()
    fig = plt.figure(figsize=(5.15, 3.45))
    ax = fig.add_axes([0.085, 0.22, 0.89, 0.76], projection=proj)
    ax.set_extent(EXTENT, crs=proj)
    H, W = uv.shape
    xs = np.linspace(ext[0], ext[1], W + 1); ys = np.linspace(ext[3], ext[2], H + 1)
    cmap = matplotlib.colormaps["jet"]
    im = ax.pcolormesh(xs, ys, uv, cmap=cmap, vmin=(0 if relative else vmin),
                       vmax=(1 if relative else vmax), transform=proj, zorder=1, rasterized=True)
    ax.add_feature(cfeature.COASTLINE.with_scale("10m"), lw=0.7, edgecolor="white", zorder=4)
    ax.add_feature(cfeature.BORDERS.with_scale("10m"), lw=0.5, ls=":", edgecolor="white", zorder=4)
    gl = ax.gridlines(draw_labels=True, lw=0.3, color="white", alpha=0.5)
    gl.top_labels = gl.right_labels = False
    gl.xlabel_style = gl.ylabel_style = {"size": FS - 0.5}

    ax.contour(lon, lat, trac, levels=[2], colors=["white"], linewidths=[1.1], linestyles="--",
               transform=proj, zorder=5)
    ax.contour(lon, lat, trac, levels=[30], colors=["#ff00ff"], linewidths=[1.8], transform=proj, zorder=5)
    halo = [pe.withStroke(linewidth=1.8, foreground="black")]
    for n, (la, lo) in FIRES.items():
        ax.plot(lo, la, "^", ms=8, color="#ff2d2d", mec="k", mew=0.7, transform=proj, zorder=6)
    for n, (la, lo) in CITIES.items():
        ax.plot(lo, la, "o", ms=3, color="w", mec="k", mew=0.5, transform=proj, zorder=6)
        ax.text(lo + 0.08, la + 0.05, n, fontsize=FS, color="white", path_effects=halo, transform=proj, zorder=6)
    ax.legend(handles=[Line2D([], [], color="#ff00ff", lw=1.8, label="CAMS fire tracer ≥ 30 µg m⁻³ (plume core)"),
                       Line2D([], [], color="white", lw=1.1, ls="--", label="CAMS fire tracer ≥ 2 µg m⁻³ (gating threshold)"),
                       Line2D([], [], marker="^", color="#ff2d2d", mec="k", lw=0, ms=7, label="Saumos and Biscarrosse fires")],
              fontsize=FS - 0.5, loc="lower left", framealpha=0.92, facecolor="#f2f2f2")

    cax = fig.add_axes([0.25, 0.12, 0.50, 0.032])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend=("neither" if relative else "both"))
    if relative:
        cb.set_ticks([0, 1]); cb.set_ticklabels(["low", "high"])
        cb.set_label("TROPOMI UV Aerosol Index (340/380 nm), relative scale", fontsize=FS)
    else:
        cb.set_label("TROPOMI UV Aerosol Index (340/380 nm)", fontsize=FS)
    cb.ax.tick_params(labelsize=FS - 0.5)
    fig.savefig(sm.output.fig, dpi=300)
    print("->", sm.output.fig)


if __name__ == "__main__":
    main()
