"""Brique 5 — FIGURES papier (anglais, sans titres ; titres -> captions du manuscrit).

REVISION AQAH (lisibilite, R2.6 / R4.6) : toutes les figures sont dessinees a leur taille
d'impression (pleine largeur Springer, 174 mm ~ 6.85 in) avec des polices >= 7 pt.
  fig1 : empreinte de depassement (ever-exceeded), plume-associated, EAQI horaire + locator
  fig2 : structure diurne (heat only / smoke only / both / any)
  fig3 : etat journalier dominant par maille, seuils PM2.5 > 15 / 25 / 50
  fig4 : comparaison stations (pics, scores, sequences meme jour)
(numerotation du manuscrit revise : Fig. 2, 4, 5, 6 ; Fig. 1 = workflow, Fig. 3 = TROPOMI)
"""
import numpy as np, xarray as xr, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D

FS = 7.0
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": FS, "axes.labelsize": FS,
                     "xtick.labelsize": FS - 0.5, "ytick.labelsize": FS - 0.5, "legend.fontsize": FS - 0.5})
FULL_W = 5.15   # REVISION AQAH: \textwidth de sn-jnl en mode soumission (372 pt)

CITIES = {"Bordeaux": (44.84, -0.58), "Toulouse": (43.60, 1.44),
          "Montpellier": (43.61, 3.88), "Limoges": (45.83, 1.26), "Poitiers": (46.58, 0.34)}
FIRES = {"Saumos": (44.92, -0.99), "Biscarrosse": (44.40, -1.16)}
EXTENT = [-2.5, 6.5, 42.0, 47.5]
HEAT_THR = 28.0
SMOKE_THR = [15.0, 25.0, 50.0]
SMOKE_LAB = {15.0: "EEA Moderate", 25.0: "intermediate", 50.0: "EEA Poor"}
GATE = 2.0
C_HEAT, C_SMOKE, C_BOTH = "#e8703a", "#3a6ea8", "#7d3c98"
HALO = [pe.withStroke(linewidth=1.5, foreground="white")]


def carto_ax(fig, rect, labels=("left", "bottom"), scale="10m"):
    import cartopy.crs as ccrs, cartopy.feature as cfeature
    proj = ccrs.PlateCarree()
    ax = fig.add_axes(rect, projection=proj)
    ax.set_extent(EXTENT, crs=proj)
    ax.add_feature(cfeature.OCEAN.with_scale(scale), facecolor="#dbe8f1", zorder=0)
    ax.add_feature(cfeature.LAND.with_scale(scale), facecolor="#f4f2ec", zorder=0)
    ax.add_feature(cfeature.COASTLINE.with_scale(scale), lw=0.5, zorder=6)
    ax.add_feature(cfeature.BORDERS.with_scale(scale), lw=0.4, ls=":", zorder=6)
    gl = ax.gridlines(draw_labels=True, lw=0.3, color="#bbbbbb", alpha=0.6,
                      xlocs=[-2, 0, 2, 4, 6], ylocs=[42, 43, 44, 45, 46, 47])
    gl.top_labels = gl.right_labels = False
    gl.left_labels = "left" in labels
    gl.bottom_labels = "bottom" in labels
    gl.xlabel_style = gl.ylabel_style = {"size": FS - 1}
    return ax, proj


def locator_inset(fig, rect):
    import cartopy.crs as ccrs, cartopy.feature as cfeature
    proj = ccrs.PlateCarree()
    ax = fig.add_axes(rect, projection=proj)
    ax.set_extent([-5.5, 9.5, 41.0, 51.5], crs=proj)
    ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor="#dbe8f1")
    ax.add_feature(cfeature.LAND.with_scale("50m"), facecolor="#eceeea")
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), lw=0.4)
    ax.add_feature(cfeature.BORDERS.with_scale("50m"), lw=0.4, ls=":")
    ax.add_patch(Rectangle((EXTENT[0], EXTENT[2]), EXTENT[1] - EXTENT[0], EXTENT[3] - EXTENT[2],
                           fill=False, ec="crimson", lw=1.2, zorder=5, transform=proj))
    return ax


def load_burned(paths):
    """Union simplifiee des polygones CEMS (EPSG:4326), lue une seule fois."""
    if not paths:
        return None
    try:
        import geopandas as gpd
        from shapely.ops import unary_union
        geoms = [gpd.read_file(p).to_crs("EPSG:3035").geometry.union_all() for p in paths]
        g = gpd.GeoSeries([unary_union(geoms).simplify(50)], crs="EPSG:3035").to_crs("EPSG:4326")
        return g.iloc[0]
    except Exception as e:
        print("burned polygons not drawn:", e)
        return None


def overlay(ax, proj, burned, cities=True, fs=FS - 0.5, fire_labels=True):
    if burned is not None:
        polys = burned.geoms if burned.geom_type.startswith("Multi") else [burned]
        for poly in polys:
            x, y = poly.exterior.xy
            ax.fill(list(x), list(y), facecolor="crimson", edgecolor="crimson", lw=0.8, alpha=0.75,
                    zorder=8, transform=proj)
    for n, (la, lo) in FIRES.items():
        ax.plot(lo, la, marker="^", ms=5, color="crimson", mec="k", mew=0.5, zorder=10, transform=proj)
        if fire_labels:
            ax.text(lo - 0.12, la + (0.12 if n == "Saumos" else -0.12), n, fontsize=fs, color="crimson",
                    weight="bold", ha="right", va="center", zorder=11, transform=proj, path_effects=HALO)
    if cities:
        for n, (la, lo) in CITIES.items():
            ax.plot(lo, la, "o", ms=2.5, color="black", zorder=9, transform=proj)
            ax.text(lo + 0.08, la + 0.06, n, fontsize=fs, zorder=9, transform=proj, path_effects=HALO)


def cell_area(lat):
    dl = float(abs(lat.values[1] - lat.values[0])); R = 6371.0
    a = (R ** 2) * np.deg2rad(dl) * np.abs(np.sin(np.deg2rad(lat.values + dl / 2)) - np.sin(np.deg2rad(lat.values - dl / 2)))
    return xr.DataArray(a, dims="latitude", coords={"latitude": lat})


def panel_label(ax, txt, x=0.0, y=1.02):
    ax.text(x, y, txt, transform=ax.transAxes, fontsize=FS + 0.5, weight="bold", va="bottom", ha="left")


def main():
    sm = snakemake                                                     # noqa: F821
    mk = xr.open_dataset(sm.input.masks)
    al = xr.open_dataset(sm.input.aligned)
    w0, w1 = getattr(sm.params, "start", None), getattr(sm.params, "end", None)
    if w0 and w1:
        mk = mk.sel(time=slice(w0, w1)); al = al.sel(time=slice(w0, w1))
    lat, lon = al["latitude"], al["longitude"]
    land = al["wbgt_sun"].notnull().any("time").values   # REVISION AQAH: ERA5-Land land cells (CAMS PM2.5 is also defined over sea)
    area = cell_area(lat)
    burned_km2 = float(getattr(sm.params, "burned_km2", 340.1))
    try:
        bpaths = list(sm.input.burned_poly)
    except Exception:
        bpaths = None
    burned = load_burned(bpaths)
    pm = al["pm2p5_conc"]; plume = al["pmwf_conc"] >= GATE

    # ---------------- fig1 : ever-exceeded footprint ----------------
    levels = [(15.0, "#c6dbef", "Moderate, > 15"), (50.0, "#4292c6", "Poor, > 50"), (90.0, "#08306b", "Very Poor, > 90")]
    fig = plt.figure(figsize=(FULL_W, 3.45))
    ax, proj = carto_ax(fig, [0.075, 0.05, 0.91, 0.93])
    lay = np.zeros(land.shape); handles = []
    for i, (thr, col, lab) in enumerate(levels, start=1):
        fp = ((pm > thr) & plume).any("time").values & land
        km2 = float((xr.DataArray(fp, dims=("latitude", "longitude"), coords={"latitude": lat, "longitude": lon}) * area).sum())
        lay = np.where(fp, i, lay)
        handles.append(Patch(fc=col, ec="none", label=f"{lab} µg m⁻³   (×{km2 / burned_km2:.0f})"))
    lay = np.where(land & (lay > 0), lay, np.nan)
    cmap = ListedColormap([c for _, c, _ in levels])
    ax.pcolormesh(lon, lat, lay, cmap=cmap, norm=BoundaryNorm(np.arange(0.5, 4, 1.0), cmap.N),
                  shading="auto", zorder=3, transform=proj, rasterized=True)
    overlay(ax, proj, burned)
    handles.append(Patch(fc="crimson", ec="crimson", alpha=0.75, label=f"burned area, {burned_km2:.0f} km² (CEMS)"))
    leg = ax.legend(handles=handles, loc="lower left", framealpha=1.0, borderpad=0.6,
                    title="Hourly PM$_{2.5}$ exceeded at least once\n(plume-associated; ×: multiple of burned area)",
                    title_fontsize=FS - 0.5)
    leg._legend_box.align = "left"
    leg.set_zorder(20)  # au-dessus du trait de cote et des frontieres (zorder 6)
    locator_inset(fig, [0.745, 0.705, 0.23, 0.26])
    fig.savefig(sm.output.fig1, dpi=300); plt.close(fig)

    # ---------------- fig2 : diurnal structure ----------------
    H = (al["wbgt_sun"] >= HEAT_THR).values; S = (pm > 50.0).values
    hour = al.time.dt.hour.values; A = land.sum()
    frac = lambda m: np.array([(m[hour == h] & land).sum() / ((hour == h).sum() * A) * 100 for h in range(24)])
    f_heat, f_smoke, f_both, f_any = frac(H & ~S), frac(S & ~H), frac(H & S), frac(H | S)
    fig, ax = plt.subplots(figsize=(3.6, 2.4), constrained_layout=True)
    ax.fill_between(range(24), f_any, color="#cccccc", alpha=0.6, lw=0, label="either hazard")
    ax.plot(range(24), f_heat, color=C_HEAT, lw=1.6, label="heat only")
    ax.plot(range(24), f_smoke, color=C_SMOKE, lw=1.6, label="smoke only")
    ax.plot(range(24), f_both, color=C_BOTH, lw=1.6, label="both, same cell-hour")
    ax.set_xlabel("hour of day (UTC; local time = UTC+2)"); ax.set_ylabel("land cells affected (%)")
    ax.set_xlim(0, 23); ax.set_xticks(range(0, 24, 3)); ax.set_ylim(bottom=0)
    ax.grid(alpha=0.25, lw=0.5); ax.legend(frameon=False, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(sm.output.fig2, dpi=300); plt.close(fig)

    # ---------------- fig3 : dominant daily state per cell ----------------
    cats = ListedColormap([C_HEAT, C_SMOKE, C_BOTH])
    day = al.time.dt.floor("D").values; days = np.unique(day)
    Hh = (al["wbgt_sun"] >= HEAT_THR)
    fig = plt.figure(figsize=(FULL_W, 1.85))
    w, gap, x0 = 0.30, 0.012, 0.06
    for k, thr in enumerate(SMOKE_THR):
        ax, proj = carto_ax(fig, [x0 + k * (w + gap), 0.20, w, 0.70],
                            labels=("left", "bottom") if k == 0 else ("bottom",), scale="50m")
        Sh = (pm > thr)
        nd_h = np.zeros(land.shape); nd_s = np.zeros(land.shape); nd_r = np.zeros(land.shape)
        for d in days:
            sel = day == d
            Hd = Hh.isel(time=sel).values.any(0); Sd = Sh.isel(time=sel).values.any(0)
            nd_h += (Hd & ~Sd); nd_s += (Sd & ~Hd); nd_r += (Hd & Sd)
        aff = (nd_h + nd_s + nd_r) > 0
        cls = np.full(land.shape, np.nan)
        cls[aff & (nd_h >= nd_s)] = 1
        cls[aff & (nd_s > nd_h)] = 2
        cls[nd_r > 0] = 3
        cls[~land] = np.nan
        ax.pcolormesh(lon, lat, cls, cmap=cats, norm=BoundaryNorm([0.5, 1.5, 2.5, 3.5], cats.N),
                      shading="auto", zorder=3, transform=proj, rasterized=True)
        overlay(ax, proj, burned, cities=False, fire_labels=False)
        panel_label(ax, f"({'abc'[k]}) > {int(thr)} µg m⁻³")
    fig.legend(handles=[Patch(fc=C_HEAT, label="heat only"),
                        Patch(fc=C_SMOKE, label="smoke only"),
                        Patch(fc=C_BOTH, label="both, same day"),
                        Line2D([], [], marker="^", color="crimson", mec="k", lw=0, ms=5, label="fires")],
               loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.01), handlelength=1.2, columnspacing=1.2)
    fig.savefig(sm.output.fig3, dpi=300); plt.close(fig)

    # ---------------- fig4 : station comparison ----------------
    v = pd.read_csv(sm.input.validation)
    c = pd.read_csv(sm.input.contingency)
    rs = pd.read_csv(sm.input.relay_stations)
    fig, (axa, axb, axc) = plt.subplots(1, 3, figsize=(FULL_W, 2.35), constrained_layout=True)
    axa.scatter(v["cams_max"], v["obs_max"], s=14, color="#2171b5", alpha=0.85, zorder=3, lw=0)
    mx = float(max(v["obs_max"].max(), v["cams_max"].max())) * 1.05
    axa.plot([0, mx], [0, mx], "k--", lw=0.8, label="1:1")
    for _, r in v.nlargest(3, "obs_max").iterrows():
        axa.annotate(str(r["station"]), (r["cams_max"], r["obs_max"]), fontsize=FS - 1,
                     xytext=(4, -1), textcoords="offset points", va="center")
    axa.set_xlabel("CAMS peak PM$_{2.5}$ (µg m⁻³)"); axa.set_ylabel("station peak PM$_{2.5}$ (µg m⁻³)")
    axa.set_xlim(0, mx); axa.set_ylim(0, mx); axa.set_aspect("equal")
    axa.legend(frameon=False, loc="lower right")
    panel_label(axa, "(a)")
    axb.plot(c["seuil"], c["POD"], "o-", color="#c0392b", ms=3.5, lw=1.2, label="POD")
    axb.plot(c["seuil"], c["CSI"], "s--", color="#2471a3", ms=3.5, lw=1.2, label="CSI")
    axb.plot(c["seuil"], c["FAR"], "^:", color="#7f8c8d", ms=3.5, lw=1.2, label="FAR")
    axb.set_xlabel("hourly threshold (µg m⁻³)"); axb.set_ylabel("score")
    axb.set_ylim(0, 1); axb.grid(alpha=0.25, lw=0.5); axb.legend(frameon=False, loc="upper right")
    panel_label(axb, "(b)")
    thr = rs["smoke_thr"].astype(int).astype(str); x = np.arange(len(thr)); bw = 0.38
    b1 = axc.bar(x - bw / 2, rs["relay_pct_OBS"], bw, color="#2171b5", label="observed")
    b2 = axc.bar(x + bw / 2, rs["relay_pct_CAMS"], bw, color="#c9a227", label="CAMS")
    for b in list(b1) + list(b2):
        axc.annotate(f"{b.get_height():.0f}", (b.get_x() + b.get_width() / 2, b.get_height()),
                     ha="center", va="bottom", fontsize=FS - 1, xytext=(0, 1), textcoords="offset points")
    axc.set_xticks(x); axc.set_xticklabels([f"> {t}" for t in thr])
    axc.set_xlabel("hourly threshold (µg m⁻³)")
    axc.set_ylabel("station-days with heat and\nsmoke on the same day (%)")
    axc.set_ylim(0, max(rs["relay_pct_OBS"].max(), rs["relay_pct_CAMS"].max()) * 1.5)
    axc.legend(frameon=False, loc="upper right")
    panel_label(axc, "(c)")
    for a in (axa, axb, axc):
        a.spines[["top", "right"]].set_visible(False)
    fig.savefig(sm.output.fig4, dpi=300); plt.close(fig)
    print("figures written")


if __name__ == "__main__":
    main()
