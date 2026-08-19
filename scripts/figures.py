"""Brique 5 — FIGURES papier (anglais, sans titres ; titres -> captions du manuscrit).

REVISION reviewer :
Fig 1 : SPATIAL decoupling — plume-GATED PM2.5 exceedance footprint (EEA "Poor" >=50,
        "Very Poor" >=90) + burned polygon (CEMS) + LOCATOR inset (France + domain box).
Fig 2 : DIURNAL structure — heat-only / smoke-only / both (same cell-hour) / any hazard.
Fig 3 : RELAY per pixel, threshold-dependent (PM2.5 >= 15 / 25 / 50) — fraction of
        affected cell-days with a genuine same-day heat->smoke relay.
Fig 4 : VALIDATION — station vs grid peaks + exceedance-detection collapse (POD/CSI/FAR).

Lit masks.nc ET aligned.nc (pm2p5_conc horaire + pmwf_conc traceur, wbgt_sun).
Surface brûlée = annotation HORS cadre. Pas de ax.set_title.
"""
import numpy as np, xarray as xr, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch, Rectangle

CITIES = {"Bordeaux": (44.84, -0.58), "Toulouse": (43.60, 1.44),
          "Montpellier": (43.61, 3.88), "Limoges": (45.83, 1.26), "Poitiers": (46.58, 0.34)}
FIRES  = {"Saumos": (44.92, -0.99), "Biscarrosse": (44.40, -1.16)}
EXTENT = [-2.5, 6.5, 42.0, 47.5]
HEAT_THR = 28.0
SMOKE_THR = [15.0, 25.0, 50.0]
GATE = 2.0   # traceur pmwf (µg/m3) pour "plume-gated"


def carto_ax(fig, rect):
    try:
        import cartopy.crs as ccrs, cartopy.feature as cfeature
        list(cfeature.COASTLINE.with_scale("10m").geometries())
        proj = ccrs.PlateCarree(); ax = fig.add_axes(rect, projection=proj)
        ax.set_extent(EXTENT, crs=proj)
        ax.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor="#d7e6f0", zorder=0)
        ax.add_feature(cfeature.LAND.with_scale("10m"), facecolor="#f6f4ef", zorder=0)
        ax.add_feature(cfeature.COASTLINE.with_scale("10m"), lw=.6, zorder=6)
        ax.add_feature(cfeature.BORDERS.with_scale("10m"), lw=.5, ls=":", zorder=6)
        gl = ax.gridlines(draw_labels=True, lw=.3, color="#ccc", alpha=.6)
        gl.top_labels = gl.right_labels = False
        return ax, proj
    except Exception:
        ax = fig.add_axes(rect); ax.set_aspect(1.0/np.cos(np.deg2rad(44.7)))
        ax.set_xlim(EXTENT[0], EXTENT[1]); ax.set_ylim(EXTENT[2], EXTENT[3])
        ax.set_facecolor("#dfe7ee"); ax.set_xlabel("lon"); ax.set_ylabel("lat")
        return ax, None


def locator_inset(fig, rect=(0.66, 0.66, 0.30, 0.30)):
    """Petite carte France + rectangle du domaine d'etude."""
    try:
        import cartopy.crs as ccrs, cartopy.feature as cfeature
        proj = ccrs.PlateCarree(); ax = fig.add_axes(rect, projection=proj)
        ax.set_extent([-5.5, 9.5, 41.0, 51.5], crs=proj)
        ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor="#d7e6f0")
        ax.add_feature(cfeature.LAND.with_scale("50m"), facecolor="#eef0ec")
        ax.add_feature(cfeature.COASTLINE.with_scale("50m"), lw=.4)
        ax.add_feature(cfeature.BORDERS.with_scale("50m"), lw=.4, ls=":")
        kw = dict(transform=proj)
    except Exception:
        ax = fig.add_axes(rect); ax.set_xlim(-5.5, 9.5); ax.set_ylim(41.0, 51.5)
        ax.set_aspect(1.0/np.cos(np.deg2rad(46))); ax.set_facecolor("#d7e6f0"); kw = {}
    ax.add_patch(Rectangle((EXTENT[0], EXTENT[2]), EXTENT[1]-EXTENT[0], EXTENT[3]-EXTENT[2],
                           fill=False, ec="crimson", lw=1.4, zorder=5, **kw))
    ax.set_xticks([]); ax.set_yticks([])
    return ax


def draw_burned(ax, proj, paths):
    if not paths: return False
    try:
        import geopandas as gpd
        kw = dict(transform=proj) if proj is not None else {}
        drawn = False
        for p in paths:
            g = gpd.read_file(p).to_crs("EPSG:4326")
            for geom in g.geometry:
                if geom is None or geom.is_empty: continue
                polys = geom.geoms if geom.geom_type.startswith("Multi") else [geom]
                for poly in polys:
                    x, y = poly.exterior.xy
                    ax.fill(list(x), list(y), facecolor="crimson", alpha=.4,
                            edgecolor="crimson", lw=1.1, zorder=8, **kw); drawn = True
        return drawn
    except Exception:
        return False


def overlay(ax, proj, burned_paths=None):
    kw = dict(transform=proj) if proj is not None else {}
    for n, (la, lo) in CITIES.items():
        ax.plot(lo, la, "o", ms=3.5, color="black", zorder=9, **kw)
        ax.text(lo + .08, la + .06, n, fontsize=7, zorder=9, **kw)
    if not draw_burned(ax, proj, burned_paths):
        for n, (la, lo) in FIRES.items():
            ax.plot(lo, la, marker="*", ms=15, color="crimson", mec="k", mew=.6, zorder=10, **kw)
    for n, (la, lo) in FIRES.items():
        ax.text(lo - .14, la, n, fontsize=7, color="crimson", weight="bold",
                ha="right", va="center", zorder=11, **kw)


def burned_note(fig, ax, burned_km2):
    ax.annotate(f"Burned area: {burned_km2:.0f} km² (CEMS EMSR899 + EMSR902)",
                xy=(0.5, 0), xycoords="axes fraction", xytext=(0, -26),
                textcoords="offset points", ha="center", va="top",
                fontsize=8, color="crimson", weight="bold")


def cell_area(lat):
    dl = float(abs(lat.values[1] - lat.values[0])); R = 6371.0
    a = (R**2)*np.deg2rad(dl)*np.abs(np.sin(np.deg2rad(lat.values+dl/2))-np.sin(np.deg2rad(lat.values-dl/2)))
    return xr.DataArray(a, dims="latitude", coords={"latitude": lat})


def relay_fraction(al, land, thr, heat_thr=HEAT_THR):
    """Fraction de jours affectes en VRAI relais (chaleur ET fumee, meme jour), par pixel."""
    H = (al["wbgt_sun"] >= heat_thr); S = (al["pm2p5_conc"] >= thr)
    day = al.time.dt.floor("D").values; days = np.unique(day)
    relay = np.zeros(land.shape); aff = np.zeros(land.shape)
    for d in days:
        sel = day == d
        Hd = H.isel(time=sel).values.any(0); Sd = S.isel(time=sel).values.any(0)
        relay += (Hd & Sd); aff += (Hd | Sd)
    with np.errstate(invalid="ignore", divide="ignore"):
        rf = np.where(aff > 0, relay/aff, np.nan)
    rf[~land] = np.nan
    return rf, int(np.nansum(relay > 0))


def main():
    mk = xr.open_dataset(snakemake.input.masks)                       # noqa: F821
    al = xr.open_dataset(snakemake.input.aligned)                     # noqa: F821 (pm2p5_conc, pmwf_conc, wbgt_sun)
    w0 = getattr(snakemake.params, "start", None)                     # noqa: F821
    w1 = getattr(snakemake.params, "end", None)                       # noqa: F821
    if w0 and w1:
        mk = mk.sel(time=slice(w0, w1)); al = al.sel(time=slice(w0, w1))
    lat, lon = al["latitude"], al["longitude"]
    land = np.isfinite(al["pm2p5_conc"].isel(time=0)).values
    area = cell_area(lat)
    burned = float(getattr(snakemake.params, "burned_km2", 340.1))    # noqa: F821
    bp = None
    try: bp = list(snakemake.input.burned_poly)                       # noqa: F821
    except Exception: bp = None
    pm = al["pm2p5_conc"]; plume = (al["pmwf_conc"] >= GATE)

    # ---- Fig 1 : plume-gated exceedance footprint + locator ----
    levels = [(15.0, "#deebf7", "hourly > 15  (EEA Moderate)"),
              (50.0, "#6baed6", "hourly > 50  (EEA Poor — activity)"),
              (90.0, "#08519c", "hourly > 90  (EEA Very Poor)")]
    fig = plt.figure(figsize=(6.8, 6.2))
    ax, proj = carto_ax(fig, [.08, .10, .86, .86])
    tkw = dict(transform=proj) if proj is not None else {}
    layimg = np.zeros(land.shape); handles = []
    for i, (thr, color, label) in enumerate(levels, start=1):
        fp = ((pm > thr) & plume).any("time").values
        km2 = float((xr.DataArray(fp, dims=("latitude", "longitude"),
                                  coords={"latitude": lat, "longitude": lon}) * area).sum())
        layimg = np.where(fp, i, layimg)
        handles.append(Patch(fc=color, label=f"{label} — plume-gated  ×{km2/burned:.0f}"))
    layimg = np.where(land & (layimg > 0), layimg, np.nan)
    cmap = ListedColormap([c for _, c, _ in levels])
    ax.pcolormesh(lon, lat, layimg, cmap=cmap,
                  norm=BoundaryNorm(np.arange(.5, len(levels)+1, 1.0), cmap.N),
                  shading="auto", zorder=3, **tkw)
    overlay(ax, proj, bp)
    ax.legend(handles=handles, fontsize=7, loc="lower left", framealpha=.9,
              title="PM2.5 exceedance footprint (plume-associated)", title_fontsize=7.5)
    locator_inset(fig)
    burned_note(fig, ax, burned)
    fig.savefig(snakemake.output.fig1, dpi=160); plt.close(fig)       # noqa: F821

    # ---- Fig 2 : diurnal heat/smoke/both/any (activity threshold >=50) ----
    H = (al["wbgt_sun"] >= HEAT_THR).values; S = (pm >= 50.0).values
    hour = al.time.dt.hour.values; A = land.sum()
    def frac(mask):
        return np.array([(mask[hour == h] & land).sum()/((hour == h).sum()*A)*100 for h in range(24)])
    f_heat, f_smoke = frac(H & ~S), frac(S & ~H); f_both, f_any = frac(H & S), frac(H | S)
    fig, ax = plt.subplots(figsize=(7, 4), constrained_layout=True)
    ax.fill_between(range(24), f_any, color="#bbbbbb", alpha=.5, label="any hazard", zorder=1)
    ax.plot(range(24), f_heat, color="#e8703a", lw=2, label="heat only")
    ax.plot(range(24), f_smoke, color="#3a6ea8", lw=2, label="smoke only")
    ax.plot(range(24), f_both, color="#7d3c98", lw=2, label="both (same cell-hour)")
    ax.set_xlabel("hour UTC (local = +2)"); ax.set_ylabel("% of land domain constrained")
    ax.set_xlim(0, 23); ax.grid(alpha=.25); ax.legend(fontsize=8)
    fig.savefig(snakemake.output.fig2, dpi=160); plt.close(fig)       # noqa: F821

    # ---- Fig 3 : threshold-dependent relay, categorical (heat / smoke / relay) ----
    cats = ListedColormap(["#e8703a", "#3a6ea8", "#7d3c98"])   # heat / smoke / relay
    fig = plt.figure(figsize=(15, 5.2))
    for k, thr in enumerate(SMOKE_THR):
        ax, proj = carto_ax(fig, [.03 + k*.325, .10, .30, .82])
        tkw = dict(transform=proj) if proj is not None else {}
        H = (al["wbgt_sun"] >= HEAT_THR); S = (pm >= thr)
        day = al.time.dt.floor("D").values; days = np.unique(day)
        nd_h = np.zeros(land.shape); nd_s = np.zeros(land.shape); nd_r = np.zeros(land.shape)
        for d in days:
            sel = day == d
            Hd = H.isel(time=sel).values.any(0); Sd = S.isel(time=sel).values.any(0)
            nd_h += (Hd & ~Sd); nd_s += (Sd & ~Hd); nd_r += (Hd & Sd)
        aff = (nd_h + nd_s + nd_r) > 0
        cls = np.full(land.shape, np.nan)
        cls[aff & (nd_h >= nd_s)] = 1     # heat-dominant
        cls[aff & (nd_s >  nd_h)] = 2     # smoke-dominant
        cls[nd_r > 0] = 3                 # relay (both same day) — priority
        cls[~land] = np.nan
        ax.pcolormesh(lon, lat, cls, cmap=cats, norm=BoundaryNorm([.5, 1.5, 2.5, 3.5], cats.N),
                      shading="auto", zorder=3, **tkw)
        overlay(ax, proj, bp)
        ax.text(.02, .97, f"PM2.5 >= {int(thr)}", transform=ax.transAxes, fontsize=9,
                weight="bold", va="top", bbox=dict(fc="white", alpha=.8, ec="none"))
        if k == 0:
            ax.legend(handles=[Patch(fc="#e8703a", label="heat only"),
                               Patch(fc="#3a6ea8", label="smoke only"),
                               Patch(fc="#7d3c98", label="relay (both, same day)")],
                      fontsize=7.5, loc="lower left", framealpha=.9)
    fig.savefig(snakemake.output.fig3, dpi=160); plt.close(fig)       # noqa: F821

    # ---- Fig 4 : validation (a) pics (b) skill (c) relais OBS vs CAMS ----
    v = pd.read_csv(snakemake.input.validation)                       # noqa: F821
    c = pd.read_csv(snakemake.input.contingency)                      # noqa: F821
    rs = pd.read_csv(snakemake.input.relay_stations)                  # noqa: F821
    fig, (axa, axb, axc) = plt.subplots(1, 3, figsize=(15, 4.4), constrained_layout=True)
    axa.scatter(v["cams_max"], v["obs_max"], s=20, color="#2171b5", alpha=.85, zorder=3)
    mx = max(v["obs_max"].max(), v["cams_max"].max())*1.05
    axa.plot([0, mx], [0, mx], "k--", lw=1, label="1:1")
    for _, r in v.nlargest(3, "obs_max").iterrows():
        axa.annotate(str(r["station"]).split(" - ")[0][:14], (r["cams_max"], r["obs_max"]),
                     fontsize=6.5, xytext=(4, 2), textcoords="offset points")
    axa.set_xlabel("grid CAMS peak PM$_{2.5}$ (µg m⁻³)"); axa.set_ylabel("station peak PM$_{2.5}$ (µg m⁻³)")
    axa.set_xlim(0, mx); axa.set_ylim(0, mx); axa.legend(fontsize=8)
    axa.text(.02, .97, "(a)", transform=axa.transAxes, fontsize=12, weight="bold", va="top")
    axb.plot(c["seuil"], c["POD"], "o-", color="#c0392b", label="POD")
    axb.plot(c["seuil"], c["CSI"], "s--", color="#2471a3", label="CSI")
    axb.plot(c["seuil"], c["FAR"], "^:", color="#7f8c8d", label="FAR")
    axb.set_xlabel("PM$_{2.5}$ threshold (µg m⁻³)"); axb.set_ylabel("skill score")
    axb.set_ylim(0, 1); axb.grid(alpha=.25); axb.legend(fontsize=8)
    axb.text(.02, .97, "(b)", transform=axb.transAxes, fontsize=12, weight="bold", va="top")
    thr = rs["smoke_thr"].astype(int).astype(str); x = np.arange(len(thr)); w = .38
    b1 = axc.bar(x-w/2, rs["relay_pct_OBS"], w, color="#2171b5", label="observed PM$_{2.5}$")
    b2 = axc.bar(x+w/2, rs["relay_pct_CAMS"], w, color="#c9a227", label="CAMS grid")
    for b in list(b1)+list(b2):
        axc.annotate(f"{b.get_height():.0f}", (b.get_x()+b.get_width()/2, b.get_height()),
                     ha="center", va="bottom", fontsize=8, xytext=(0, 1), textcoords="offset points")
    axc.set_xticks(x); axc.set_xticklabels([f"\u2265{t}" for t in thr])
    axc.set_xlabel("PM$_{2.5}$ threshold (µg m⁻³)"); axc.set_ylabel("% affected station-days in relay")
    axc.set_ylim(0, max(rs["relay_pct_OBS"].max(), rs["relay_pct_CAMS"].max())*1.18); axc.legend(fontsize=8)
    axc.text(.02, .97, "(c)", transform=axc.transAxes, fontsize=12, weight="bold", va="top")
    fig.savefig(snakemake.output.fig4, dpi=160); plt.close(fig)       # noqa: F821

    print("figures écrites : fig1 (EEA gated + locator), fig2 (both/any), fig3 (relay 15/25/50), fig4")


if __name__ == "__main__":
    main()
