"""Fig. 1 (revision) — processing workflow schematic.

Three columns: inputs | preparation | analysis and outputs.
Each box: step, key choices, Methods subsection [x.y] and Snakemake rule(s) (grey, monospace).
Solid arrows: data flow. Dashed: gridded PM2.5 / WBGT / tracer passed to the station and satellite checks.
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D

OUT = sys.argv[1] if len(sys.argv) > 1 else "fig_workflow"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})

C_IN, C_PREP, C_AN = "#e7f1fb", "#f0efec", "#e5f4e4"
E_IN, E_PREP, E_AN = "#2b6cb0", "#6b6b6b", "#2f7d32"
ARROW, BUS = "#4a4a4a", "#8a8a8a"

FIG_W, FIG_H = 5.15, 4.9   # REVISION AQAH: \textwidth (372 pt)
fig = plt.figure(figsize=(FIG_W, FIG_H))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")

LINE = 100 * 0.118 / FIG_H   # one body line
HEAD = 100 * 0.19 / FIG_H
RULE = 100 * 0.12 / FIG_H
PAD = 100 * 0.06 / FIG_H

X_IN, W_IN = 0.4, 21.6
X_PREP, W_PREP = 27.0, 30.0
X_AN, W_AN = 65.2, 34.4
boxes = {}


def box(key, x, ytop, w, title, lines, fc, ec, sec=None, rule=None):
    h = HEAD + LINE * len(lines) + (RULE * (rule.count("\n") + 1) if rule else 0) + PAD
    y = ytop - h
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=1.0",
                                fc=fc, ec=ec, lw=0.9))
    ax.text(x + 1.1, ytop - 1.1, title + (f"  [§{sec}]" if sec else ""), ha="left", va="top",
            fontsize=6.6, weight="bold", color="#1a1a1a")
    for i, ln in enumerate(lines):
        ax.text(x + 1.1, ytop - HEAD - i * LINE, ln, ha="left", va="top", fontsize=6.0, color="#222222")
    if rule:
        ax.text(x + 1.1, y + 0.7, rule, ha="left", va="bottom", fontsize=5.0,
                color="#6b6b6b", family="DejaVu Sans Mono")
    boxes[key] = (x, y, w, h)
    return y  # bottom


def A(key, side, frac=0.5):
    x, y, w, h = boxes[key]
    return {"r": (x + w, y + h * frac), "l": (x, y + h * frac),
            "t": (x + w * frac, y + h), "b": (x + w * frac, y)}[side]


def arrow(a, b, color=ARROW, ls="-", lw=0.8):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=7, lw=lw, color=color,
                                 linestyle=ls, shrinkA=0.6, shrinkB=0.6))


def poly(pts, color=BUS, ls=(0, (3, 2)), lw=0.8, head=True):
    xs, ys = zip(*pts)
    ax.add_line(Line2D(xs[:-1] + (xs[-1],), ys, color=color, lw=lw, linestyle=ls))
    if head:
        arrow(pts[-2], pts[-1], color=color, ls="-", lw=lw)


for x, w, t in [(X_IN, W_IN, "Inputs"), (X_PREP, W_PREP, "Preparation"), (X_AN, W_AN, "Analysis and outputs")]:
    ax.text(x + w / 2, 98.4, t, ha="center", va="center", fontsize=7.2, weight="bold", color="#1a1a1a")

# ---------------- inputs
box("era5", X_IN, 94, W_IN, "ERA5-Land", ["hourly, 0.1°", "T, Td, solar rad., wind"], C_IN, E_IN)
box("cams", X_IN, 79, W_IN, "CAMS analysis", ["PM2.5, PM10, O3", "hourly, 0.1°, assimilated"], C_IN, E_IN)
box("trac", X_IN, 64, W_IN, "CAMS fire tracer", ["pm10_wildfires", "forecast field"], C_IN, E_IN)
box("cems", X_IN, 45, W_IN, "CEMS mapping", ["EMSR899 (Saumos)", "EMSR902 (Biscarrosse)"], C_IN, E_IN)
box("atmo", X_IN, 27, W_IN, "Atmo monitors", ["30 background stations", "validated hourly PM2.5"], C_IN, E_IN)
box("trop", X_IN, 12, W_IN, "TROPOMI (S5P)", ["UV Aerosol Index", "26 July, ~12 UTC"], C_IN, E_IN)

# ---------------- preparation
box("wbgt", X_PREP, 94, W_PREP, "WBGT (sun, shade)", ["Stull (2011) wet bulb", "Hajizadeh et al. (2017) globe"],
    C_PREP, E_PREP, sec="2.3", rule="compute_wbgt")
box("grid", X_PREP, 79, W_PREP, "Common 0.1° grid", ["CAMS lon. 0–360° → ±180°", "bilinear to ERA5-Land, land cells",
    "window 25–31 July (168 h)"], C_PREP, E_PREP, sec="2.2", rule="align_grids")
box("mask", X_PREP, 60, W_PREP, "Threshold masks", ["WBGT ≥ 28 / 30 °C (hourly)", "PM2.5 > 15 / 50 / 90 (hourly)",
    "PM2.5 ≥ 25 / 15 (calendar day)", "plume: tracer ≥ w0 = 2 µg m⁻³"], C_PREP, E_PREP, sec="2.4", rule="compute_masks")
box("burn", X_PREP, 39, W_PREP, "Burned area", ["union of polygons, EPSG:3035", "A_burn = 340 km²"],
    C_PREP, E_PREP, sec="2.2", rule="compute_burned_area")

# ---------------- analysis
box("foot", X_AN, 94, W_AN, "Smoke footprint", ["exceeding land area / A_burn", "plume-associated vs ungated",
    "ever-exceeded and by duration (1–24 h)", "sensitivity to w0; coincidence κ", "→ footprint maps, amplification tables"],
    C_AN, E_AN, sec="2.5", rule="compute_attribution,\nfootprint_duration")
box("time", X_AN, 66, W_AN, "Heat and smoke timing", ["hourly fractions of land cells", "same-day sequences per cell-day",
    "→ diurnal structure, daily-state maps"], C_AN, E_AN, sec="2.6", rule="compute_relay, relay_cellday")
box("stat", X_AN, 41, W_AN, "Station comparison", ["bias, RMSE, r, peak ratio", "POD / FAR / CSI, ROC AUC",
    "same-day sequences, obs. vs CAMS", "→ agreement and detection skill"], C_AN, E_AN, sec="2.7",
    rule="validate_stations, validate_matched")
box("plum", X_AN, 15, W_AN, "Plume check (qualitative)", ["UVAI vs tracer plume position",
    "→ satellite comparison map"], C_AN, E_AN, sec="3.1", rule="tropomi")

# ---------------- solid flows
arrow(A("era5", "r"), A("wbgt", "l"))
arrow(A("cams", "r"), A("grid", "l", 0.62))
arrow(A("trac", "r"), A("grid", "l", 0.28))
arrow(A("wbgt", "b"), A("grid", "t"))
arrow(A("grid", "b"), A("mask", "t"))
arrow(A("cems", "r"), A("burn", "l", 0.6))
arrow(A("mask", "r", 0.78), A("foot", "l", 0.35))
arrow(A("burn", "r", 0.75), A("foot", "l", 0.12))
arrow(A("mask", "r", 0.45), A("time", "l", 0.4))
arrow(A("atmo", "r", 0.45), A("stat", "l", 0.12))
arrow(A("trop", "r"), A("plum", "l", 0.4))

# ---------------- dashed bus: gridded fields from the common grid to the checks
gx, gy = A("grid", "r", 0.5)
bx = 60.6
sx, sy = A("stat", "l", 0.72)
px, py = A("plum", "l", 0.78)
ax.add_line(Line2D([gx, bx, bx], [gy, gy, py], color=BUS, lw=0.8, linestyle=(0, (3, 2))))
arrow((bx, sy), (sx, sy), color=BUS)
arrow((bx, py), (px, py), color=BUS)


fig.savefig(OUT + ".pdf")
fig.savefig(OUT + ".png", dpi=300)
print("saved", OUT)
