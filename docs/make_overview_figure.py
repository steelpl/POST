"""Draw docs/post_overview.png (README figure) from docs/overview_data/*.csv.

Run docs/export_overview_data.m first (MATLAB or GNU Octave, from the
repository root), then: python docs/make_overview_figure.py
Needs numpy and matplotlib.
"""
from pathlib import Path
import numpy as np
import numpy.ma as ma
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec

HERE = Path(__file__).resolve().parent
D = HERE / "overview_data"
cells = np.loadtxt(D / "hero_cells.csv", delimiter=",")
edges = np.loadtxt(D / "hero_edges.csv", delimiter=",")
ts = np.loadtxt(D / "hero_ts.csv", delimiter=",")
meta = np.loadtxt(D / "hero_meta.csv", delimiter=",")
orow, ocol, nCal, thrO, thrS, Rcal, Rval = meta[:7]
nCal = int(nCal)
day, rain, sm, qo, qs = ts.T

plt.rcParams.update({
    "font.size": 11, "axes.titlesize": 11, "axes.labelsize": 11, "xtick.labelsize": 9,
    "ytick.labelsize": 9, "legend.fontsize": 10, "axes.spines.top": False,
    "axes.spines.right": False, "axes.titlelocation": "left", "xtick.direction": "out",
    "ytick.direction": "out", "savefig.bbox": "tight", "savefig.dpi": 200,
})
C_SIM, C_OBS, C_RAIN, C_SM, C_WARN, INK, GREY = (
    "#1f5fa8", "#8c8c8c", "#5b9bd5", "#8a6d1e", "#f0a500", "#333333", "#666666")


def letter(ax, s, dx):
    ax.text(dx, 1.02, s, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")


fig = plt.figure(figsize=(9.0, 5.0))
gs = GridSpec(2, 3, figure=fig, height_ratios=[0.8, 2.5], width_ratios=[1.15, 1.1, 1.75],
              hspace=0.32, wspace=0.55)

# schematic
axS = fig.add_subplot(gs[0, :]); axS.set_axis_off(); axS.set_xlim(0, 100); axS.set_ylim(0, 10)
boxes = [
    (0.3, 17.0, "Satellite inputs", "rainfall,\nsoil moisture", "#eef3f8"),
    (20.9, 17.0, "1 Generation (\u03b1)", "runoff from\nsoil storage", "#e8eef7"),
    (41.5, 17.4, "2 Transfer (\u03b2)", "travel time along\nthe flow network", "#e8eef7"),
    (62.5, 21.0, "3 Accumulation (p)", "weighted over\nthe last p days", "#e8eef7"),
    (87.6, 12.1, "Flood\nwarning", "", "#fdf1d6"),
]
for x, w, head, body, fc in boxes:
    axS.add_patch(FancyBboxPatch((x, 0.6), w, 8.8, boxstyle="round,pad=0.2,rounding_size=1.0",
                                 fc=fc, ec="#9aa7b8", lw=0.8))
    if body:
        axS.text(x + w / 2, 6.9, head, ha="center", va="center", fontsize=9, fontweight="bold", color=INK)
        axS.text(x + w / 2, 3.2, body, ha="center", va="center", fontsize=9, color=INK, linespacing=1.15)
    else:
        axS.text(x + w / 2, 5.0, head, ha="center", va="center", fontsize=10, fontweight="bold", color=INK)
for x0, x1 in [(17.6, 20.6), (38.2, 41.2), (59.2, 62.2), (83.8, 87.3)]:
    axS.add_patch(FancyArrowPatch((x0, 5), (x1, 5), arrowstyle="-|>", mutation_scale=11, color="#5a6b80", lw=1.2))

# a: catchment, travel time and flow network
axA = fig.add_subplot(gs[1, 0]); axA.set_anchor("N")
r, c, tday = cells.T
r0, r1, c0, c1 = int(r.min()) - 1, int(r.max()) + 1, int(c.min()) - 1, int(c.max()) + 1
Z = np.full((r1 - r0 + 1, c1 - c0 + 1), np.nan)
Z[(r - r0).astype(int), (c - c0).astype(int)] = tday
im = axA.imshow(ma.masked_invalid(Z), cmap="viridis", interpolation="nearest",
                extent=(c0 - 0.5, c1 + 0.5, r1 + 0.5, r0 - 0.5))
for rg, cg, rr, cr in edges:
    axA.plot([cg, cr], [rg, rr], color="white", lw=0.9, alpha=0.95, solid_capstyle="round")
axA.plot(ocol, orow, marker="*", ms=14, mfc=C_WARN, mec=INK, mew=0.6)
axA.annotate("outlet", (ocol, orow), xytext=(0, -12), textcoords="offset points", ha="center",
             va="top", fontsize=9, color=INK)
axA.set_xlim(c0 - 0.5, c1 + 0.5); axA.set_ylim(r1 + 2.5, r0 - 0.5)
for s in axA.spines.values():
    s.set_visible(False)
axA.set_xticks([]); axA.set_yticks([])
cax = axA.inset_axes([0.05, -0.10, 0.9, 0.05])
cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label("Travel time to outlet (days)", fontsize=9); cb.ax.tick_params(labelsize=9, length=2)
cb.outline.set_linewidth(0.5)
axA.set_title("Catchment")

# b: inputs
sub = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 1], hspace=0.15)
axR = fig.add_subplot(sub[0]); axM = fig.add_subplot(sub[1], sharex=axR)
axR.bar(day, rain, width=1.0, color=C_RAIN, lw=0)
axR.set_ylabel("Rain (mm/d)"); axR.tick_params(labelbottom=False); axR.set_title("Inputs")
top = rain.max() * 1.4; axR.set_ylim(0, top)
axR.text(nCal - 15, top * 0.97, "calibration", ha="right", va="top", fontsize=9, color=GREY)
axR.text(nCal + 15, top * 0.97, "validation", ha="left", va="top", fontsize=9, color=GREY)
axM.plot(day, sm, color=C_SM, lw=0.9)
axM.set_ylabel("Soil moisture"); axM.set_xlabel("Day")
axM.set_xlim(1, day[-1]); axM.margins(y=0.08)
for ax in (axR, axM):
    ax.axvline(nCal + 0.5, color="#b0b0b0", lw=0.8, ls="--")

# c: flood signal and warnings in the validation year
axC = fig.add_subplot(gs[1, 2])
iv = slice(nCal, len(day)); dv = day[iv] - nCal
warn = qs[iv] > thrS
qmax = max(qo[iv].max(), qs[iv].max()) / 1e6
ytop = qmax * 1.35; axC.set_ylim(0, ytop)
for d0 in dv[warn]:
    axC.axvspan(d0 - 0.5, d0 + 0.5, ymax=qmax * 1.02 / ytop, color=C_WARN, alpha=0.35, lw=0, zorder=0)
axC.plot(dv, qo[iv] / 1e6, color=C_OBS, lw=0.9, zorder=2)
axC.plot(dv, qs[iv] / 1e6, color=C_SIM, lw=1.1, zorder=3)
axC.axhline(thrS / 1e6, color=C_SIM, lw=0.8, ls="--", zorder=1)
axC.set_xlim(1, dv[-1])
axC.set_xlabel("Day of validation year"); axC.set_ylabel("Flow (10\u2076 m\u00b3/day)")
axC.set_title(f"Flood signal and warnings (R = {Rval:.2f})")
axC.text(0.98, 0.98, "observed", transform=axC.transAxes, ha="right", va="top", color=C_OBS, fontsize=10)
axC.text(0.98, 0.90, "simulated", transform=axC.transAxes, ha="right", va="top", color=C_SIM, fontsize=10)
axC.text(0.98, 0.82, "warning day (simulated > top 5%)", transform=axC.transAxes, ha="right",
         va="top", color="#a06a00", fontsize=9)
letter(axA, "a", -0.12); letter(axR, "b", -0.32); letter(axC, "c", -0.16)

fig.savefig(HERE / "post_overview.png")
print("saved", HERE / "post_overview.png")
