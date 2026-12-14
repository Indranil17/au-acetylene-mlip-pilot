# %% make_figure  Figure for the pilot report: three panels, drawn ONLY from the independently recomputed numbers
# Reads results/18_report_check/report_numbers.json (written by check_report.py, 195 checks) - no number is typed here.
# Colour: the first four slots of the reference categorical palette of the dataviz method (blue, orange, aqua, yellow), assigned to the
# models in fixed order. validate_palette.py (light, white surface): lightness band, chroma and adjacent-pair CVD / normal-vision checks PASS
# for this order; the all-pairs floors FAIL for any four hues, so no panel puts four colours in one scatter: panel A is lines with direct
# labels and distinct markers; panels B and C give each model its own labelled row. Orange, aqua and yellow are below 3:1 contrast on
# white, so every series is directly labelled and the numbers are in the results table (the 'relief rule').
# Runs as `python -I figures/make_figure.py`. Writes fig_pilot.png (300 dpi) next to this script.

from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

HERE = Path(__file__).resolve().parent
R = json.load(open(HERE.parent / "results" / "18_report_check" / "report_numbers.json"))

INK, INK2, GRID, SURFACE = "#191919", "#666666", "#e6e6e6", "#ffffff"
ORDER = ["mh1_omat_pbe", "mh1_oc20", "mp0_medium", "mpa0_medium"]          # fixed slot order = fixed row order, top to bottom
COL = dict(zip(ORDER, ["#257de0", "#f47230", "#00b894", "#f2a600"]))
NAME = {"mh1_omat_pbe": "MH-1 omat_pbe", "mh1_oc20": "MH-1 oc20", "mp0_medium": "MP-0", "mpa0_medium": "MPA-0"}
MARK = dict(zip(ORDER, ["o", "s", "^", "D"]))
fam = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": "Calibri" if "Calibri" in fam else "DejaVu Sans", "font.size": 7, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE})

fig = plt.figure(figsize=(7.3, 2.75), dpi=300)
gs = fig.add_gridspec(1, 3, width_ratios=[1.22, 1.08, 0.92], left=0.055, right=0.985, bottom=0.17, top=0.86, wspace=0.09)
axA = fig.add_subplot(gs[0])
axB = fig.add_subplot(gs[1])
axC = fig.add_subplot(gs[2], sharey=axB)


def title(ax, letter, text):
    ax.set_title(f"{letter}  {text}", loc="left", fontsize=7.6, color=INK, fontweight="bold", pad=5)


# ---------------------------------------------------------------- A: Au(111) path, physisorbed -> bonded
P = R["path"]
x = np.array(P["C_Au"])
axA.axhline(0, color=GRID, lw=0.8, zorder=0)
axA.plot(x, P["PBE"], color=INK, lw=1.9, marker="o", ms=3.2, zorder=5)
for m in ORDER:
    axA.plot(x, P["models"][m], color=COL[m], lw=1.35, marker=MARK[m], ms=3.2, mec=SURFACE, mew=0.4, zorder=4)
axA.set_xlim(3.95, 1.45)
axA.set_ylim(-1.68, 0.62)
axA.set_xticks([3.8, 3.4, 3.0, 2.6, 2.2])
axA.set_xlabel("closest C to Au distance (Å), physisorbed to bonded", fontsize=7)
axA.set_ylabel("E$_{ads}$ (eV)", fontsize=7)
ends = {"PBE": (P["PBE"][-1], -0.215, INK), "mh1_oc20": (P["models"]["mh1_oc20"][-1], 0.17, COL["mh1_oc20"]), "mh1_omat_pbe": (P["models"]["mh1_omat_pbe"][-1], -0.035, COL["mh1_omat_pbe"]),
        "mp0_medium": (P["models"]["mp0_medium"][-1], -1.28, COL["mp0_medium"]), "mpa0_medium": (P["models"]["mpa0_medium"][-1], -1.52, COL["mpa0_medium"])}
for k, (yv, ylab, c) in ends.items():
    axA.text(2.03, ylab, "PBE" if k == "PBE" else NAME[k], ha="left", va="center", fontsize=6.6, color=INK, fontweight="bold" if k == "PBE" else "normal", clip_on=False)
    axA.plot([2.075, 2.045], [yv, ylab], color=c if k != "PBE" else INK, lw=0.5, alpha=0.9)
b = P["barrier"]
axA.text(3.88, -1.02, "barrier along this path (eV)\n" + f"PBE {b['PBE']:.2f}\n" + f"MH-1 omat_pbe {b['mh1_omat_pbe']:.2f}, oc20 {b['mh1_oc20']:.2f}\n" + f"MP-0 {b['mp0_medium']:.2f}, MPA-0 {b['mpa0_medium']:.2f}",
         fontsize=6.3, color=INK2, ha="left", va="top", linespacing=1.3)
title(axA, "A", "Au(111): path to the bonded state")
for s in ("top", "right"):
    axA.spines[s].set_visible(False)

# ---------------------------------------------------------------- B: Au(211) error per structure, one row per model
M = R["models_au211"]
T = R["au211_table"]
names = list(T)
isb = np.array([T[n]["type_after"] == "bonded" for n in names])
ypos = {m: 3 - i for i, m in enumerate(ORDER)}
axB.axvspan(-0.10, 0.10, color="#eeeeee", zorder=0)
axB.axvline(0, color=INK2, lw=0.6, zorder=1)
for m in ORDER:
    err = np.array([M[m]["per_structure"][n] for n in names])
    yy = ypos[m] + (np.arange(8) - 3.5) * 0.055
    axB.scatter(err[isb], yy[isb], s=15, color=COL[m], edgecolor=SURFACE, linewidth=0.4, zorder=3)
    axB.scatter(err[~isb], yy[~isb], s=15, facecolor=SURFACE, edgecolor=COL[m], linewidth=1.1, zorder=3)
    axB.text(-1.43, ypos[m] + 0.33, NAME[m], fontsize=6.8, color=INK, va="bottom", ha="left", fontweight="bold")
axB.set_yticks([])
axB.set_ylim(-0.92, 3.72)
axB.set_xlim(-1.45, 0.52)
axB.set_xlabel("model minus PBE (eV), at the PBE minima", fontsize=7)
axB.text(0.115, 3.70, "within 0.10 eV", fontsize=6.0, color=INK2, ha="left", va="top")
axB.scatter([-1.40], [-0.66], s=15, color=INK2, edgecolor=SURFACE, linewidth=0.4)
axB.text(-1.34, -0.66, f"bonded ({int(isb.sum())})", fontsize=6.2, color=INK2, va="center")
axB.scatter([-0.90], [-0.66], s=15, facecolor=SURFACE, edgecolor=INK2, linewidth=1.1)
axB.text(-0.84, -0.66, f"physisorbed ({int((~isb).sum())})", fontsize=6.2, color=INK2, va="center")
title(axB, "B", "Au(211): 8 structures")
for s in ("top", "right", "left"):
    axB.spines[s].set_visible(False)

# ---------------------------------------------------------------- C: error in site-to-site differences relative to the differences
for m in ORDER:
    r = M[m]["ratio_pair_error_to_pair_difference"]
    w = M[m]["pairs_thr05"]
    axC.barh(ypos[m], r, height=0.34, color=COL[m], zorder=3, edgecolor=SURFACE, linewidth=0.4)
    axC.text(r + 0.06, ypos[m], f"{r:.2f}", fontsize=6.8, color=INK, va="center", ha="left", fontweight="bold")
    axC.text(0.03, ypos[m] + 0.33, NAME[m], fontsize=6.8, color=INK, va="bottom", ha="left", fontweight="bold", zorder=6, bbox=dict(fc=SURFACE, ec="none", pad=0.6))
    axC.text(0.03, ypos[m] - 0.31, f"{w['wrong']} of {w['tested']} pairs ordered wrongly", fontsize=5.9, color=INK2, va="center", ha="left", zorder=6, bbox=dict(fc=SURFACE, ec="none", pad=0.6))
axC.axvline(1.0, color=INK, lw=0.8, ls=(0, (3, 2)), zorder=4)
axC.plot([0.05, 0.28], [-0.66, -0.66], color=INK, lw=0.8, ls=(0, (3, 2)))
axC.text(0.34, -0.66, "error as large as the differences", fontsize=6.0, color=INK2, va="center", ha="left", zorder=6, bbox=dict(fc=SURFACE, ec="none", pad=0.6))
axC.set_xlim(0, 3.2)
axC.set_xticks([0, 1, 2, 3])
axC.set_xlabel("rms error / rms difference", fontsize=7)
axC.tick_params(axis="y", labelleft=False, length=0)
title(axC, "C", "Site-to-site test")
for s in ("top", "right", "left"):
    axC.spines[s].set_visible(False)

fig.savefig(HERE / "fig_pilot.png", dpi=300, facecolor=SURFACE)
print("wrote", HERE / "fig_pilot.png")
