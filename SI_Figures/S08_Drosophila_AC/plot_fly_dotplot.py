#!/usr/bin/env python3
"""
Adenylyl-cyclase profile of Dop1R1/Dop2R co-expressing Drosophila neurons.
Restricted to cells co-expressing BOTH the D1-like receptor Dop1R1 and the
D2-like receptor Dop2R (the "Both" group), so the AC dots describe the cells
that actually face the opposing-receptor integration problem.

Rows = cell type (ordered by co-expression %); columns = adenylyl cyclases.
Dot size = % of co-expressing cells expressing the gene (raw count > 0);
dot colour = mean log-normalized expression among co-expressing cells.
Input: fly_AC_coexp_groups.csv (group == 'Both'), from extract_fly_AC_profiles.py.
"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

FONT = "Liberation Sans"   # Arial-metric substitute
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": [FONT, "Arial", "DejaVu Sans"],
                     "font.size": 9, "axes.linewidth": 0.6,
                     "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})
cm = lambda x: x / 2.54

ACS = ["rut", "Ac78C", "Ac3", "Ac13E", "Ac76E"]
ROWS = ["gamma Kenyon cell", "alpha'/beta' Kenyon cell", "alpha/beta Kenyon cell",
        "dopaminergic PAM neuron", "octopaminergic/tyraminergic neuron"]
LAB = {"gamma Kenyon cell": "γ KC", "alpha'/beta' Kenyon cell": "α′/β′ KC",
       "alpha/beta Kenyon cell": "α/β KC", "dopaminergic PAM neuron": "PAM",
       "octopaminergic/tyraminergic neuron": "octo/tyr"}
SMAX = 300.0

df = pd.read_csv("fly_AC_coexp_groups.csv")
both = df[df.group == "Both"]
def val(ct, g, col): return both[(both.cell_type == ct) & (both.gene == g)][col].iloc[0]
def rowlab(ct):
    ce = both[both.cell_type == ct]["coexp_pct"].iloc[0]
    n = int(both[both.cell_type == ct]["n"].iloc[0])
    return f"{LAB[ct]}  ({ce:.0f}% co-exp, n={n})"

cmap = plt.cm.viridis
vmax = float(np.ceil(both["mean_lognorm"].max() * 10) / 10)
norm = Normalize(0, vmax)

fig, ax = plt.subplots(figsize=(cm(16), cm(8)))
fig.subplots_adjust(left=0.20, right=0.78, top=0.82, bottom=0.30)
ys = list(range(len(ROWS)))[::-1]
for y, ct in zip(ys, ROWS):
    for xj, g in enumerate(ACS):
        ax.scatter(xj, y, s=max(val(ct, g, "pct_det"), 0.1) / 100 * SMAX,
                   c=[cmap(norm(val(ct, g, "mean_lognorm")))], edgecolors="black",
                   linewidths=0.4, zorder=3)
ax.set_xticks(range(len(ACS)))
ax.set_xticklabels([f"$\\it{{{g}}}$" for g in ACS], fontsize=10)
ax.set_yticks(ys); ax.set_yticklabels([rowlab(c) for c in ROWS], fontsize=9.5)
ax.set_xlim(-0.6, len(ACS) - 0.4); ax.set_ylim(-0.7, len(ROWS) - 0.3)
ax.grid(True, color="0.92", lw=0.4); ax.set_axisbelow(True); ax.tick_params(length=0)
ax.set_xlabel("$\\it{Drosophila}$ adenylyl cyclases", fontsize=10, labelpad=8)
ax.set_title("Adenylyl cyclase profile of Dop1R1/Dop2R co-expressing neurons",
             fontsize=10.5, pad=8)

# colour bar (upper right) and size legend (lower right), vertically separated
sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
cax = fig.add_axes([0.83, 0.52, 0.022, 0.30])
cb = fig.colorbar(sm, cax=cax); cb.set_label("Mean log-norm expression", fontsize=8.5)
cb.ax.tick_params(labelsize=7.5)
handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor="0.6",
                  markeredgecolor="black", markeredgewidth=0.3,
                  markersize=np.sqrt(p / 100 * SMAX), label=f"{p}%") for p in (10, 30, 60)]
fig.legend(handles=handles, title="Cells expressing\ngene (%)", loc="center",
           bbox_to_anchor=(0.89, 0.27), frameon=False, fontsize=8.5, title_fontsize=8.5,
           labelspacing=1.1, handletextpad=0.4, borderpad=0.3)

base = "fly_AC_coexp_dotplot"
fig.savefig(f"{base}.png", dpi=600, bbox_inches="tight", pad_inches=0.1)
fig.savefig(f"{base}.svg", bbox_inches="tight", pad_inches=0.1)
fig.savefig(f"{base}.pdf", bbox_inches="tight", pad_inches=0.1)
print("saved", base, "| vmax =", vmax)
