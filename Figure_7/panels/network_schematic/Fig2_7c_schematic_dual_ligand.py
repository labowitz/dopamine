#!/usr/bin/env python3
"""
Figure 2.7 panel c — DUAL-LIGAND variant.

Same five-tier scaffold as Fig2_7c_schematic.py (single dopamine ligand,
five DRDs), but generalized to TWO antagonistic-pair systems on the same
diagram:

  - Tier 0: two ligands — Dopamine (left) and Adenosine (right).
  - Tier 1: four receptors — DRD1, ADORA2A on the Gs side;
            DRD2, ADORA1 on the Gi side. The two pairs are clustered
            (DRD1 ↔ ADORA2A together, DRD2 ↔ ADORA1 together) with a
            visual gap between Gs- and Gi-coupled groups.
  - Tier 2 onward: identical to Fig2_7c_schematic.py — Gαs, Gαi, Gβγ
            transducers feeding the 9 AC isoforms feeding cAMP.

Adenosine receptors render at lower alpha than the canonical DRD pair
(but a little MORE prominent than the DRD3/4/5 fade in the single-ligand
schematic) — they're a parallel example, not the headline pair.

Edge convention (same as the canonical panel c):
  solid  = activation
  dashed = weak activation
  dotted = inhibition
  asterisk near AC end = Gαs co-activation required (Gβγ stim arm).

Run from this folder:
    python Fig2_7c_schematic_dual_ligand.py

Output (alongside this script):
    Fig2_7c_schematic_dual_ligand.{png,svg,pdf}
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D

# -- Project-root path setup --
SCRIPT_DIR = Path(__file__).resolve().parent
for _p in [SCRIPT_DIR, *SCRIPT_DIR.parents]:
    if (_p / ".project_root").exists():
        sys.path.insert(0, str(_p / "_shared"))
        break
import paths as P
from figure_style import apply_style, save_panel, cm_to_inch, FONT_SIZE

apply_style()
plt.rcParams["figure.constrained_layout.use"] = False

OUT_DIR = SCRIPT_DIR
OUT_BASENAME = "Fig2_7c_schematic_dual_ligand"

# ─── Colors (match Fig2_7c_schematic.py) ───────────────────────────────────
COLOR_GS     = "#E8792B"
COLOR_GI     = "#2E75B6"
COLOR_BG_POS = "#A06CB8"
COLOR_BG_NEG = "#4A1B72"
COLOR_BG     = "#7B3FA0"
COLOR_LIG    = "#888888"

# Faded (same-hue, lighter) variants used for the parallel adenosine
# system so circles render SOLID instead of alpha-blended — alpha causes
# underlying edge lines to bleed through the receptor markers.
# These approximate ~0.35 mix of the canonical color with white,
# i.e. quite faint — same hue, much lower saturation.
COLOR_GS_FADED  = "#F7D0B5"   # very faint peach, for ADORA2A
COLOR_GI_FADED  = "#B6CFE5"   # very faint blue,  for ADORA1
COLOR_LIG_FADED = "#C8C8C8"   # very faint gray,  for the Adenosine ligand

AC_COLORS = {
    "AC5":  "#F08361", "AC6":  "#B82E1E",
    "AC2":  "#C7A8D5", "AC4":  "#A06CB8", "AC7":  "#5E2A88",
    "AC1":  "#2D1B69",
    "AC3":  "#7AAEDC", "AC8":  "#1F4E8C",
    "AC9":  "#1F8C8C",
}

AC_SIGMOIDS = {
    "AC5":  (0.95, 7.5, 0.50),
    "AC6":  (1.00, 22.0, 0.50),
    "AC2":  (0.55, 5.0, 0.50),
    "AC4":  (0.55, 5.0, 0.50),
    "AC7":  (0.60, 5.5, 0.50),
    "AC1":  (0.75, 6.0, 0.50),
    "AC8":  (0.75, 5.5, 0.50),
    "AC3":  (0.40, 4.0, 0.50),
    "AC9":  (0.30, 3.0, 0.50),
}

AC_GROUPS = [
    ("Gβγ-amplifier",      ["AC2", "AC4", "AC7"]),
    ("Ca²⁺-driven",        ["AC3", "AC8"]),
    ("Weak Gs activator",  ["AC9"]),
    ("Gβγ-attenuator",     ["AC1"]),
    ("Gs-Gi integrator",   ["AC5", "AC6"]),
]

# ─── Ligand / receptor topology (DUAL) ─────────────────────────────────────
# Two ligand → two-receptor systems on the same canvas.
LIGAND_RECEPTORS = {
    "Dopamine":  ["DRD1", "DRD2"],     # canonical antagonistic DRD pair
    "Adenosine": ["ADORA2A", "ADORA1"],
}

# Order receptors left-to-right grouped BY LIGAND (each ligand sits
# directly above its receptor pair, lines short and uncrossed at the
# ligand→receptor tier). The crossings then surface at the receptor→Gα
# tier — DRD2 (left cluster) reaches across to Gαi (right) and ADORA2A
# (right cluster) reaches across to Gαs (left). That arrangement is
# what makes the figure's point: two ligand systems converge on the
# same downstream machinery.
#     DRD1, DRD2   |   ADORA2A, ADORA1
#     (dopamine)        (adenosine)
RECEPTORS_ORDER = ["DRD1", "DRD2", "ADORA2A", "ADORA1"]

# Receptor display color: DRD1/DRD2 use the canonical Gs/Gi hues; the
# adenosine receptors use the FADED variants (same hue, solid color)
# so that lines passing behind the circle don't bleed through.
REC_COLORS = {
    "DRD1":    COLOR_GS,
    "DRD2":    COLOR_GI,
    "ADORA2A": COLOR_GS_FADED,
    "ADORA1":  COLOR_GI_FADED,
}

# Ligand display color: dopamine in the canonical dark gray, adenosine
# in the faded gray (also solid, no alpha).
LIG_COLORS = {
    "Dopamine":  "#666666",
    "Adenosine": COLOR_LIG_FADED,
}

# Primary receptor → Gα couplings (canonical, hardcoded).
PRIMARY_COUPLINGS = [
    ("DRD1",    "Gαs"),
    ("ADORA2A", "Gαs"),
    ("DRD2",    "Gαi"),
    ("ADORA1",  "Gαi"),
]

# ─── Layout ────────────────────────────────────────────────────────────────
def build_positions():
    pos = {}

    # Tier 1 (receptors) — dopamine pair on the left, adenosine pair on
    # the right, with a visual gap between the two ligand clusters.
    # Layout: [DRD1] – intra – [DRD2] – inter – [ADORA2A] – intra – [ADORA1]
    intra_gap   = 1.60   # spacing inside a ligand pair
    inter_gap   = 3.00   # extra spacing between the dopamine / adenosine clusters
    cursor = 0.0
    raw_x = {}
    raw_x["DRD1"] = cursor
    cursor += intra_gap
    raw_x["DRD2"] = cursor
    cursor += inter_gap
    raw_x["ADORA2A"] = cursor
    cursor += intra_gap
    raw_x["ADORA1"] = cursor
    span = max(raw_x.values()) - min(raw_x.values())
    shift = -span / 2 - min(raw_x.values())
    for r in RECEPTORS_ORDER:
        pos[r] = (raw_x[r] + shift, 10)

    # Tier 0 (ligands) — center each ligand directly above the midpoint
    # of its own receptor pair. With the two pairs separated by inter_gap,
    # the ligands end up well-separated naturally and their feeder lines
    # are short, uncrossed V-shapes.
    for lig, recs in LIGAND_RECEPTORS.items():
        xs = [pos[r][0] for r in recs]
        pos[lig] = (sum(xs) / len(xs), 14)

    # Tier 2: aggregated transducers (same as canonical panel c)
    pos["Gαs"] = (-3.5, 6)
    pos["Gαi"] = ( 3.5, 6)
    pos["Gβγ"] = ( 0.0, 5.5)

    # Tier 3: AC isoforms (same layout as canonical panel c)
    ac_spacing = 1.55
    group_gap  = 0.45
    all_acs = []
    raw_xs = []
    cursor = 0.0
    for gi, (_, members) in enumerate(AC_GROUPS):
        for ac in members:
            all_acs.append(ac)
            raw_xs.append(cursor)
            cursor += ac_spacing
        if gi < len(AC_GROUPS) - 1:
            cursor += group_gap
    total_width = max(raw_xs) - min(raw_xs)
    shift = -total_width / 2
    for ac, xp in zip(all_acs, raw_xs):
        pos[ac] = (xp + shift, 1)

    pos["cAMP"] = (0, -3)
    return pos

# ─── Edge / node helpers (copied from canonical panel c) ───────────────────
def draw_edge(ax, p_from, p_to, color, lw=1.0, alpha=0.85, ls="solid",
              zorder=2, shrink=0.55):
    fx, fy = p_from
    tx, ty = p_to
    dx, dy = tx - fx, ty - fy
    L = np.hypot(dx, dy)
    if L < 1e-6:
        return (fx, fy), (tx, ty)
    ux, uy = dx / L, dy / L
    p_a = (fx + shrink * ux, fy + shrink * uy)
    p_b = (tx - shrink * ux, ty - shrink * uy)
    ax.plot([p_a[0], p_b[0]], [p_a[1], p_b[1]],
            color=color, linewidth=lw, alpha=alpha,
            linestyle=ls, zorder=zorder)
    return p_a, p_b

def draw_conditional_marker(ax, p_from, p_to, color,
                             frac=0.85, zorder=6):
    fx, fy = p_from
    tx, ty = p_to
    mx = fx + frac * (tx - fx)
    my = fy + frac * (ty - fy)
    ax.text(mx, my, "*", ha="center", va="center",
            fontsize=FONT_SIZE + 2, color=color, zorder=zorder,
            fontweight="bold")

def draw_sigmoid_node(ax, x, y, A, k, x0, color,
                       w=0.85, h=0.55, zorder=5, label=""):
    rect = mpatches.FancyBboxPatch(
        (x - w, y - h), 2 * w, 2 * h,
        boxstyle="round,pad=0.02,rounding_size=0.05",
        facecolor="white", edgecolor=color, linewidth=1.0,
        zorder=zorder,
    )
    ax.add_patch(rect)
    n_pts = 60
    t = np.linspace(0, 1, n_pts)
    y_sig = A / (1.0 + np.exp(-k * (t - x0)))
    inset_w = w * 0.78
    inset_h = h * 1.30
    sig_x = x - inset_w + t * (2 * inset_w)
    sig_y = (y - h * 0.55) + y_sig * inset_h
    ax.plot(sig_x, sig_y, color=color, linewidth=1.4, zorder=zorder + 1)
    ax.plot([x - inset_w, x + inset_w],
            [(y - h * 0.55), (y - h * 0.55)],
            color="#cccccc", linewidth=0.4, zorder=zorder + 0.2)
    if label:
        ax.text(x, y - h - 0.15, label, ha="center", va="top",
                fontsize=FONT_SIZE, color="black", zorder=zorder + 1)

# ─── Main ─────────────────────────────────────────────────────────────────
def main():
    pos = build_positions()
    all_acs = [ac for _, members in AC_GROUPS for ac in members]

    WIDTH_CM = 17.4
    HEIGHT_CM = 12.0
    fig, ax = plt.subplots(figsize=(cm_to_inch(WIDTH_CM), cm_to_inch(HEIGHT_CM)))
    ax.set_axis_off()

    # ── Tier 0 → 1: each ligand → its two receptors. Use the same
    # faded-gray hue as the adenosine ligand for the adenosine edges
    # so the whole adenosine subsystem reads as visually softer
    # WITHOUT relying on alpha (which would let receptor-circle backings
    # bleed through).
    for lig, recs in LIGAND_RECEPTORS.items():
        edge_col = "#888888" if lig == "Dopamine" else COLOR_LIG_FADED
        for r in recs:
            ax.plot([pos[lig][0], pos[r][0]],
                    [pos[lig][1], pos[r][1]],
                    color=edge_col, lw=0.8, alpha=0.55, zorder=1)

    # ── Tier 1 → 2: receptor → Gα family node. Primary couplings only.
    # Edge color follows the receptor's display color (faded for ADORAs)
    # and is rendered SOLID (no alpha-fade) so the line stays crisp.
    for src, tgt in PRIMARY_COUPLINGS:
        ax.plot([pos[src][0], pos[tgt][0]], [pos[src][1], pos[tgt][1]],
                color=REC_COLORS[src], linestyle="solid", linewidth=1.4,
                alpha=0.85, zorder=2)

    # ── Tier 2 → 2.5: Gαs and Gαi both produce Gβγ.
    draw_edge(ax, pos["Gαs"], pos["Gβγ"], COLOR_BG,
              lw=1.0, alpha=0.75, ls="solid", zorder=3)
    draw_edge(ax, pos["Gαi"], pos["Gβγ"], COLOR_BG,
              lw=1.0, alpha=0.75, ls="solid", zorder=3)

    # ── Tier 2 → 3: identical to canonical panel c.
    # Solid = activation, dashed = weak, dotted = inhibition.

    # Gαs → all 9 ACs (solid)
    for ac in all_acs:
        draw_edge(ax, pos["Gαs"], pos[ac], COLOR_GS,
                  lw=0.7, alpha=0.55, zorder=3, ls="solid", shrink=0.7)

    # Gαi → AC1, AC5, AC6 (dotted, inhibition)
    for ac in ["AC1", "AC5", "AC6"]:
        draw_edge(ax, pos["Gαi"], pos[ac], COLOR_GI,
                  lw=1.0, alpha=0.85, zorder=4, ls="dotted", shrink=0.7)

    # Gβγ stim full (solid + asterisk) → AC2/4/7 (Gβγ-amplifier)
    for ac in ["AC2", "AC4", "AC7"]:
        p_a, p_b = draw_edge(ax, pos["Gβγ"], pos[ac], COLOR_BG_POS,
                              lw=0.9, alpha=0.85, zorder=4,
                              ls="solid", shrink=0.7)
        draw_conditional_marker(ax, p_a, p_b, COLOR_BG_POS, frac=0.88)

    # Gβγ stim weak (dashed + asterisk) → AC5/AC6
    for ac in ["AC5", "AC6"]:
        p_a, p_b = draw_edge(ax, pos["Gβγ"], pos[ac], COLOR_BG_POS,
                              lw=0.9, alpha=0.85, zorder=4,
                              ls="dashed", shrink=0.7)
        draw_conditional_marker(ax, p_a, p_b, COLOR_BG_POS, frac=0.88)

    # Gβγ inhibition (dotted) → AC1, AC3
    for ac in ["AC1", "AC3"]:
        draw_edge(ax, pos["Gβγ"], pos[ac], COLOR_BG_NEG,
                  lw=0.9, alpha=0.85, zorder=4, ls="dotted", shrink=0.7)

    # ── Tier 3 → 4: AC → cAMP (gray)
    for ac in all_acs:
        draw_edge(ax, pos[ac], pos["cAMP"], COLOR_LIG,
                  lw=0.5, alpha=0.5, zorder=1, shrink=0.7)

    # ─── Nodes ───────────────────────────────────────────────────────────
    # Tier 0: ligand markers — solid color (canonical dark gray for
    # dopamine, faded gray for adenosine).
    for lig in LIGAND_RECEPTORS:
        col = LIG_COLORS[lig]
        ax.scatter(pos[lig][0], pos[lig][1], s=160, c=col,
                   marker="o", edgecolors="white", linewidths=0.5, zorder=5)
        # Label color: black for dopamine, faded gray for adenosine so
        # the whole adenosine subsystem reads as visually softer.
        label_col = "black" if lig == "Dopamine" else "#555555"
        ax.text(pos[lig][0], pos[lig][1] + 0.5, lig,
                ha="center", va="bottom",
                fontsize=FONT_SIZE + 1, color=label_col)

    # Tier 1: receptors — solid color, no alpha. Adenosine receptors
    # use the same-hue faded variants so the lines passing through them
    # don't bleed through the marker.
    for r in RECEPTORS_ORDER:
        ax.scatter(pos[r][0], pos[r][1], s=160, c=REC_COLORS[r],
                   marker="o", edgecolors="white", linewidths=0.6,
                   zorder=5)
        ax.text(pos[r][0], pos[r][1] - 0.75, r,
                ha="center", va="top",
                fontsize=FONT_SIZE, color=REC_COLORS[r])

    # Tier 2: aggregated transducer nodes
    for nm, col in [("Gαs", COLOR_GS), ("Gαi", COLOR_GI), ("Gβγ", COLOR_BG)]:
        ax.scatter(pos[nm][0], pos[nm][1], s=220, c=col, marker="D",
                   edgecolors="white", linewidths=0.7, zorder=5)
        ax.text(pos[nm][0], pos[nm][1] - 0.75, nm,
                ha="center", va="top",
                fontsize=FONT_SIZE + 1, color=col)

    # Tier 3: AC sigmoid nodes with labels
    for ac in all_acs:
        A, k, x0 = AC_SIGMOIDS[ac]
        draw_sigmoid_node(ax, pos[ac][0], pos[ac][1], A, k, x0,
                           color=AC_COLORS[ac],
                           w=0.70, h=0.42,
                           zorder=5, label=ac)

    # Tier 4: cAMP terminus
    ax.scatter(pos["cAMP"][0], pos["cAMP"][1], s=260, c="#444444",
               marker="o", edgecolors="white", linewidths=0.6, zorder=5)
    ax.text(pos["cAMP"][0], pos["cAMP"][1] - 0.85, "cAMP",
            ha="center", va="top", fontsize=FONT_SIZE + 1, color="black")

    # ─── Legend ──────────────────────────────────────────────────────────
    leg_action = [
        Line2D([0], [0], color="black", lw=1.4, linestyle="solid",
               label="Activation"),
        Line2D([0], [0], color="black", lw=1.4, linestyle="dashed",
               label="Weak activation"),
        Line2D([0], [0], color="black", lw=1.4, linestyle="dotted",
               label="Inhibition"),
        Line2D([0], [0], color="none", marker="*", markersize=7,
               markerfacecolor="black", markeredgecolor="black",
               label="Requires Gαs co-activation"),
    ]
    ax.legend(handles=leg_action, loc="upper left",
              bbox_to_anchor=(0.0, 0.99),
              fontsize=FONT_SIZE, title_fontsize=FONT_SIZE,
              frameon=False)

    # Tier labels on the left margin
    for y, lbl in [(14, "Ligand"), (10, "Receptor"),
                    (6, "Transducer"),
                    (1, "Effector\n(AC isoform)"),
                    (-3, "Output")]:
        ax.text(-10.5, y, lbl, ha="right", va="center",
                fontsize=FONT_SIZE, color="#666666", style="italic")

    ax.set_xlim(-12, 9.5)
    ax.set_ylim(-4.5, 16)

    out = OUT_DIR / OUT_BASENAME
    save_panel(fig, str(out), formats=("svg", "pdf", "png"))
    print(f"Saved: {out}.svg")
    print(f"Saved: {out}.pdf")
    print(f"Saved: {out}.png")
    plt.close(fig)

if __name__ == "__main__":
    main()
