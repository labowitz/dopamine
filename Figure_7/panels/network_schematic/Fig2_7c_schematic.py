#!/usr/bin/env python3
"""
Figure 2.7 panel c — Antagonistic-pair signaling schematic with the AC
integration layer and Gβγ as an explicit output of Gi receptor activation.

Adapted from Fig 2.1a's network code (`Fig2_1/panel_a_network/`):
  - Tier 0: ligand (dopamine — illustrative; the framework generalizes)
  - Tier 1: DRD1–DRD5 receptors (orange = Gs-coupled, blue = Gi-coupled)
  - Tier 2: Gα subunits + Gβγ (NEW)
  - Tier 3: AC1–AC9 grouped by functional group (NEW)
  - Tier 4: cAMP terminus (NEW)

Edges from data (GPCRdb consensus, same as Fig 2.1a):
  - Receptor → Gα subunit, colored by Gs/Gi family, styled by coupling rank.

Edges added by mechanism (manual, schematic-only):
  - Gi-coupled receptors → Gβγ (every Gi-receptor activation releases Gβγ).
  - Gαs subunits → all ACs (stimulation, +).
  - Gαi subunits → AC5/AC6 (Gs-Gi integrator) and AC1 (Gβγ-attenuator)
    — direct catalytic-core inhibition (−).
  - Gβγ → AC2/AC4/AC7 (Gβγ-amplifier) — Gs-conditional activation (solid +
    asterisk).
  - Gβγ → AC5/AC6 — Gs-conditional WEAK activation (dashed + asterisk).
  - Gβγ → AC1, AC3 (Gβγ-attenuator class) — separate-site inhibition
    (dotted).
  - AC8 is Gβγ-INSENSITIVE; not connected to the Gβγ node.

Edge convention:
  solid = activation, dashed = weak activation, dotted = inhibition,
  asterisk near AC = Gαs co-activation required.
  - Each AC → cAMP (gray, all converging on cAMP).

Run from this folder:
    python Fig2_7c_schematic.py

Output (alongside this script):
    Fig2_7c_schematic.{png,svg,pdf}
"""
import sys, re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, FancyArrowPatch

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

DATA_XLSX = P.PROJECT_ROOT / "data" / "neurotransmitter_couplings.xlsx"
OUT_DIR = SCRIPT_DIR
OUT_BASENAME = "Fig2_7c_schematic"

# ─── Colors ────────────────────────────────────────────────────────────────
COLOR_GS     = "#E8792B"   # orange (thesis canonical)
COLOR_GI     = "#2E75B6"   # blue (thesis canonical)
COLOR_BG_POS = "#A06CB8"   # light purple — Gβγ stimulatory arm
COLOR_BG_NEG = "#4A1B72"   # dark purple — Gβγ inhibitory arm
COLOR_BG     = "#7B3FA0"   # mid purple — Gβγ node itself
COLOR_LIG    = "#888888"   # gray — generic ligand edges

# AC functional-group colors (match panel_ab figure)
AC_COLORS = {
    "AC5":  "#F08361", "AC6":  "#B82E1E",
    "AC2":  "#C7A8D5", "AC4":  "#A06CB8", "AC7":  "#5E2A88",
    "AC1":  "#2D1B69",
    "AC3":  "#7AAEDC", "AC8":  "#1F4E8C",
    "AC9":  "#1F8C8C",
}

# Per-AC sigmoid response shape: (amplitude_A, steepness_k, midpoint_x0).
# Amplitude reflects approximate maximal cAMP output relative to other ACs;
# steepness reflects the cooperativity of the Gαs (and co-stimulator)
# response. Numbers are illustrative for the schematic, not fitted from
# a specific dataset.
AC_SIGMOIDS = {
    # Group III (catalytically dominant Gs/Gi integrators)
    "AC5":  (0.95, 7.5, 0.50),
    "AC6":  (1.00, 22.0, 0.50),   # near-step response (very steep)
    # Group II (Gβγ-potentiated): moderate amplitude, conditional kick from Gβγ
    "AC2":  (0.55, 5.0, 0.50),
    "AC4":  (0.55, 5.0, 0.50),
    "AC7":  (0.60, 5.5, 0.50),
    # Group I (Ca/CaM-stim, Gβγ-inhibited): coincidence-detector style
    "AC1":  (0.75, 6.0, 0.50),
    "AC8":  (0.75, 5.5, 0.50),
    "AC3":  (0.40, 4.0, 0.50),    # weak Ca-stim; CaMKII negative feedback
    # Group IV (forskolin-insensitive, weakly Gαs-stim)
    "AC9":  (0.30, 3.0, 0.50),
}

# Functional groups, in the order they appear left-to-right in tier 3.
# Ordering chosen so the three Gαi-inhibited cyclases (AC1, AC5, AC6)
# cluster on the right side, beneath the Gαi node — keeps Gαi → AC edges
# short and uncrossed.
AC_GROUPS = [
    ("Gβγ-amplifier",      ["AC2", "AC4", "AC7"]),
    ("Ca²⁺-driven",        ["AC3", "AC8"]),
    ("Weak Gs activator",  ["AC9"]),
    ("Gβγ-attenuator",     ["AC1"]),
    ("Gs-Gi integrator",   ["AC5", "AC6"]),
]

# ─── Receptor / G-protein definitions (reuse Fig 2.1a) ────────────────────
DOPAMINE_RECS = ["DRD1", "DRD5", "DRD2", "DRD3", "DRD4"]
REC_COLORS = {"DRD1": COLOR_GS, "DRD5": COLOR_GS,
              "DRD2": COLOR_GI, "DRD3": COLOR_GI, "DRD4": COLOR_GI}
GS_RECS = ["DRD1", "DRD5"]
GI_RECS = ["DRD2", "DRD3", "DRD4"]

SUBUNIT_TO_FAM = {
    "GsL": "Gs", "GsS": "Gs", "Golf": "Gs",
    "Gi1": "Gi/o", "Gi2": "Gi/o", "Gi3": "Gi/o",
    "Ggust": "Gi/o", "Gz": "Gi/o", "GoA": "Gi/o", "GoB": "Gi/o",
}
FAM_COLORS = {"Gs": COLOR_GS, "Gi/o": COLOR_GI}
NETWORK_FAMILIES = ["Gs", "Gi/o"]
FAM_ORDER = {"Gs": 0, "Gi/o": 1}

# ─── Extract receptor → Gα subunit edges from GPCRdb ──────────────────────
def extract_dopamine_subunit_network(xlsx_path):
    df = pd.read_excel(xlsx_path, sheet_name="Families data", header=[0, 1])
    df.columns = pd.MultiIndex.from_tuples(
        [(str(a).strip(), str(b).strip()) for a, b in df.columns]
    )
    mask = (
        (df[("Source", "Lab")].astype(str).str.strip().str.lower() == "gproteindb")
        & (df[("Source", "Biosensor")].astype(str).str.strip().str.lower() == "merged data")
    )
    df_merged = df[mask].copy()

    edges = []
    rank_pat = re.compile(r"\b([1-4])\s*[\'′’]?\s*\Z")

    for _, row in df_merged.iterrows():
        receptor = str(row[("Receptor", "Uniprot")]).strip()
        if receptor not in DOPAMINE_RECS:
            continue

        fam_ranks = {f: "" for f in FAM_ORDER}
        for fam in FAM_ORDER:
            raw = str(row[("Family rank orders", fam)]).strip()
            m = rank_pat.search(raw)
            if m:
                fam_ranks[fam] = m.group(1) + "'"

        for sub, fam in SUBUNIT_TO_FAM.items():
            if fam not in NETWORK_FAMILIES:
                continue
            try:
                val = pd.to_numeric(
                    row[("% of 1' G protein subtype", sub)], errors="coerce"
                )
                if pd.notna(val) and val > 0:
                    edges.append({
                        "source": receptor, "target": sub, "family": fam,
                        "rank_order": fam_ranks[fam] if fam_ranks[fam] else "4'",
                        "strength": val,
                    })
            except KeyError:
                continue

    edges_df = pd.DataFrame(edges)
    # Re-rank after removing Gq/11 and G12/13
    for rec in edges_df["source"].unique():
        mask_r = edges_df["source"] == rec
        old_ranks = sorted(edges_df.loc[mask_r, "rank_order"].unique(),
                            key=lambda r: int(r[0]))
        remap = {old: f"{i+1}'" for i, old in enumerate(old_ranks)}
        edges_df.loc[mask_r, "rank_order"] = edges_df.loc[mask_r, "rank_order"].map(remap)
    return edges_df

# ─── Layout positions ──────────────────────────────────────────────────────
def build_positions():
    """Five-tier layout: ligand / receptors / aggregated transducers / ACs / cAMP.

    Tier 2 collapses Gαs subunits into a single 'Gαs' node, Gαi/o subunits
    into 'Gαi', and adds 'Gβγ' as a third transducer node. Subunit-level
    detail belongs to Fig 2.1a; the integration logic at the AC layer is
    what this schematic exists to communicate.
    """
    pos = {}

    # Tier 0: ligand
    pos["Dopamine"] = (0, 14)

    # Tier 1: receptors (5) — Gs first, Gi after
    rec_spacing = 2.4
    rec_x_start = -(len(DOPAMINE_RECS) - 1) * rec_spacing / 2
    for i, r in enumerate(DOPAMINE_RECS):
        pos[r] = (rec_x_start + i * rec_spacing, 10)

    # Tier 2: Gαs (left) and Gαi (right) at the same level. Both
    # heterotrimers release Gβγ on receptor activation, so Gβγ sits as
    # a centered intermediate node JUST BELOW the Gαs/Gαi level — the
    # Gαs↔Gβγ and Gαi↔Gβγ edges then run almost horizontally.
    pos["Gαs"]  = (-3.5, 6)
    pos["Gαi"]  = ( 3.5, 6)
    pos["Gβγ"]  = ( 0.0, 5.5)   # nearly at Gα height, slightly below

    # Tier 3: AC isoforms (9) grouped by function across full width.
    # A small extra gap between functional groups separates them
    # spatially without forcing rotated labels.
    ac_spacing = 1.55
    group_gap  = 0.45    # extra padding between adjacent functional groups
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

    # Tier 4: cAMP terminus
    pos["cAMP"] = (0, -3)

    return pos

# ─── Edge style helpers ────────────────────────────────────────────────────
def draw_edge(ax, p_from, p_to, color, lw=1.0, alpha=0.85, ls="solid",
              zorder=2, shrink=0.55):
    """Draw a plain line edge (no arrowhead, no T-bar). The shrink leaves
    a small gap at each end so the line doesn't enter the source or
    target node markers."""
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
                             frac=0.85, fontsize=None, zorder=6):
    """Place a small asterisk near the target end of an edge to flag a
    Gαs-co-activation requirement (Gβγ-mediated stimulation depends on
    concurrent Gαs input at the catalytic core)."""
    fx, fy = p_from
    tx, ty = p_to
    mx = fx + frac * (tx - fx)
    my = fy + frac * (ty - fy)
    ax.text(mx, my, "*", ha="center", va="center",
            fontsize=(FONT_SIZE + 2) if fontsize is None else fontsize,
            color=color, zorder=zorder, fontweight="bold")

def draw_action_marker(ax, p_from, p_to, sign, color,
                        frac=0.78, radius=0.30, zorder=6):
    """Place a small circle with '+' or '−' near the target end of an
    edge running from p_from to p_to. `frac` is how far along the edge
    the marker sits (0 = source, 1 = target)."""
    fx, fy = p_from
    tx, ty = p_to
    mx = fx + frac * (tx - fx)
    my = fy + frac * (ty - fy)
    circle = mpatches.Circle((mx, my), radius=radius,
                              facecolor="white",
                              edgecolor=color, linewidth=1.0,
                              zorder=zorder)
    ax.add_patch(circle)
    label = "+" if sign == "+" else "−"
    ax.text(mx, my, label, ha="center", va="center",
            fontsize=FONT_SIZE + 1, color=color,
            zorder=zorder + 0.2)

def draw_sigmoid_node(ax, x, y, A, k, x0, color,
                       w=0.85, h=0.55, zorder=5, label=""):
    """Render an AC node as a small rectangle containing a sigmoid
    response curve. The rectangle is `2w × 2h` in data units, centered
    at (x, y). The curve uses logistic shape y = A / (1 + exp(-k(t-x0)))
    with t in [0, 1] mapped to the rectangle's interior.

    A label below the rectangle gives the AC name (e.g., 'AC5')."""
    # Background rectangle
    rect = mpatches.FancyBboxPatch(
        (x - w, y - h), 2 * w, 2 * h,
        boxstyle="round,pad=0.02,rounding_size=0.05",
        facecolor="white", edgecolor=color, linewidth=1.0,
        zorder=zorder,
    )
    ax.add_patch(rect)
    # Sigmoid curve
    n_pts = 60
    t = np.linspace(0, 1, n_pts)
    y_sig = A / (1.0 + np.exp(-k * (t - x0)))
    # Scale curve to inset 75% of the rectangle's width and 75% of height
    inset_w = w * 0.78
    inset_h = h * 1.30
    sig_x = x - inset_w + t * (2 * inset_w)
    # Center the sigmoid vertically: amplitude A maps to inset_h * A
    sig_y = (y - h * 0.55) + y_sig * inset_h
    ax.plot(sig_x, sig_y, color=color, linewidth=1.4, zorder=zorder + 1)
    # Faint baseline (y = 0)
    ax.plot([x - inset_w, x + inset_w],
            [(y - h * 0.55), (y - h * 0.55)],
            color="#cccccc", linewidth=0.4, zorder=zorder + 0.2)
    # Label below the rectangle
    if label:
        ax.text(x, y - h - 0.15, label, ha="center", va="top",
                fontsize=FONT_SIZE, color="black", zorder=zorder + 1)

# ─── Main ─────────────────────────────────────────────────────────────────
def main():
    df_edges = extract_dopamine_subunit_network(DATA_XLSX)
    print(f"Edges from data: {len(df_edges)} across "
          f"{df_edges['source'].nunique()} receptors")

    pos = build_positions()
    all_acs = [ac for _, members in AC_GROUPS for ac in members]

    WIDTH_CM = 17.4
    HEIGHT_CM = 12.0
    fig, ax = plt.subplots(figsize=(cm_to_inch(WIDTH_CM), cm_to_inch(HEIGHT_CM)))
    ax.set_axis_off()

    # ── Tier 0 → 1: ligand → receptors (gray).
    # DRD3/DRD4/DRD5 are not relevant to this work — render their edges
    # at very low opacity so they recede without disappearing entirely.
    FADED_RECS = {"DRD3", "DRD4", "DRD5"}
    REC_FADE_ALPHA = 0.20    # alpha for faded receptors (circles, labels, edges)
    REC_FULL_ALPHA = 1.00    # alpha for emphasized receptors (DRD1, DRD2)
    for r in DOPAMINE_RECS:
        a = 0.15 if r in FADED_RECS else 0.55
        ax.plot([pos["Dopamine"][0], pos[r][0]],
                [pos["Dopamine"][1], pos[r][1]],
                color=COLOR_LIG, lw=0.8, alpha=a, zorder=1)

    # ── Tier 1 → 2: receptor → Gαs / Gαi — primary couplings only
    # (secondary ones removed for visual clarity at this schematic level).
    df_edges["fam_node"] = df_edges["family"].map({"Gs": "Gαs", "Gi/o": "Gαi"})
    rec_to_fam = (df_edges[df_edges["rank_order"] == "1'"]
                  .drop_duplicates(["source", "fam_node"]))
    for _, row in rec_to_fam.iterrows():
        src, tgt = row["source"], row["fam_node"]
        a = REC_FADE_ALPHA if src in FADED_RECS else 0.85
        ax.plot([pos[src][0], pos[tgt][0]], [pos[src][1], pos[tgt][1]],
                color=FAM_COLORS[row["family"]],
                linestyle="solid", linewidth=1.4,
                alpha=a, zorder=2)

    # ── Tier 2 → 2.5: Gαs and Gαi both produce Gβγ on receptor activation.
    # Solid mid-purple lines (positive output: "this heterotrimer
    # releases Gβγ"). No marker — there's no stim/inhib action here.
    draw_edge(ax, pos["Gαs"], pos["Gβγ"], COLOR_BG,
              lw=1.0, alpha=0.75, ls="solid", zorder=3)
    draw_edge(ax, pos["Gαi"], pos["Gβγ"], COLOR_BG,
              lw=1.0, alpha=0.75, ls="solid", zorder=3)

    # ── Tier 2 → 3: direct interactions only.
    # Three-state convention:
    #   solid   = full activation
    #   dashed  = weak activation
    #   dotted  = inhibition
    # An asterisk near the target end of a Gβγ stim edge marks
    # Gαs-co-activation dependence (Gβγ alone cannot drive these ACs).

    # Gαs (orange) → ALL 9 ACs (stim, solid)
    for ac in all_acs:
        draw_edge(ax, pos["Gαs"], pos[ac], COLOR_GS,
                  lw=0.7, alpha=0.55, zorder=3, ls="solid", shrink=0.7)

    # Gαi (blue) → AC1, AC5, AC6 (catalytic-core inhibition, dotted)
    for ac in ["AC1", "AC5", "AC6"]:
        draw_edge(ax, pos["Gαi"], pos[ac], COLOR_GI,
                  lw=1.0, alpha=0.85, zorder=4, ls="dotted", shrink=0.7)

    # Gβγ stim arm — full activation (solid) → AC2, AC4, AC7
    # (Gβγ-amplifier class). All three require Gαs co-activation, so we
    # mark them with an asterisk near the AC end.
    for ac in ["AC2", "AC4", "AC7"]:
        p_a, p_b = draw_edge(ax, pos["Gβγ"], pos[ac], COLOR_BG_POS,
                              lw=0.9, alpha=0.85, zorder=4,
                              ls="solid", shrink=0.7)
        draw_conditional_marker(ax, p_a, p_b, COLOR_BG_POS, frac=0.88)

    # Gβγ stim arm — WEAK activation (dashed) → AC5, AC6.
    # Gβγ produces a small additional kick on top of Gαs at the
    # Gs-Gi integrators; the dominant input here is still Gαs, with
    # Gαi providing the gain control. Also Gαs-conditional → asterisk.
    for ac in ["AC5", "AC6"]:
        p_a, p_b = draw_edge(ax, pos["Gβγ"], pos[ac], COLOR_BG_POS,
                              lw=0.9, alpha=0.85, zorder=4,
                              ls="dashed", shrink=0.7)
        draw_conditional_marker(ax, p_a, p_b, COLOR_BG_POS, frac=0.88)

    # Gβγ inhib arm (dark purple, dotted) → AC1 and AC3.
    # AC1 is the canonical Gβγ-inhibited cyclase (also Gαi-inhibited at
    # the catalytic core — both negative inputs converge on AC1).
    # AC3 is also reported to be Gβγ-inhibited (Sadana & Dessauer 2009;
    # Dessauer et al. 2017 Pharm Rev).
    # AC8, the third Group I (Ca²⁺/CaM-stim) cyclase, is the Gβγ-INSENSITIVE
    # outlier and is NOT connected to the Gβγ node.
    for ac in ["AC1", "AC3"]:
        draw_edge(ax, pos["Gβγ"], pos[ac], COLOR_BG_NEG,
                  lw=0.9, alpha=0.85, zorder=4, ls="dotted", shrink=0.7)

    # ── Tier 3 → 4: AC isoforms → cAMP (gray lines, all converging).
    for ac in all_acs:
        draw_edge(ax, pos[ac], pos["cAMP"], COLOR_LIG,
                  lw=0.5, alpha=0.5, zorder=1, shrink=0.7)

    # ─── Nodes ───────────────────────────────────────────────────────────
    # Tier 0
    ax.text(pos["Dopamine"][0], pos["Dopamine"][1] + 0.5,
            "Dopamine (or other ligand)",
            ha="center", va="bottom", fontsize=FONT_SIZE + 1, color="black")
    ax.scatter(pos["Dopamine"][0], pos["Dopamine"][1], s=160, c="#666666",
               marker="o", edgecolors="white", linewidths=0.5, zorder=5)

    # Tier 1: receptors. DRD3/DRD4/DRD5 fade because they're not the
    # focus of this work — DRD1 (Gs) and DRD2 (Gi) are the headline pair.
    for r in DOPAMINE_RECS:
        a = REC_FADE_ALPHA if r in FADED_RECS else REC_FULL_ALPHA
        ax.scatter(pos[r][0], pos[r][1], s=160, c=REC_COLORS[r], marker="o",
                   edgecolors="white", linewidths=0.6, zorder=5, alpha=a)
        ax.text(pos[r][0], pos[r][1] - 0.75, r, ha="center", va="top",
                fontsize=FONT_SIZE, color=REC_COLORS[r], alpha=a)

    # Tier 2: aggregated transducer nodes (large diamonds)
    for nm, col in [("Gαs", COLOR_GS), ("Gαi", COLOR_GI), ("Gβγ", COLOR_BG)]:
        ax.scatter(pos[nm][0], pos[nm][1], s=220, c=col, marker="D",
                   edgecolors="white", linewidths=0.7, zorder=5)
        ax.text(pos[nm][0], pos[nm][1] - 0.75, nm, ha="center", va="top",
                fontsize=FONT_SIZE + 1, color=col)

    # Tier 3: AC nodes — sigmoid response mini-plots, one per isoform.
    # Per-AC labels are shown beneath each rectangle. Functional-group
    # bracket labels are intentionally omitted: panel A's vertical AC
    # legend already names the groups, and the spatial clustering on
    # this row carries the same grouping visually.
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
    # Line style encodes interaction sign and strength:
    #   solid   = activation
    #   dashed  = weak activation
    #   dotted  = inhibition
    # An asterisk on a Gβγ stim edge marks Gαs-co-activation dependence.
    # Edge color encodes transducer (orange = Gαs, blue = Gαi,
    # purple = Gβγ) and is also named on the transducer nodes themselves.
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
