#!/usr/bin/env python3
"""
Figure 2.7 panels a + b: antagonistic-pair populations and their AC composition.

Top "shared" block (yellow background) shows the six striatal medium-spiny-
neuron annotations (iMSN, dMSN, MSN-general; caudate + putamen) with three
panels per row: dopamine receptor stack (D1+D2), shared AC composition,
adenosine receptor stack (A1+A2A). All three columns are pulled from the
SAME pseudobulk, so the AC bar is the actual cyclase composition viewed
once rather than duplicated on each side.

Bottom block shows the highest-scoring populations UNIQUE to each family:
left half = dopamine-only (non-MSN striatal: SNc dopaminergic, striatal
inhibitory interneurons, GPi glutamatergic); right half = adenosine-only
(cortical projection neurons in dlPFC, ACC, S1, MTG, etc.). Each row keeps
its own AC bar.

Bottom of the figure: AC functional-group legend banner with Gi-sensitive
vs Gi-insensitive meta-divider.

Canvas: 17.4 cm wide (Cell Systems full-width). Arial 7 pt via figure_style.

Inputs (all under Fig2_7/motif_analysis_code/data/):
    raw_perpseudobulk/dopamine_raw_lognorm_perpseudobulk.csv
    raw_perpseudobulk/adenosine_raw_lognorm_perpseudobulk.csv
    raw_perpseudobulk/adenylyl_cyclase_raw_lognorm_perpseudobulk.csv
    motif_results/dopamine_eng.../tables/*_with_region_group.csv
    motif_results/adenosine_eng.../tables/*_with_region_group.csv
    motif_results/adenylyl_cyclase_eng.../tables/*_with_region_group.csv

Usage (from this folder):
    python Fig2_7ab_da_aden_joint.py
    python Fig2_7ab_da_aden_joint.py --top 12

Output (alongside this script):
    Fig2_7ab_da_aden_joint.{png,svg}
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

# -- Project-root path setup via paths.py --
SCRIPT_DIR = Path(__file__).resolve().parent
for _p in [SCRIPT_DIR, *SCRIPT_DIR.parents]:
    if (_p / ".project_root").exists():
        sys.path.insert(0, str(_p / "_shared"))
        break
import paths as P
from figure_style import apply_style, cm_to_inch, FONT_SIZE
apply_style()
plt.rcParams["figure.constrained_layout.use"] = False

FIG2_7 = P.fig_dir("2.7")
RAW_DIR    = FIG2_7 / "motif_analysis_code" / "data" / "raw_perpseudobulk"
RAW_AC     = RAW_DIR / "adenylyl_cyclase_raw_lognorm_perpseudobulk.csv"
MOTIF_DIR  = FIG2_7 / "motif_analysis_code" / "data" / "motif_results"
AC_PROF_CSV = MOTIF_DIR / "adenylyl_cyclase_eng15_minexpr10_thr1p40_minkhits1" / \
              "tables" / \
              "adenylyl cyclase_profiles_adenylyl cyclase_eng15_minexpr10_thr1p40_minkhits1_k14_with_region_group.csv"
OUT_DIR = SCRIPT_DIR    # render directly into the panel folder
OUT_BASENAME = "Fig2_7ab_da_aden_joint_CB"

# ──────────────────────────────────────────────────────────────────────────
# Family configurations
# ──────────────────────────────────────────────────────────────────────────
class FamCfg:
    def __init__(self, name, pretty, motif_dir, motif_csv, raw_csv, gs, gi,
                 display_gs, display_gi):
        self.name = name; self.pretty = pretty
        self.motif_dir = motif_dir; self.motif_csv = motif_csv
        self.raw_csv = raw_csv
        # Full family lists used for ranking / pair-purity score:
        self.gs = gs; self.gi = gi
        # Reduced subsets actually shown in the receptor-stack visualization
        # (drop low-expression noise like DRD3/4/5 and ADORA2B/3).
        self.display_gs = display_gs
        self.display_gi = display_gi

DOPAMINE = FamCfg(
    name="dopamine", pretty="Dopamine",
    motif_dir="dopamine_eng15_minexpr10_thr1p40_minkhits1",
    motif_csv="dopamine_profiles_dopamine_eng15_minexpr10_thr1p40_minkhits1_k11_with_region_group.csv",
    raw_csv="dopamine_raw_lognorm_perpseudobulk.csv",
    gs=["DRD1", "DRD5"],
    gi=["DRD2", "DRD3", "DRD4"],
    display_gs=["DRD1"],
    display_gi=["DRD2"],
)
ADENOSINE = FamCfg(
    name="adenosine", pretty="Adenosine",
    motif_dir="adenosine_eng15_minexpr10_thr1p40_minkhits1",
    motif_csv="adenosine_profiles_adenosine_eng15_minexpr10_thr1p40_minkhits1_k11_with_region_group.csv",
    raw_csv="adenosine_raw_lognorm_perpseudobulk.csv",
    gs=["ADORA2A", "ADORA2B"],
    gi=["ADORA1", "ADORA3"],
    display_gs=["ADORA2A"],
    display_gi=["ADORA1"],
)

# Family-specific receptor palette: Gs = canonical orange, Gi = canonical blue.
# We only color the displayed receptors (not the full family).
def family_palette(cfg):
    pal = {}
    for g in cfg.display_gs: pal[g] = "#E8792B"   # Gs orange
    for g in cfg.display_gi: pal[g] = "#2E75B6"   # Gi blue
    return pal

# ──────────────────────────────────────────────────────────────────────────
# AC functional groups (5; AC10 dropped)
# ──────────────────────────────────────────────────────────────────────────
ACS = [f"ADCY{i}" for i in range(1, 10)]
AC_COLORS = {
    # Gαi-attenuator
    "ADCY5":  "#FFA45C", "ADCY6":  "#954200",
    # Gβγ-amplifier
    "ADCY2":  "#72FFD9", "ADCY4":  "#009E73", "ADCY7":  "#00573F",
    # Gβγ-attenuator
    "ADCY1":  "#F0E442",
    # Gi-insensitive Ca cyclase
    "ADCY3":  "#06A5FF", "ADCY8":  "#00476E",
    # Forskolin-insensitive
    "ADCY9":  "#66CCEE",
}
# Each entry: (group name, sub-description, members, gi_section)
# gi_section is "sensitive" or "insensitive" — used for the meta-banner.
#
# Gi-sensitive = directly inhibited by Gαi at the catalytic core (AC5/6, AC1).
# Gi-insensitive = no direct Gαi inhibition. Includes AC2/4/7, which
# DO respond to Gβγ but only when Gαs is co-active (Federman 1992); they
# are not Gαi-inhibited and so are not Gi-sensitive in the strict sense.
AC_GROUP_INFO = [
    # ── Gi-sensitive ──
    ("Gs-Gi integrator",
     "Gs stim, Gαi inhibits\nat catalytic core",
     ["ADCY5", "ADCY6"],   "sensitive"),
    ("Gβγ-attenuator",
     "Gαi + Gβγ both inhibit\n→ cAMP ↓↓",
     ["ADCY1"],            "sensitive"),
    # ── Gi-insensitive ──
    ("Gβγ-amplifier",
     "Gβγ amplifies Gs\n(Gs-conditional)\n→ cAMP ↑",
     ["ADCY2", "ADCY4", "ADCY7"], "insensitive"),
    ("Ca²⁺-driven",
     "Ca²⁺ input only.\nAC3 = CaMKII feedback,\nAC8 = clean Ca²⁺ stim",
     ["ADCY3", "ADCY8"],   "insensitive"),
    ("Weak Gs activator",
     "weak Gs stim,\nfsk-insensitive,\ncalcineurin-inhibited",
     ["ADCY9"],            "insensitive"),
]

# ──────────────────────────────────────────────────────────────────────────
# Cell-type and region abbreviations
# ──────────────────────────────────────────────────────────────────────────
CT_ABBREV = {
    "indirect pathway medium spiny neuron": "iMSN",
    "direct pathway medium spiny neuron":   "dMSN",
    "medium spiny neuron":                  "MSN",
    "dopaminergic neuron":                  "DA neuron",
    "inhibitory interneuron":               "INH int",
    "near-projecting glutamatergic cortical neuron": "NP glut ctx",
    "L5/6 near-projecting glutamatergic neuron of the primary motor cortex": "L5/6 NP glut",
    "L5 extratelencephalic projecting glutamatergic cortical neuron": "L5 ET ctx",
    "L6 corticothalamic-projecting glutamatergic cortical neuron":     "L6 CT ctx",
    "corticothalamic-projecting glutamatergic cortical neuron":        "CT glut ctx",
    "L6b glutamatergic cortical neuron":    "L6b ctx",
    "glutamatergic neuron":                 "glut",
    "hippocampal pyramidal neuron":         "hipp pyr",
    "Cajal-Retzius cell":                   "CR cell",
    "sst GABAergic cortical interneuron":   "SST GABA",
    "lamp5 GABAergic cortical interneuron": "Lamp5 GABA",
    "VIP GABAergic cortical interneuron":   "VIP GABA",
    "cerebral cortex GABAergic interneuron":"ctx GABA",
}
RG_ABBREV = {
    "caudate nucleus":                "Cd",
    "putamen":                        "Put",
    "substantia nigra pars compacta": "SNc",
    "substantia nigra":               "SN",
    "insular cortex":                 "ins ctx",
    "entorhinal cortex":              "EC",
    "anterior cingulate gyrus":       "ACG",
    "anterior cingulate cortex":      "ACC",
    "dorsolateral prefrontal cortex": "dlPFC",
    "primary motor cortex":           "M1",
    "primary somatosensory cortex":   "S1",
    "primary visual cortex":          "V1",
    "primary auditory cortex":        "A1ctx",
    "middle temporal gyrus":          "MTG",
    "angular gyrus":                  "AG",
    "temporal cortex":                "temp ctx",
    "parietal cortex":                "par ctx",
    "Brodmann (1909) area 7":         "BA7",
    "superior frontal gyrus":         "SFG",
    "medial globus pallidus":         "GPi",
    "hippocampal formation":          "Hipp",
    "dorsal motor nucleus of vagus nerve": "DMnX",
    "medial orbital frontal cortex":  "mOFC",
    "prefrontal cortex":              "PFC",
}

def short_label(cell_type, region):
    ct = CT_ABBREV.get(cell_type.strip(), cell_type[:14])
    rg = RG_ABBREV.get(region.strip(), region[:8])
    return f"{ct}, {rg}"

# ──────────────────────────────────────────────────────────────────────────
# Data loaders
# ──────────────────────────────────────────────────────────────────────────
def load_family_top(cfg, top):
    rec_prof = pd.read_csv(MOTIF_DIR / cfg.motif_dir / "tables" / cfg.motif_csv)
    rec_raw  = pd.read_csv(RAW_DIR / cfg.raw_csv)
    ac_raw   = pd.read_csv(RAW_AC)
    ac_prof  = pd.read_csv(AC_PROF_CSV)

    pair = cfg.gs + cfg.gi
    rec_cpm_cols = [f"cpm_{g}" for g in pair]
    df = (rec_prof[["pb_id", "cell_type", "region_name", "class_label"]]
          .rename(columns={"class_label": "rec_motif"})
          .merge(rec_raw[["pb_id", "n_cells_used"] + rec_cpm_cols], on="pb_id"))

    df["pair_cpm"]  = df[rec_cpm_cols].sum(axis=1)
    df["fam_total"] = df[rec_cpm_cols].sum(axis=1)  # only Gs+Gi here
    df["pair_frac"] = df["pair_cpm"] / df["fam_total"].replace(0, np.nan)
    df["score"]     = df["pair_frac"] * np.log10(df["pair_cpm"] + 1)
    df = (df[df.pair_cpm >= 5]
          .sort_values("score", ascending=False)
          .head(top).reset_index(drop=True))

    # AC info
    df = df.merge(ac_raw[["pb_id"] + [f"cpm_{g}" for g in ACS]], on="pb_id",
                  suffixes=("", "_ac"))
    df = df.merge(ac_prof[["pb_id", "class_label"]]
                  .rename(columns={"class_label": "ac_motif"}),
                  on="pb_id", how="left")

    df["label"] = df.apply(lambda r: short_label(r.cell_type, r.region_name),
                            axis=1)
    return df

# ──────────────────────────────────────────────────────────────────────────
# Drawing helpers
# ──────────────────────────────────────────────────────────────────────────
def draw_motif_circles(ax, x_positions, y_positions, motif_ids,
                        cmap_name="tab20", size=110):
    """Draw motif # as a colored circle on top of each bar's right edge.
    Circle center sits AT the bar end (so circle overlaps the bar by half)."""
    cmap = plt.get_cmap(cmap_name)
    for x, y, m in zip(x_positions, y_positions, motif_ids):
        if pd.isna(m): continue
        m = int(m)
        color = cmap((m - 1) / 19)  # 1..20 → 0..1
        ax.scatter([x], [y], s=size, c=[color],
                   edgecolor="black", linewidth=0.6, zorder=10)
        # Pick text color
        r, g, b = color[0], color[1], color[2]
        text_color = "white" if (0.299*r + 0.587*g + 0.114*b) < 0.55 else "black"
        ax.text(x, y, str(m), ha="center", va="center",
                fontsize=FONT_SIZE - 1, fontweight="bold",
                color=text_color, zorder=11)

def _highlight_top_rows(ax, n_rows=2, color="#FFE680", alpha=0.30):
    """Highlight the top n_rows (the highest-expressing pseudobulks)
    with a soft yellow band so the reader can see at a glance which
    rows are shared between the dopamine and adenosine halves."""
    ax.axhspan(-0.5, n_rows - 0.5, color=color, alpha=alpha, zorder=0)

def draw_receptor_panel(ax, df, cfg, palette, show_y_labels=True,
                        bar_h=0.62, highlight_top=2):
    """Stacked horizontal bars for the *displayed* antagonistic-pair
    receptors only (e.g. DRD1+DRD2 for dopamine, ADORA1+ADORA2A for
    adenosine). Other family members are dropped from the visualization;
    they were already used to score pseudobulk pair purity.

    df is sorted by score-descending so iloc[0] is the highest-expressing
    pseudobulk. We do NOT invert the y-axis here: highest stays at y=0
    which renders at the TOP of the panel.
    """
    n = len(df)
    y = np.arange(n)
    display_genes = cfg.display_gs + cfg.display_gi
    if highlight_top > 0:
        _highlight_top_rows(ax, highlight_top)
    left_pos = np.zeros(n)
    for g in display_genes:
        v = df[f"cpm_{g}"].values
        ax.barh(y, v, left=left_pos, height=bar_h, color=palette[g],
                edgecolor="white", linewidth=0.3, label=g)
        left_pos = left_pos + v
    ax.set_xlabel(f"{cfg.pretty} CPM", fontsize=FONT_SIZE, labelpad=2)
    if show_y_labels:
        ax.set_yticks(y)
        ax.set_yticklabels(df["label"].values, fontsize=FONT_SIZE)
    else:
        plt.setp(ax.get_yticklabels(), visible=False)
        ax.tick_params(axis="y", left=False)
    # Match invert orientation: highest at top means y increases DOWN visually.
    # Achieved by setting ylim explicitly so y=0 is at the top.
    ax.set_ylim(n - 0.5, -0.5)
    ax.grid(axis="x", alpha=0.3, linestyle="--", linewidth=0.4)
    ax.set_axisbelow(True)
    ax.tick_params(axis="x", labelsize=FONT_SIZE, length=2)

def draw_ac_panel(ax, df, bar_h=0.62, highlight_top=2):
    n = len(df)
    y = np.arange(n)
    if highlight_top > 0:
        _highlight_top_rows(ax, highlight_top)
    left_pos = np.zeros(n)
    for g in ACS:
        v = df[f"cpm_{g}"].values
        ax.barh(y, v, left=left_pos, height=bar_h, color=AC_COLORS[g],
                edgecolor="white", linewidth=0.3)
        left_pos = left_pos + v
    ax.set_xlabel("AC CPM", fontsize=FONT_SIZE, labelpad=2)
    plt.setp(ax.get_yticklabels(), visible=False)
    ax.tick_params(axis="y", left=False)
    ax.tick_params(axis="x", labelsize=FONT_SIZE, length=2)
    ax.grid(axis="x", alpha=0.3, linestyle="--", linewidth=0.4)
    ax.set_axisbelow(True)
    ax.set_ylim(n - 0.5, -0.5)

def draw_ac_legend_banner(ax):
    """Render the AC functional-group legend banner.

    Layout (top to bottom):
      1) Centered title 'AC functional groups'
      2) Meta-row: 'Gi-sensitive' (over groups 1-3) / 'Gi-insensitive' (4-5),
         with a thin vertical divider between halves.
      3) Group-name row (one per column).
      4) Description row.
      5) AC swatches with gene labels inside.
    """
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ["top", "right", "bottom", "left"]:
        ax.spines[sp].set_visible(False)

    n_groups = len(AC_GROUP_INFO)
    col_w = 1.0 / n_groups

    # Title — centered horizontally
    ax.text(0.5, 1.10, "AC functional groups",
            ha="center", va="bottom",
            fontsize=FONT_SIZE, color="#222")

    # Vertical y positions for each row in the legend
    # (descriptions removed — banner is shorter now)
    META_Y       = 0.92
    META_BAR_Y0  = 0.74
    META_BAR_H   = 0.14
    HEADER_Y     = 0.55
    SWATCH_Y     = 0.06
    SWATCH_W     = 0.052
    SWATCH_H     = 0.30

    # ── Meta-row: Gi-sensitive / Gi-insensitive bands and labels ──────────
    sensitive_idx = [i for i, t in enumerate(AC_GROUP_INFO) if t[3] == "sensitive"]
    insensitive_idx = [i for i, t in enumerate(AC_GROUP_INFO) if t[3] == "insensitive"]
    sens_x0 = sensitive_idx[0] * col_w
    sens_x1 = (sensitive_idx[-1] + 1) * col_w
    ins_x0  = insensitive_idx[0] * col_w
    ins_x1  = (insensitive_idx[-1] + 1) * col_w

    # Light background bands behind each meta-section header
    ax.add_patch(Rectangle((sens_x0 + 0.005, META_BAR_Y0),
                            sens_x1 - sens_x0 - 0.010, META_BAR_H,
                            facecolor="#EAEAEA", edgecolor="none"))
    ax.add_patch(Rectangle((ins_x0 + 0.005, META_BAR_Y0),
                            ins_x1 - ins_x0 - 0.010, META_BAR_H,
                            facecolor="#F4E8DD", edgecolor="none"))
    ax.text((sens_x0 + sens_x1) / 2, META_Y, "Gi-sensitive",
            ha="center", va="top", fontsize=FONT_SIZE, color="#444")
    ax.text((ins_x0 + ins_x1) / 2, META_Y, "Gi-insensitive",
            ha="center", va="top", fontsize=FONT_SIZE, color="#444")

    # Vertical divider between the two meta-sections
    div_x = sens_x1
    ax.plot([div_x, div_x], [0.0, META_BAR_Y0 + META_BAR_H],
            color="#999999", linewidth=0.6, linestyle="-")

    # ── Per-group: header + swatches (italic descriptions removed) ───────
    for col, (header, _descr, members, _) in enumerate(AC_GROUP_INFO):
        xc = col * col_w + col_w / 2
        ax.text(xc, HEADER_Y, header, ha="center", va="top",
                fontsize=FONT_SIZE, color="#222")
        n_mem = len(members)
        gap = 0.010
        sw_total_w = n_mem * SWATCH_W + (n_mem - 1) * gap
        sw_x_start = xc - sw_total_w / 2
        for k, ac in enumerate(members):
            sx = sw_x_start + k * (SWATCH_W + gap)
            ax.add_patch(Rectangle((sx, SWATCH_Y), SWATCH_W, SWATCH_H,
                                    facecolor=AC_COLORS[ac],
                                    edgecolor="black", linewidth=0.3))
            ac_lbl = ac.replace("ADCY", "AC")
            r, g, b = tuple(int(AC_COLORS[ac].lstrip("#")[i:i+2], 16)
                            for i in (0, 2, 4))
            text_color = "white" if (0.299*r + 0.587*g + 0.114*b) < 130 else "black"
            ax.text(sx + SWATCH_W/2, SWATCH_Y + SWATCH_H/2, ac_lbl,
                    ha="center", va="center",
                    fontsize=FONT_SIZE, color=text_color)

# ──────────────────────────────────────────────────────────────────────────
# Shared / drop selections (explicit cell-type, region pairs)
# ──────────────────────────────────────────────────────────────────────────
# Shown once in the top "shared" block. Both dopamine and adenosine
# expression for these populations is plotted side by side; the AC bar
# in the middle is the same regardless of which family viewed it through.
# Note: the MSN-general (caudate, putamen) populations carry the antagonistic
# DRD pair AND the AC5/6+AC9 program but lack ADORA2A — useful asymmetry
# to display alongside iMSN/dMSN.
SHARED_KEYS = [
    ("indirect pathway medium spiny neuron", "putamen"),
    ("indirect pathway medium spiny neuron", "caudate nucleus"),
    ("direct pathway medium spiny neuron",   "putamen"),
    ("direct pathway medium spiny neuron",   "caudate nucleus"),
    ("medium spiny neuron",                  "putamen"),
    ("medium spiny neuron",                  "caudate nucleus"),
]

# Dropped from the adenosine unique bottom so the row counts match.
DROP_FROM_ADEN_BOTTOM = [
    ("near-projecting glutamatergic cortical neuron", "angular gyrus"),
    ("hippocampal pyramidal neuron", "hippocampal formation"),
]

# Number of unique-block rows per family (matched between dopamine and
# adenosine halves).
TOP_UNIQUE = 6

def _select_keys(df, key_list):
    """Return rows of df matching the (cell_type, region_name) keys, in
    the order given. Skips keys not present in df."""
    rows = []
    for ct, rg in key_list:
        m = df[(df.cell_type == ct) & (df.region_name == rg)]
        if len(m):
            rows.append(m.iloc[0])
    return pd.DataFrame(rows).reset_index(drop=True) if rows else df.iloc[:0].copy()

def _exclude_keys(df, key_set):
    mask = df.apply(lambda r: (r.cell_type, r.region_name) not in key_set, axis=1)
    return df[mask].reset_index(drop=True)

# ──────────────────────────────────────────────────────────────────────────
# Vertical legend variant — used in the new layout where the AC functional-
# groups dictionary sits in a narrow right-hand column rather than as a
# wide bottom banner.
# ──────────────────────────────────────────────────────────────────────────
def draw_ac_legend_banner_vertical(ax):
    """Vertical layout for the AC functional-group legend.

    Two stacked sections (Gi-sensitive on top, Gi-insensitive below)
    separated by a horizontal divider; each functional group within a
    section is a row showing the group name + AC swatches inline.
    """
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ["top", "right", "bottom", "left"]:
        ax.spines[sp].set_visible(False)

    # Title
    ax.text(0.5, 0.98, "AC functional groups",
            ha="center", va="top", fontsize=FONT_SIZE, color="#222")

    # Layout the two meta sections vertically. Each group entry uses
    # one "line" with header text on the left and swatches on the right.
    sens_groups = [g for g in AC_GROUP_INFO if g[3] == "sensitive"]
    ins_groups  = [g for g in AC_GROUP_INFO if g[3] == "insensitive"]

    y_top    = 0.92
    y_bottom = 0.04
    # vertical layout per meta section: 1 meta-header line + 1 line per group
    n_lines = (1 + len(sens_groups)) + (1 + len(ins_groups))
    line_h  = (y_top - y_bottom) / n_lines

    swatch_w = 0.10
    swatch_h = line_h * 0.55
    name_x   = 0.04   # left margin for group name
    sw_pad_l = 0.55   # x-position where swatch row starts within the line

    def draw_meta_section(meta_label, groups, y_section_top, bg_color):
        """Render a meta-section: tinted background, header label, then
        one line per group (header + swatches)."""
        sec_height = (1 + len(groups)) * line_h
        # Tint background
        ax.add_patch(Rectangle((0.005, y_section_top - sec_height + 0.005),
                                0.99, sec_height - 0.010,
                                facecolor=bg_color, edgecolor="none",
                                zorder=0))
        # Meta header (centered horizontally, top of section)
        meta_y = y_section_top - line_h * 0.55
        ax.text(0.5, meta_y, meta_label, ha="center", va="center",
                fontsize=FONT_SIZE, color="#444")

        # Each group: one line
        for i, (header, _descr, members, _) in enumerate(groups):
            y_line_center = y_section_top - line_h * (1 + i + 0.5)
            # Header on left
            ax.text(name_x, y_line_center, header,
                    ha="left", va="center",
                    fontsize=FONT_SIZE, color="#222")
            # Swatches centered horizontally in their reserved area
            n_mem = len(members)
            gap = 0.012
            sw_total_w = n_mem * swatch_w + (n_mem - 1) * gap
            sx_start = sw_pad_l + (1 - sw_pad_l) / 2 - sw_total_w / 2
            for k, ac in enumerate(members):
                sx = sx_start + k * (swatch_w + gap)
                sy = y_line_center - swatch_h / 2
                ax.add_patch(Rectangle((sx, sy), swatch_w, swatch_h,
                                        facecolor=AC_COLORS[ac],
                                        edgecolor="black", linewidth=0.3,
                                        zorder=2))
                ac_lbl = ac.replace("ADCY", "AC")
                r, g, b = tuple(int(AC_COLORS[ac].lstrip("#")[j:j+2], 16)
                                for j in (0, 2, 4))
                text_color = "white" if (0.299*r + 0.587*g + 0.114*b) < 130 else "black"
                ax.text(sx + swatch_w/2, sy + swatch_h/2, ac_lbl,
                        ha="center", va="center",
                        fontsize=FONT_SIZE, color=text_color, zorder=3)

    # Top: Gi-sensitive (light gray bg)
    draw_meta_section("Gi-sensitive", sens_groups, y_top, "#EAEAEA")
    # Bottom: Gi-insensitive (warm beige bg)
    y_split = y_top - (1 + len(sens_groups)) * line_h
    draw_meta_section("Gi-insensitive", ins_groups, y_split, "#F4E8DD")

    # Thin horizontal divider between the two sections
    ax.plot([0.02, 0.98], [y_split, y_split],
            color="#999999", linewidth=0.6, zorder=4)

# ──────────────────────────────────────────────────────────────────────────
# Main
# ──────────────────────────────────────────────────────────────────────────
def main(top: int) -> None:
    # Load all engaged pseudobulks per family (large 'top' returns full set)
    df_da_all = load_family_top(DOPAMINE,  top=999)
    df_a_all  = load_family_top(ADENOSINE, top=999)

    pal_da = family_palette(DOPAMINE)
    pal_a  = family_palette(ADENOSINE)

    # ── Shared block: the 4 explicitly-named striatal anchor cell types ──
    df_shared_da = _select_keys(df_da_all, SHARED_KEYS)
    df_shared_a  = _select_keys(df_a_all,  SHARED_KEYS)

    # ── Unique block: take top-N per family AFTER excluding the shared
    #    cell types and (for adenosine) the explicit drops. df_da_all and
    #    df_a_all are already sorted by score-descending, so head(N)
    #    picks the highest-scoring populations not already in shared.
    shared_set = set(SHARED_KEYS)
    drop_aden  = set(DROP_FROM_ADEN_BOTTOM)

    df_unique_da = _exclude_keys(df_da_all, shared_set
                                 ).head(TOP_UNIQUE).reset_index(drop=True)
    df_unique_a  = _exclude_keys(df_a_all, shared_set | drop_aden
                                 ).head(TOP_UNIQUE).reset_index(drop=True)

    n_shared = len(df_shared_da)
    n_unique = max(len(df_unique_da), len(df_unique_a))

    # Figure sizing — 2 rows with the shared block + AC dictionary on top
    # (~2/3 of canvas height) and the unique block at the bottom (~1/3).
    WIDTH_CM     = 17.4
    top_h_in     = max(2.6, 0.40 * n_shared)
    bot_h_in     = max(1.5, 0.27 * n_unique)
    fig_h        = top_h_in + bot_h_in + 0.40

    fig = plt.figure(figsize=(cm_to_inch(WIDTH_CM), fig_h))

    # Outer 2-row grid. Margins set so the saved figure has exactly 0.5 cm
    # of whitespace on each side of the visible content (canvas = 17.4 cm).
    # Left margin a bit larger than right because the leftmost axes need
    # ~2.0 cm of room for cell-type y-tick labels (longest e.g.
    # "L5/6 NP glut, dlPFC") that render left of the axes data area.
    LEFT_PAD_CM   = 2.6          # 0.5 cm canvas margin + ~2.1 cm label room
    RIGHT_PAD_CM  = 0.5          # bare canvas margin
    gs_outer = fig.add_gridspec(
        nrows=2, ncols=1,
        height_ratios=[top_h_in, bot_h_in],
        left   = LEFT_PAD_CM  / WIDTH_CM,
        right  = 1 - RIGHT_PAD_CM / WIDTH_CM,
        top    = 0.97,
        bottom = 0.05,
        hspace=0.40,
    )

    # ── Top row: shared block (3 axes ~ 2/3 of width) + AC legend (1/3) ──
    gs_top = gs_outer[0].subgridspec(
        nrows=1, ncols=4,
        # widths: shared D | shared AC | shared A | AC functional groups
        width_ratios=[2.0, 1.5, 2.0, 3.5],
        wspace=0.20,
    )
    ax_shared_D  = fig.add_subplot(gs_top[0, 0])
    ax_shared_AC = fig.add_subplot(gs_top[0, 1], sharey=ax_shared_D)
    ax_shared_A  = fig.add_subplot(gs_top[0, 2], sharey=ax_shared_D)
    axLeg        = fig.add_subplot(gs_top[0, 3])

    # ── Bottom row: unique block. Slightly narrower columns + a wider
    # gap so the adenosine y-tick labels don't intrude on the dopamine
    # AC panel.
    gs_bot = gs_outer[1].subgridspec(
        nrows=1, ncols=5,
        width_ratios=[1.55, 1.30, 1.20, 1.55, 1.30],
        wspace=0.10,
    )
    axR_da  = fig.add_subplot(gs_bot[0, 0])
    axAC_da = fig.add_subplot(gs_bot[0, 1], sharey=axR_da)
    axR_a   = fig.add_subplot(gs_bot[0, 3])
    axAC_a  = fig.add_subplot(gs_bot[0, 4], sharey=axR_a)

    # Background tints — three distinct hues:
    #   shared (top)   = light lavender    : these pseudobulks are SHARED.
    #   bottom-DA      = warm cream        : dopamine-only pseudobulks.
    #   bottom-Aden    = cool light teal   : adenosine-only pseudobulks.
    SHARED_BG = "#F1E9F8"   # light lavender — shared striatal anchor
    DA_BG     = "#FFF6D7"   # warm cream — dopamine half
    A_BG      = "#E5F1ED"   # cool light teal — adenosine half
    for _ax in [ax_shared_D, ax_shared_AC, ax_shared_A]:
        _ax.set_facecolor(SHARED_BG)
    for _ax in [axR_da, axAC_da]:
        _ax.set_facecolor(DA_BG)
    for _ax in [axR_a, axAC_a]:
        _ax.set_facecolor(A_BG)

    # ── Draw shared block ────────────────────────────────────────────────
    draw_receptor_panel(ax_shared_D, df_shared_da, DOPAMINE, pal_da,
                        show_y_labels=True, highlight_top=0)
    draw_ac_panel(ax_shared_AC, df_shared_da, highlight_top=0)
    draw_receptor_panel(ax_shared_A, df_shared_a, ADENOSINE, pal_a,
                        show_y_labels=False, highlight_top=0)
    # No panel titles in the shared block — they'd be redundant. Just a
    # small header annotation centered above the AC bar.
    ax_shared_AC.annotate(
        "Shared between dopamine and adenosine antagonistic-pair populations",
        xy=(0.5, 1.0), xycoords="axes fraction",
        xytext=(0, 4), textcoords="offset points",
        ha="center", va="bottom", fontsize=FONT_SIZE, color="#555")

    # ── Draw unique block ────────────────────────────────────────────────
    draw_receptor_panel(axR_da, df_unique_da, DOPAMINE, pal_da,
                        show_y_labels=True, highlight_top=0)
    draw_ac_panel(axAC_da, df_unique_da, highlight_top=0)
    axR_da.set_title("Dopamine Receptors", fontsize=FONT_SIZE,
                     loc="left", pad=4)

    draw_receptor_panel(axR_a, df_unique_a, ADENOSINE, pal_a,
                        show_y_labels=True, highlight_top=0)
    draw_ac_panel(axAC_a, df_unique_a, highlight_top=0)
    axR_a.set_title("Adenosine Receptors", fontsize=FONT_SIZE,
                    loc="left", pad=4)

    # Receptor legends — single column. Place them on the unique block
    # only (the shared block is small and reading the legend in the
    # unique block carries over visually).
    axR_da.legend(loc="lower right", fontsize=FONT_SIZE, frameon=True,
                  ncol=1, columnspacing=0.3, handlelength=0.7,
                  handleheight=0.7, borderpad=0.3, handletextpad=0.3)
    axR_a.legend(loc="lower right", fontsize=FONT_SIZE, frameon=True,
                 ncol=1, columnspacing=0.3, handlelength=0.7,
                 handleheight=0.7, borderpad=0.3, handletextpad=0.3)

    # ── AC functional-group legend (vertical, in the top-right column) ──
    draw_ac_legend_banner_vertical(axLeg)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / OUT_BASENAME
    # Save at exact figure size — no bbox_inches="tight" — so the saved
    # canvas is 17.4 cm wide with the 0.5 cm margin baked in.
    fig.savefig(f"{out}.png", dpi=300)
    fig.savefig(f"{out}.svg")
    plt.close(fig)
    print(f"Saved: {out}.png")
    print(f"Saved: {out}.svg")

    # Quick comparison report
    print(f"\nDopamine:  shared block {n_shared} + unique {len(df_unique_da)} "
          f"= {n_shared + len(df_unique_da)} rows displayed.")
    print(f"Adenosine: shared block {n_shared} + unique {len(df_unique_a)} "
          f"= {n_shared + len(df_unique_a)} rows displayed.")
    print(f"Shared striatal-anchor cell types: "
          f"{', '.join(df_shared_da['label'].tolist())}")
    print(f"Unique dopamine: "
          f"{', '.join(df_unique_da['label'].tolist())}")
    print(f"Unique adenosine: "
          f"{', '.join(df_unique_a['label'].tolist())}")

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--top", type=int, default=10,
                   help="Number of top antagonistic-pair pseudobulks per "
                        "family. Default 10 drops the bottom-3 by score.")
    args = p.parse_args()
    main(args.top)
