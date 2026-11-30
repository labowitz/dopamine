#!/usr/bin/env python3
"""
Figure 2.7e (OPTIONAL) - Dopamine receptor -> AC motif Sankey diagram.

Flow diagram (10.5 x 8.0 cm) connecting dopamine receptor motifs to adenylyl
cyclase motifs through shared cell types. Width of each flow is proportional
to the number of pseudobulks. Merges pathways on pb_id.

Usage:
    python Fig2_7e_sankey.py

Output:
    Fig2_7/figures/Fig2_7e_sankey.svg
    Fig2_7/figures/Fig2_7e_sankey.png
"""
import sys, os, textwrap, re
from pathlib import Path as _PyPath
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.path import Path  # noqa: matplotlib's Path, used for Bezier verts

# -- Project-root path setup via paths.py --
SCRIPT_DIR = _PyPath(__file__).resolve().parent
for _p in [SCRIPT_DIR, *SCRIPT_DIR.parents]:
    if (_p / ".project_root").exists():
        sys.path.insert(0, str(_p / "_shared"))
        break

import paths as P

FIG_DIR     = P.fig_dir("2.7") / "figures"
RESULTS_DIR = P.fig_dir("2.7") / "motif_analysis_code" / "data" / "motif_results"
FIG_DIR.mkdir(parents=True, exist_ok=True)
# Cast to str for downstream os.listdir / os.path.join calls.
FIG_DIR = str(FIG_DIR)
RESULTS_DIR = str(RESULTS_DIR)

from figure_style import apply_style, cm_to_inch, save_panel, FONT_SIZE

# ── Style ────────────────────────────────────────────────────────────────────
apply_style()

# ── Configuration ────────────────────────────────────────────────────────────
MIN_PSEUDOBULKS_PER_LINK = 1   # minimum flow width to draw
CELLTYPE_WRAP_WIDTH = 20       # character wrap for cell-type labels

# ── Pathway discovery ────────────────────────────────────────────────────────
def discover_pathway(pathway_dir_name):
    """Find optimal k from silhouette CSV, return map_path and avg_path."""
    pathway_dir = os.path.join(RESULTS_DIR, pathway_dir_name)
    tables = os.path.join(pathway_dir, 'tables')

    silh_files = [f for f in os.listdir(tables)
                  if 'silhouette' in f.lower() and f.endswith('.csv')]
    silh = pd.read_csv(os.path.join(tables, silh_files[0]))
    opt_rows = silh[silh['is_opt_k'] == True]
    optimal_k = int(opt_rows.iloc[0]['k']) if len(opt_rows) > 0 else int(silh.loc[silh['z'].idxmax(), 'k'])

    # Per-pseudobulk profiles (with region_group)
    map_files = [f for f in os.listdir(tables)
                 if 'profiles' in f and f'_k{optimal_k}' in f
                 and 'averaged' not in f.lower() and f.endswith('.csv')]
    map_path = os.path.join(tables, map_files[0])

    # Averaged motif profiles (for letter assignments)
    avg_files = [f for f in os.listdir(tables)
                 if f.startswith('averaged_') and f'_k{optimal_k}_' in f and f.endswith('.csv')]
    avg_path = os.path.join(tables, avg_files[0]) if avg_files else None

    return optimal_k, map_path, avg_path

# ── Load dopamine and AC motif assignments ───────────────────────────────────
da_k, da_map_path, da_avg_path = discover_pathway('dopamine_eng15_minexpr10_thr1p40_minkhits1')
ac_k, ac_map_path, ac_avg_path = discover_pathway('adenylyl_cyclase_eng15_minexpr10_thr1p40_minkhits1')

da_df = pd.read_csv(da_map_path)
ac_df = pd.read_csv(ac_map_path)
print(f"Dopamine: k={da_k}, {len(da_df)} pseudobulks")
print(f"AC:       k={ac_k}, {len(ac_df)} pseudobulks")

# Build letter mappings using diversity-based private/recurrent split
# (matches motif_plotting_v2.ipynb prep_avg_df logic)
import string

PRIVATE_DIVERSITY_THR = 10.0

def build_letter_map(avg_path, df_map):
    """Build class_label → motif_letter mapping using diversity-based split."""
    if avg_path and os.path.exists(avg_path):
        avg = pd.read_csv(avg_path)
        if 'motif_letter' in avg.columns:
            return dict(zip(avg['class_label'], avg['motif_letter']))
        # Use diversity-based assignment (recurrent first, then private)
        if 'diversity' in avg.columns:
            avg['is_private'] = avg['diversity'] < PRIVATE_DIVERSITY_THR
            rec = avg[~avg['is_private']].sort_values('diversity', ascending=False)
            pri = avg[avg['is_private']].sort_values('diversity', ascending=False)
            ordered = pd.concat([rec, pri])
            letters = list(string.ascii_uppercase)
            return {row['class_label']: letters[i]
                    for i, (_, row) in enumerate(ordered.iterrows())}
    # Fallback: assign letters by descending pseudobulk count
    counts = df_map['class_label'].value_counts()
    return {lab: string.ascii_uppercase[i] for i, lab in enumerate(counts.index)}

da_letters = build_letter_map(da_avg_path, da_df)
ac_letters = build_letter_map(ac_avg_path, ac_df)
print(f"DA letters: {da_letters}")
print(f"AC letters: {ac_letters}")

# ── Merge on pb_id ───────────────────────────────────────────────────────────
merged = da_df[['pb_id', 'class_label', 'cell_type']].merge(
    ac_df[['pb_id', 'class_label']],
    on='pb_id', how='inner', suffixes=('_da', '_ac')
)
print(f"Merged: {len(merged)} shared pseudobulks")

# Map to letters
merged['da_letter'] = merged['class_label_da'].map(da_letters)
merged['ac_letter'] = merged['class_label_ac'].map(ac_letters)

# ── Build flow counts ────────────────────────────────────────────────────────
flows = (merged.groupby(['da_letter', 'cell_type', 'ac_letter'])
         .size().reset_index(name='count'))
flows = flows[flows['count'] >= MIN_PSEUDOBULKS_PER_LINK]
print(f"Flows: {len(flows)} triplets (≥{MIN_PSEUDOBULKS_PER_LINK} pseudobulks each)")

# ── Sankey drawing ───────────────────────────────────────────────────────────
WIDTH_CM  = 10.5
HEIGHT_CM = 8.0

fig, ax = plt.subplots(figsize=(cm_to_inch(WIDTH_CM), cm_to_inch(HEIGHT_CM)))
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis('off')

# Three columns
x_da, x_ct, x_ac = 1.0, 5.0, 9.0

# Get unique nodes sorted by total flow
da_nodes = sorted(flows['da_letter'].unique())
ct_nodes = flows.groupby('cell_type')['count'].sum().sort_values(ascending=False).index.tolist()
ac_nodes = sorted(flows['ac_letter'].unique())

def layout_nodes(nodes, total_height=8.5, start_y=0.5):
    """Compute y-center for each node, equally spaced."""
    n = len(nodes)
    if n == 0:
        return {}
    spacing = total_height / n
    positions = {}
    for i, node in enumerate(nodes):
        positions[node] = start_y + total_height - (i + 0.5) * spacing
    return positions

da_pos = layout_nodes(da_nodes)
ct_pos = layout_nodes(ct_nodes)
ac_pos = layout_nodes(ac_nodes)

# Draw flows as cubic Bézier curves
for _, row in flows.iterrows():
    da_n, ct_n, ac_n, cnt = row['da_letter'], row['cell_type'], row['ac_letter'], row['count']
    if da_n not in da_pos or ct_n not in ct_pos or ac_n not in ac_pos:
        continue

    lw = max(0.3, min(cnt * 0.5, 4.0))
    alpha = min(0.55, 0.12 + cnt * 0.06)

    # DA → cell type
    y0, y1 = da_pos[da_n], ct_pos[ct_n]
    verts_left = [
        (x_da + 0.2, y0),
        (x_da + 1.3, y0),
        (x_ct - 1.3, y1),
        (x_ct - 0.6, y1),
    ]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]
    path = Path(verts_left, codes)
    patch = mpatches.FancyArrowPatch(path=path, arrowstyle='-',
                                      lw=lw, color='#7B68AE', alpha=alpha,
                                      capstyle='round')
    ax.add_patch(patch)

    # Cell type → AC
    y2 = ac_pos[ac_n]
    verts_right = [
        (x_ct + 0.6, y1),
        (x_ct + 1.3, y1),
        (x_ac - 1.3, y2),
        (x_ac - 0.2, y2),
    ]
    path2 = Path(verts_right, codes)
    patch2 = mpatches.FancyArrowPatch(path=path2, arrowstyle='-',
                                       lw=lw, color='#7B68AE', alpha=alpha,
                                       capstyle='round')
    ax.add_patch(patch2)

# Draw node labels
for node, y in da_pos.items():
    ax.plot(x_da, y, 's', color='#4A3080', markersize=3.5, zorder=5)
    ax.text(x_da - 0.25, y, str(node), ha='right', va='center',
            fontsize=FONT_SIZE, fontweight='bold')

for node, y in ct_pos.items():
    label = textwrap.fill(str(node), width=CELLTYPE_WRAP_WIDTH)
    ax.add_patch(plt.Rectangle((x_ct - 0.9, y - 0.18), 1.8, 0.36,
                                facecolor='#E8E0F0', edgecolor='#AAAAAA',
                                linewidth=0.3, zorder=4))
    ax.text(x_ct, y, label, ha='center', va='center',
            fontsize=max(FONT_SIZE - 2, 4), zorder=6, linespacing=0.9)

for node, y in ac_pos.items():
    ax.plot(x_ac, y, 's', color='#4A3080', markersize=3.5, zorder=5)
    ax.text(x_ac + 0.25, y, str(node), ha='left', va='center',
            fontsize=FONT_SIZE, fontweight='bold')

# Column headers
ax.text(x_da, 9.5, 'Dopamine\nreceptor\nmotifs', ha='center', va='bottom',
        fontsize=FONT_SIZE, fontweight='bold', linespacing=0.9)
ax.text(x_ct, 9.5, 'Cell type', ha='center', va='bottom',
        fontsize=FONT_SIZE, fontweight='bold')
ax.text(x_ac, 9.5, 'Adenylyl\ncyclase\nmotifs', ha='center', va='bottom',
        fontsize=FONT_SIZE, fontweight='bold', linespacing=0.9)

# ── Save ─────────────────────────────────────────────────────────────────────
os.makedirs(FIG_DIR, exist_ok=True)
out = os.path.join(FIG_DIR, 'Fig2_7e_sankey')
save_panel(fig, out, formats=('svg', 'png'))
print(f"Saved: {out}.svg, {out}.png")
