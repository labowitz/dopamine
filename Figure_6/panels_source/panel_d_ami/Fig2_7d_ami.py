#!/usr/bin/env python3
"""
Figure 2.7d - AMI pathway-predictiveness bar chart.

Horizontal bar chart (6.4 x 8.0 cm) ranking pathways by mean inter-pathway
Adjusted Mutual Information. Highlights AC as the top effector layer.

Merges pathway motif assignments on pb_id (pseudobulk identity); only
pseudobulks present in BOTH pathways contribute to each pairwise AMI.

Usage:
    python Fig2_7d_ami.py

Output:
    Fig2_7/figures/Fig2_7d_ami.svg
    Fig2_7/figures/Fig2_7d_ami.png
"""
import sys, os, re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import adjusted_mutual_info_score

# -- Project-root path setup via paths.py --
SCRIPT_DIR = Path(__file__).resolve().parent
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
PRETTY_NAMES = {
    'adenosine':          'Adenosine',
    'adenylyl_cyclase':   'Adenylyl cyclase',
    'adrenergic':         'Adrenergic',
    'dopamine':           'Dopamine',
    'galpha_s_and_i':     'Gα S & I',
    'histamine':          'Histamine',
    'melanocortin':       'Melanocortin',
    'npy':                'NPY',
    'opioid':             'Opioid',
    'serotonin':          'Serotonin',
    'somatostatin':       'Somatostatin',
}

LAYER_TYPE = {
    'Adenosine':          'receptor',
    'Adenylyl cyclase':   'effector',
    'Adrenergic':         'receptor',
    'Dopamine':           'receptor',
    'Gα S & I':           'transducer',
    'Histamine':          'receptor',
    'Melanocortin':       'receptor',
    'NPY':                'receptor',
    'Opioid':             'receptor',
    'Serotonin':          'receptor',
    'Somatostatin':       'receptor',
}

LAYER_COLORS = {
    'receptor':    '#A0C4E8',   # light blue
    'transducer':  '#F0C080',   # light orange
    'effector':    '#7B68AE',   # purple — emphasis for AC
}

# ── Pathway discovery (mirrors motif_plotting_v2.ipynb) ──────────────────────
def discover_pathway(pathway_dir_name):
    """Find optimal k from silhouette CSV, return map_path (per-pseudobulk CSV)."""
    pathway_dir = os.path.join(RESULTS_DIR, pathway_dir_name)
    tables = os.path.join(pathway_dir, 'tables')

    # Determine optimal k from silhouette analysis
    silh_files = [f for f in os.listdir(tables)
                  if 'silhouette' in f.lower() and f.endswith('.csv')]
    if not silh_files:
        raise FileNotFoundError(f"No silhouette CSV in {tables}")
    silh = pd.read_csv(os.path.join(tables, silh_files[0]))
    opt_rows = silh[silh['is_opt_k'] == True]
    optimal_k = int(opt_rows.iloc[0]['k']) if len(opt_rows) > 0 else int(silh.loc[silh['z'].idxmax(), 'k'])

    # Find per-pseudobulk profile CSV with region_group
    map_files = [f for f in os.listdir(tables)
                 if 'profiles' in f and f'_k{optimal_k}' in f
                 and 'averaged' not in f.lower()
                 and 'region_group' in f and f.endswith('.csv')]
    if not map_files:
        # Fallback: any profiles file with the optimal k
        map_files = [f for f in os.listdir(tables)
                     if 'profiles' in f and f'_k{optimal_k}' in f
                     and 'averaged' not in f.lower() and f.endswith('.csv')]
    if not map_files:
        raise FileNotFoundError(f"No profile CSV with k={optimal_k} in {tables}")

    map_path = os.path.join(tables, map_files[0])
    return optimal_k, map_path

# ── Load all pathways ────────────────────────────────────────────────────────
pathway_dirs = sorted([d for d in os.listdir(RESULTS_DIR)
                       if os.path.isdir(os.path.join(RESULTS_DIR, d))
                       and not d.startswith('.')])

pathway_data = {}  # pretty_name -> DataFrame with pb_id, class_label
for d in pathway_dirs:
    key = d.split('_eng')[0]
    pretty = PRETTY_NAMES.get(key, key.replace('_', ' ').title())
    try:
        optimal_k, map_path = discover_pathway(d)
        df = pd.read_csv(map_path)
        if 'pb_id' not in df.columns:
            print(f"  ✗ {pretty}: no pb_id column — skipping")
            continue
        pathway_data[pretty] = df
        print(f"  ✓ {pretty}: k={optimal_k}, {len(df)} pseudobulks, "
              f"{df['class_label'].nunique()} motifs")
    except Exception as e:
        print(f"  ✗ {pretty}: {e}")

print(f"\nLoaded {len(pathway_data)} pathways")

# ── Compute pairwise AMI (merge on pb_id) ────────────────────────────────────
pnames = sorted(pathway_data.keys())
n = len(pnames)
ami_matrix = np.full((n, n), np.nan)

for i in range(n):
    ami_matrix[i, i] = 1.0
    for j in range(i + 1, n):
        df1 = pathway_data[pnames[i]][['pb_id', 'class_label']].copy()
        df2 = pathway_data[pnames[j]][['pb_id', 'class_label']].copy()
        merged = df1.merge(df2, on='pb_id', how='inner', suffixes=('_1', '_2'))
        if len(merged) >= 2:
            ami_val = adjusted_mutual_info_score(
                merged['class_label_1'], merged['class_label_2']
            )
        else:
            ami_val = np.nan
        ami_matrix[i, j] = ami_val
        ami_matrix[j, i] = ami_val

# Mean AMI per pathway (excluding self)
mean_ami = []
for i in range(n):
    vals = [ami_matrix[i, j] for j in range(n)
            if j != i and not np.isnan(ami_matrix[i, j])]
    mean_ami.append(np.mean(vals) if vals else 0.0)

# Sort descending
order = np.argsort(mean_ami)[::-1]
sorted_names = [pnames[i] for i in order]
sorted_ami = [mean_ami[i] for i in order]

print(f"\n{'Pathway':<22s}  {'Mean AMI':>10s}  {'Layer':>12s}")
print("-" * 48)
for nm, val in zip(sorted_names, sorted_ami):
    layer = LAYER_TYPE.get(nm, '?')
    print(f"{nm:<22s}  {val:10.4f}  {layer:>12s}")

# ── Plot ─────────────────────────────────────────────────────────────────────
WIDTH_CM  = 6.4
HEIGHT_CM = 8.0

fig, ax = plt.subplots(figsize=(cm_to_inch(WIDTH_CM), cm_to_inch(HEIGHT_CM)))

y_pos = range(len(sorted_names))
colors = [LAYER_COLORS.get(LAYER_TYPE.get(nm, 'receptor'), '#CCCCCC')
          for nm in sorted_names]

bars = ax.barh(y_pos, sorted_ami, color=colors, edgecolor='none', height=0.65)

ax.set_yticks(y_pos)
ax.set_yticklabels(sorted_names, fontsize=FONT_SIZE)
ax.invert_yaxis()
ax.set_xlabel('Mean inter-pathway AMI', fontsize=FONT_SIZE)
ax.set_title('Pathway predictiveness', fontsize=FONT_SIZE, fontweight='bold',
             loc='left', pad=4)

# Value annotations
for i, (val, nm) in enumerate(zip(sorted_ami, sorted_names)):
    ax.text(val + 0.005, i, f'{val:.2f}', va='center', fontsize=FONT_SIZE - 1,
            color='#444444')

ax.set_xlim(0, max(sorted_ami) * 1.25)

# Legend for layer types
from matplotlib.lines import Line2D
legend_elements = [
    Line2D([0], [0], marker='s', color='w', markerfacecolor=LAYER_COLORS['receptor'],
           markersize=5, label='Receptor'),
    Line2D([0], [0], marker='s', color='w', markerfacecolor=LAYER_COLORS['transducer'],
           markersize=5, label='Transducer'),
    Line2D([0], [0], marker='s', color='w', markerfacecolor=LAYER_COLORS['effector'],
           markersize=5, label='Effector'),
]
ax.legend(handles=legend_elements, loc='lower right', fontsize=FONT_SIZE - 1,
          handletextpad=0.3, borderpad=0.3)

# ── Save ─────────────────────────────────────────────────────────────────────
os.makedirs(FIG_DIR, exist_ok=True)
out = os.path.join(FIG_DIR, 'Fig2_7d_ami')
save_panel(fig, out, formats=('svg', 'png'))
print(f"\nSaved: {out}.svg, {out}.png")
