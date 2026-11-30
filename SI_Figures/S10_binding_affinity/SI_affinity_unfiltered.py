"""SI figure: dopamine binding affinity, unfiltered vs stringent comparison.

Mirrors the design of Fig 2.1B (panel_b_affinity/Fig2_1b_affinity.ipynb) but adds
two contributions:

1. Plots ALL raw GtoP rows that mention dopamine, on the same pKi axis, so the
   reader can see how wide the database scatter is before any curation.
2. Overlays the stringent-filtered subset (the 24 measurements used in the main
   text) in the same dark color used in Fig 2.1B; everything else is shown in
   light grey. The contrast makes the role of the filter visible.

Two panels, both using the same pKi y-axis as Fig 2.1B:
  Panel A — Strip plot. One column per receptor (DRD1, DRD5, DRD2, DRD3, DRD4),
            light-grey points = dropped, colored points = kept by stringent
            filter, bars = stringent median (matches Fig 2.1B), open ticks =
            unfiltered median.
  Panel B — Stack of horizontal bars showing exclusion reasons (functional
            assay, non-human, range/unparseable, no DRD1-5 receptor mapping)
            so the reader can see WHAT the filter is actually removing.

Run from this folder:
    python SI_affinity_unfiltered.py

Outputs SI_affinity_unfiltered.{svg,pdf,png} alongside this script.
"""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# === Paths ===
# Resolved from the .project_root sentinel so this runs from a clone at any
# depth. The previous version walked three levels up to a thesis-tree layout
# that does not exist outside the original working folder.
HERE = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
DEPOSIT_ROOT = next((p for p in (HERE, *HERE.parents)
                     if (p / ".project_root").exists()), HERE.parent.parent)
sys.path.insert(0, str(DEPOSIT_ROOT / "_shared" / "src"))

from figure_style import (
    apply_style, make_panel, save_panel,
    COLOR_BY_RECEPTOR, COLOR_GS, COLOR_GI,
    DOPAMINE_ORDER, FONT_SIZE_TICK, FONT_SIZE_TITLE, FONT_SIZE_LABEL,
    LINE_WIDTH_THIN, LINE_WIDTH_THICK,
)

apply_style()

# === Data sources ===
# The curation tables ship beside this script. Byte-identical copies also sit
# in the deposit's data/ directory; the local copy is used so the folder is
# self-contained.
DATA_DIR = HERE
RAW_FILE = DATA_DIR / "gtop_dopamine_raw_annotated.csv"
STR_FILE = DATA_DIR / "gtop_dopamine_stringent_dataset.csv"

raw = pd.read_csv(RAW_FILE)
stringent = pd.read_csv(STR_FILE)

# Columns of interest in raw:
#   value_parsed_float (pKi/pKd numeric)
#   receptor (DRD1..DRD5 or NaN if unmapped)
#   Assay Type ('B' binding, 'F' functional, '-' or other)
#   is_pki, is_pkd
#   passes_stringent_filter
#   has_unknown_origin_phrase
#   standard_value_is_range

# === Panel A: strip plot of all parseable values, kept vs dropped ===

# Re-derive a "kept" key set from the stringent CSV so we can color-mark each
# raw row with the same exact identity test the figure used.
def keyrow(r):
    """Stable identifier for a measurement row."""
    return (
        str(r.get('receptor', '')),
        str(r.get('Reference', '')),
        round(float(r['value_parsed_float']) if pd.notna(r.get('value_parsed_float')) else float('nan'), 4),
        str(r.get('Assay description', '')),
    )

kept_keys = set(stringent.apply(keyrow, axis=1))

def receptor_or_inferred(row):
    """Map raw rows to a column. Use the parser's `receptor` if present;
    otherwise try to infer DRD1-5 from the description text. Rows that
    can't be mapped to any DRD subtype are placed in 'unmapped'."""
    if pd.notna(row['receptor']) and row['receptor'] in DOPAMINE_ORDER:
        return row['receptor']
    desc = str(row.get('Assay description', '')).lower()
    # Patterns found in raw text
    drd2_patterns = ['d2l', 'd2 long', 'd2long', 'd2a', 'd2 short', 'd2short',
                     'd2s', 'd(2) ', 'd2 receptor', 'dopamine d2']
    drd1_patterns = ['d(1a)', 'd1 receptor', 'dopamine d1', 'd1a']
    drd3_patterns = ['d(3) ', 'd3 receptor', 'dopamine d3']
    drd4_patterns = ['d(4) ', 'd4 receptor', 'dopamine d4']
    drd5_patterns = ['d(1b)', 'd5 receptor', 'dopamine d5']
    for pats, target in [(drd1_patterns, 'DRD1'), (drd2_patterns, 'DRD2'),
                         (drd3_patterns, 'DRD3'), (drd4_patterns, 'DRD4'),
                         (drd5_patterns, 'DRD5')]:
        if any(p in desc for p in pats):
            return target
    return 'unmapped'

raw['_receptor_inferred'] = raw.apply(receptor_or_inferred, axis=1)
raw['_keep'] = raw.apply(lambda r: keyrow(r) in kept_keys, axis=1)
raw['_pK'] = raw['value_parsed_float'].astype(float)

# Drop rows with no parseable value and no receptor mapping
plot_raw = raw[raw['_pK'].notna() & (raw['_receptor_inferred'] != 'unmapped')].copy()

# === Build figure ===
WIDTH_CM = 17.4   # full text width — matches main-figure canvas
HEIGHT_CM = 8.5   # tall enough for both panels + legend

# apply_style() turns on constrained_layout, which fights with manual margins.
# Disable it for this multi-panel figure and drive layout ourselves.
import matplotlib as mpl
mpl.rcParams['figure.constrained_layout.use'] = False
# Hard-pin all text to Arial 7pt to match the rest of Figure 2.1
for k in ('font.size', 'axes.labelsize', 'axes.titlesize',
          'xtick.labelsize', 'ytick.labelsize', 'legend.fontsize'):
    mpl.rcParams[k] = 7
mpl.rcParams['font.family'] = 'sans-serif'
mpl.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']

fig = plt.figure(figsize=(WIDTH_CM / 2.54, HEIGHT_CM / 2.54),
                 constrained_layout=False)
# Panel A is the strip plot — needs more horizontal room than panel B.
gs = fig.add_gridspec(1, 2, width_ratios=[1.7, 1.0], wspace=0.45,
                      left=0.06, right=0.985, top=0.84, bottom=0.22)

# --- Panel A: strip plot ---
axA = fig.add_subplot(gs[0, 0])

order = DOPAMINE_ORDER
xpos = {r: i for i, r in enumerate(order)}
np.random.seed(42)

# Plot dropped (grey) first so kept points are on top
for _, row in plot_raw.iterrows():
    r = row['_receptor_inferred']
    if r not in xpos:
        continue
    x = xpos[r] + np.random.uniform(-0.18, 0.18)
    y = row['_pK']
    if row['_keep']:
        axA.scatter(x, y, s=14, c=COLOR_BY_RECEPTOR[r], alpha=0.9, zorder=4,
                    edgecolor='black', linewidth=0.4)
    else:
        axA.scatter(x, y, s=10, c='lightgray', alpha=0.7, zorder=2,
                    edgecolor='dimgray', linewidth=0.3)

# Median bars (stringent — matches main fig)
for r in order:
    sub_kept = plot_raw[(plot_raw['_receptor_inferred'] == r) & plot_raw['_keep']]
    if len(sub_kept):
        med = sub_kept['_pK'].median()
        axA.plot([xpos[r] - 0.32, xpos[r] + 0.32], [med, med],
                 color=COLOR_BY_RECEPTOR[r], linewidth=2.2, zorder=5)

# Median tick (unfiltered — for contrast)
for r in order:
    sub_all = plot_raw[plot_raw['_receptor_inferred'] == r]
    if len(sub_all):
        med = sub_all['_pK'].median()
        axA.plot([xpos[r] - 0.32, xpos[r] + 0.32], [med, med],
                 color='black', linewidth=1.0, linestyle='--', zorder=6)

# n labels at top: just "kept/total" per receptor; "n =" prefix only on the
# leftmost column to avoid the prefix-label overlapping with DRD1's count.
for i, r in enumerate(order):
    sub_all = plot_raw[plot_raw['_receptor_inferred'] == r]
    sub_kept = sub_all[sub_all['_keep']]
    n_all, n_kept = len(sub_all), len(sub_kept)
    label = f"n = {n_kept}/{n_all}" if i == 0 else f"{n_kept}/{n_all}"
    axA.text(xpos[r], 9.55, label,
             ha='center', va='bottom',
             fontsize=FONT_SIZE_TICK, color='dimgray')

axA.set_xticks(list(xpos.values()))
axA.set_xticklabels(order, fontsize=FONT_SIZE_TICK)
axA.set_xlim(-0.5, 4.5)
axA.set_ylim(3.8, 10.0)
axA.set_ylabel('Affinity (pKi)', fontsize=FONT_SIZE_LABEL)
axA.tick_params(axis='both', labelsize=FONT_SIZE_TICK)
axA.set_title('A. Unfiltered vs. stringent dopamine affinity (per receptor)',
              fontsize=FONT_SIZE_TITLE, loc='left', pad=14)

# Legend below the plot, in a single row
legend_elems = [
    Line2D([0], [0], marker='o', color='w', markerfacecolor=COLOR_GS,
           markeredgecolor='black', markersize=5, label='Kept (Gs)'),
    Line2D([0], [0], marker='o', color='w', markerfacecolor=COLOR_GI,
           markeredgecolor='black', markersize=5, label='Kept (Gi)'),
    Line2D([0], [0], marker='o', color='w', markerfacecolor='lightgray',
           markeredgecolor='dimgray', markersize=5, label='Dropped'),
    Line2D([0], [0], color='black', linewidth=2, label='Stringent median'),
    Line2D([0], [0], color='black', linewidth=1, linestyle='--', label='Unfiltered median'),
]
axA.legend(handles=legend_elems, loc='upper center',
           bbox_to_anchor=(0.5, -0.13), fontsize=FONT_SIZE_TICK,
           frameon=False, ncols=5, handletextpad=0.4, columnspacing=1.2)

# --- Panel B: exclusion-reason bars ---
axB = fig.add_subplot(gs[0, 1])

# Categorize each non-kept row by the FIRST exclusion reason that applies.
def exclusion_reason(row):
    if row['_keep']:
        return None
    if pd.isna(row['_pK']):
        return 'value not parseable'
    if str(row.get('Assay Type', '')) == 'F':
        return 'functional assay'
    # Heuristic for non-human: mention of rat / mouse / bovine / dog in description,
    # OR receptor inferred but human_explicit_in_desc is False
    desc = str(row.get('Assay description', '')).lower()
    if any(s in desc for s in ['rat ', ' rat,', 'mouse', ' bovine', ' dog ', 'porcine']):
        return 'non-human species'
    if pd.isna(row.get('human_explicit_in_desc')) or row.get('human_explicit_in_desc') is False:
        return 'species not specified'
    if row.get('standard_value_is_range') is True:
        return 'range value'
    if row.get('has_unknown_origin_phrase') is True:
        return '"unknown origin" phrase'
    if row['_receptor_inferred'] == 'unmapped':
        return 'no DRD1-5 mapping'
    if str(row.get('Assay Type', '')) not in ('B', 'F'):
        return 'unrecognized assay type'
    return 'other / multiple'

raw_with_reason = plot_raw.copy()
raw_with_reason['_reason'] = raw_with_reason.apply(exclusion_reason, axis=1)
dropped = raw_with_reason[~raw_with_reason['_keep']]

reason_counts = dropped['_reason'].value_counts()
# Order from largest to smallest for readability
reasons_sorted = reason_counts.sort_values(ascending=True)

ypos = np.arange(len(reasons_sorted))
axB.barh(ypos, reasons_sorted.values, color='dimgray', edgecolor='black',
         linewidth=0.4)

# Annotate counts at end of bars
for i, v in enumerate(reasons_sorted.values):
    axB.text(v + 0.5, i, str(v), va='center', fontsize=FONT_SIZE_TICK)

axB.set_yticks(ypos)
axB.set_yticklabels(reasons_sorted.index, fontsize=FONT_SIZE_TICK)
axB.tick_params(axis='both', labelsize=FONT_SIZE_TICK)
axB.set_xlabel('Rows excluded (count)')
axB.set_title('B. Why rows were dropped',
              fontsize=FONT_SIZE_TITLE, loc='left')
axB.set_xlim(0, max(reasons_sorted.values) * 1.18)

# Common cosmetic tweaks
for ax in (axA, axB):
    for spine in ('top', 'right'):
        ax.spines[spine].set_visible(False)
    ax.tick_params(width=LINE_WIDTH_THIN)
    for spine in ('left', 'bottom'):
        ax.spines[spine].set_linewidth(LINE_WIDTH_THIN)

# === Save ===
save_panel(fig, str(HERE / 'SI_affinity_unfiltered'),
           formats=('svg', 'pdf', 'png'))

# Print summary stats matching the figure
print()
print('=' * 70)
print('SI Fig — unfiltered dopamine affinity, per-receptor summary')
print('=' * 70)
print(f"{'Receptor':10}{'n_kept':>8}{'n_total':>10}{'med_kept':>12}{'med_all':>12}")
for r in order:
    sub = plot_raw[plot_raw['_receptor_inferred'] == r]
    sub_kept = sub[sub['_keep']]
    n_all = len(sub)
    n_kept = len(sub_kept)
    med_all = sub['_pK'].median() if n_all else np.nan
    med_kept = sub_kept['_pK'].median() if n_kept else np.nan
    print(f"{r:10}{n_kept:>8}{n_all:>10}{med_kept:>12.2f}{med_all:>12.2f}")

print()
print('Exclusion-reason breakdown (for dropped rows in panel B):')
print(reason_counts.to_string())
print()
print(f'Saved: {HERE / "SI_affinity_unfiltered"}.{{svg,pdf,png}}')
