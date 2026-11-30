#!/usr/bin/env python3
"""
DRD vs AC motif coupling — same cell types as the user's reference screenshot.

UPPER: Pseudobulk-level DRD and AC stacked CPM per cell type x region.
LOWER: Per cell type x region, split cells by co-expression status
       (DRD1-only vs both vs DRD2-only at UMI >= 2). The "both" bars are
       the test: do they have a distinct AC fingerprint?

Cell types match the user's reference: DA neuron SNc, inhibitory
interneurons in insular cortex / entorhinal cortex / caudate / putamen,
plus glutamatergic GPi.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.compute as pc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
# Resolve the per-cell parquet relative to the deposit root (.project_root sentinel).
_PARQUET = next((_r / "per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet"
                for _r in [HERE, *HERE.parents] if (_r / ".project_root").exists()),
               HERE / "per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet")
PARQUET = _PARQUET
if not PARQUET.exists():
    PARQUET = _PARQUET

DRDS = ['DRD1', 'DRD2']
ACS  = ['ADCY1','ADCY2','ADCY3','ADCY4','ADCY5','ADCY6','ADCY7','ADCY8','ADCY9','ADCY10']
UMI_T = 2

# Matches the user's reference screenshot
TARGETS = [
    ('dopaminergic neuron',    'substantia nigra pars compacta', 'DA neuron, SNc'),
    ('inhibitory interneuron', 'insular cortex',                 'INH int, ins ctx'),
    ('inhibitory interneuron', 'entorhinal cortex',              'INH int, EC'),
    ('inhibitory interneuron', 'caudate nucleus',                'INH int, Cd'),
    ('inhibitory interneuron', 'putamen',                        'INH int, Put'),
    ('glutamatergic neuron',   'medial globus pallidus',         'glut, GPi'),
]

# Striatum-only target list for the MSN-focused variant
STRIATAL_TARGETS = [
    ('direct pathway medium spiny neuron',   'nucleus accumbens', 'dMSN NAc'),
    ('direct pathway medium spiny neuron',   'caudate nucleus',   'dMSN Cd'),
    ('direct pathway medium spiny neuron',   'putamen',           'dMSN Put'),
    ('medium spiny neuron',                  'caudate nucleus',   'unlab MSN Cd'),
    ('medium spiny neuron',                  'putamen',           'unlab MSN Put'),
    ('indirect pathway medium spiny neuron', 'nucleus accumbens', 'iMSN NAc'),
    ('indirect pathway medium spiny neuron', 'caudate nucleus',   'iMSN Cd'),
    ('indirect pathway medium spiny neuron', 'putamen',           'iMSN Put'),
]
# Switch which target list this script uses with an env var or by editing here:
import os
if os.environ.get('STRIATAL', '0') == '1':
    TARGETS = STRIATAL_TARGETS
    OUT_SUFFIX = '_striatal'
else:
    OUT_SUFFIX = ''

DRD_COLORS = {'DRD1': '#E8792B', 'DRD2': '#2E75B6'}
AC_COLORS = {
    'ADCY1':  '#1f4280',
    'ADCY2':  '#9b8fc7',
    'ADCY3':  '#5cb6e4',
    'ADCY4':  '#a83232',
    'ADCY5':  '#f4a8a8',
    'ADCY6':  '#d34c4c',
    'ADCY7':  '#3a7a86',
    'ADCY8':  '#5c4f8c',
    'ADCY9':  '#1f99a1',
    'ADCY10': '#0d4d52',
}

# ── Load only the relevant cells ─────────────────────────────────────────────
print('Loading parquet (filter to target cell types)...', flush=True)
all_cols = ['cell_type','tissue','total_umi'] + DRDS + ACS
table = pq.read_table(str(PARQUET), columns=all_cols)
ct_set = pa.array(sorted({t[0] for t in TARGETS}))
ti_set = pa.array(sorted({t[1] for t in TARGETS}))
table = table.filter(pc.and_(
    pc.is_in(table['cell_type'], value_set=ct_set),
    pc.is_in(table['tissue'], value_set=ti_set),
))
df = table.to_pandas()
del table
print(f'  {len(df):,} cells loaded', flush=True)

def cpm_per_group(sub, genes):
    if len(sub) == 0:
        return {g: 0 for g in genes}
    total = sub['total_umi'].clip(lower=1).to_numpy()
    out = {}
    for g in genes:
        out[g] = float((sub[g].to_numpy() / total * 1e6).mean())
    return out

# ── Pseudobulk-level ─────────────────────────────────────────────────────────
pb_rows = []
for ct, tis, short in TARGETS:
    sub = df[(df['cell_type'] == ct) & (df['tissue'] == tis)]
    if len(sub) < 30:
        print(f'  WARNING: {short} only has {len(sub)} cells')
        continue
    drd = cpm_per_group(sub, DRDS)
    ac  = cpm_per_group(sub, ACS)
    pb_rows.append({'label': short, 'n': len(sub), **drd, **ac})
pb_df = pd.DataFrame(pb_rows).set_index('label')

# ── Subgroup-level ───────────────────────────────────────────────────────────
sub_rows = []
for ct, tis, short in TARGETS:
    sub = df[(df['cell_type'] == ct) & (df['tissue'] == tis)]
    if len(sub) < 30:
        continue
    d1 = sub['DRD1'] >= UMI_T
    d2 = sub['DRD2'] >= UMI_T
    groups = [
        ('D1-only', sub[d1 & ~d2]),
        ('both',    sub[d1 & d2]),
        ('D2-only', sub[~d1 & d2]),
    ]
    for gname, gsub in groups:
        if len(gsub) < 5:
            continue
        drd = cpm_per_group(gsub, DRDS)
        ac  = cpm_per_group(gsub, ACS)
        sub_rows.append({'pb': short, 'group': gname, 'n': len(gsub),
                         **drd, **ac})
sub_df = pd.DataFrame(sub_rows)

# ── Figure ───────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(15, 11))
gs  = fig.add_gridspec(2, 2, height_ratios=[1, 1.4], hspace=0.32, wspace=0.06,
                       left=0.20, right=0.97, top=0.93, bottom=0.06)

axU1 = fig.add_subplot(gs[0, 0])
axU2 = fig.add_subplot(gs[0, 1])
axL1 = fig.add_subplot(gs[1, 0])
axL2 = fig.add_subplot(gs[1, 1])

# === UPPER: pseudobulk-level ===
y = np.arange(len(pb_df))
left = np.zeros(len(pb_df))
for d in DRDS:
    axU1.barh(y, pb_df[d], left=left, color=DRD_COLORS[d],
              edgecolor='white', linewidth=0.4, label=d)
    left = left + pb_df[d].values
axU1.set_yticks(y)
axU1.set_yticklabels([f'{lbl} (n={int(n)})' for lbl, n in zip(pb_df.index, pb_df['n'])],
                     fontsize=10)
axU1.set_xlabel('DRD CPM')
axU1.set_title('Pseudobulk: dopamine receptor expression', fontsize=11)
axU1.legend(fontsize=9, loc='lower right')
for s in ('top', 'right'):
    axU1.spines[s].set_visible(False)
axU1.invert_yaxis()

left = np.zeros(len(pb_df))
for a in ACS:
    axU2.barh(y, pb_df[a], left=left, color=AC_COLORS[a],
              edgecolor='white', linewidth=0.3, label=a)
    left = left + pb_df[a].values
axU2.set_yticks(y); axU2.set_yticklabels([])
axU2.set_xlabel('AC CPM')
axU2.set_title('Pseudobulk: AC motif', fontsize=11)
axU2.legend(fontsize=8, loc='lower right', ncol=2)
for s in ('top', 'right'):
    axU2.spines[s].set_visible(False)
axU2.invert_yaxis()

# === LOWER: subgroups, label layout fixed ===
# Use a single combined y-tick label per row.
# Add a left-margin annotation for each cell-type block, drawn OUTSIDE the
# axes so it can't overlap the tick labels.
y_pos = []
y_lbl = []
block_y_centers = {}
y_idx = 0
for short in pb_df.index:
    rows_here = sub_df[sub_df['pb'] == short]
    if len(rows_here) == 0:
        continue
    start = y_idx
    for _, r in rows_here.iterrows():
        y_pos.append(y_idx)
        y_lbl.append(f"{r['group']} (n={r['n']})")
        y_idx += 1
    end = y_idx - 1
    block_y_centers[short] = (start + end) / 2.0
    y_idx += 1  # blank row separator between cell types

for ax in (axL1, axL2):
    ax.set_yticks(y_pos)
    ax.set_yticklabels([])
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    ax.invert_yaxis()

# Place numeric group labels (tick labels) only on the left axis
axL1.set_yticklabels(y_lbl, fontsize=8)
# Cell-type block labels: in figure coordinates, OUTSIDE the left axis
fig.canvas.draw()
inv = fig.transFigure.inverted()
for short, ycen in block_y_centers.items():
    # data → figure coords
    xfig, yfig = inv.transform(axL1.transData.transform((0, ycen)))
    fig.text(0.025, yfig, short, ha='left', va='center',
             fontsize=10, fontweight='bold', rotation=0)

# DRD subgroup bars
for short, ycen in block_y_centers.items():
    rows_here = sub_df[sub_df['pb'] == short].reset_index(drop=True)
    start = y_pos[sum(len(sub_df[sub_df['pb']==s]) for s in pb_df.index
                       if pb_df.index.get_loc(s) < pb_df.index.get_loc(short))]
    for k, (_, r) in enumerate(rows_here.iterrows()):
        yk = start + k
        left = 0
        for d in DRDS:
            v = r[d]
            axL1.barh(yk, v, left=left, color=DRD_COLORS[d],
                      edgecolor='white', linewidth=0.4)
            left += v
axL1.set_xlabel('DRD CPM')
axL1.set_title('By co-expression status: dopamine receptors', fontsize=11)

# AC subgroup bars
for short in pb_df.index:
    rows_here = sub_df[sub_df['pb'] == short].reset_index(drop=True)
    if len(rows_here) == 0:
        continue
    start = y_pos[sum(len(sub_df[sub_df['pb']==s]) for s in pb_df.index
                       if pb_df.index.get_loc(s) < pb_df.index.get_loc(short))]
    for k, (_, r) in enumerate(rows_here.iterrows()):
        yk = start + k
        left = 0
        for a in ACS:
            v = r[a]
            axL2.barh(yk, v, left=left, color=AC_COLORS[a],
                      edgecolor='white', linewidth=0.3)
            left += v
axL2.set_xlabel('AC CPM')
axL2.set_title('By co-expression status: AC motif', fontsize=11)

fig.suptitle("Do different DRD co-expression motifs couple with different AC motifs?",
             fontsize=13, y=0.995)
fig.savefig(HERE / f'dr_ac_motif_coupling{OUT_SUFFIX}.png', dpi=200, bbox_inches='tight')
fig.savefig(HERE / f'dr_ac_motif_coupling{OUT_SUFFIX}.svg', bbox_inches='tight')
print(f'\nSaved {HERE / f"dr_ac_motif_coupling{OUT_SUFFIX}.png"}')

# Save tables
pb_df.to_csv(HERE / f'dr_ac_pseudobulk_CPM{OUT_SUFFIX}.csv')
sub_df.to_csv(HERE / f'dr_ac_subgroup_CPM{OUT_SUFFIX}.csv', index=False)

# Print headline numbers
print('\n=== Pseudobulk CPM ===')
print(pb_df.round(1).to_string())
print('\n=== Subgroup CPM ===')
print(sub_df.round(1).to_string(index=False))
