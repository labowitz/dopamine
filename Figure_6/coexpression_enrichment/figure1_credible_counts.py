#!/usr/bin/env python3
"""
Figure 1 analysis — credible DRD1+DRD2 co-expression counts per cell type.

Reframed away from "above-chance enrichment" toward "how many cells in each
cell type actually co-express both receptors at a biologically credible
detection threshold."

Threshold strategy: UMI >= 2 for both DRD1 and DRD2. A raw count of 2 means
two physically distinct mRNA molecules captured; this is inherently more
skeptical of ambient RNA noise than UMI >= 1.

Depth filter: drop pseudobulks whose median library size is below
MIN_MEDIAN_LIB. Shallow datasets under-detect everything and contribute
unreliable zeros that depress the apparent co-expression rate.

Doublet QC: flag pseudobulks where co-expressing cells have substantially
larger library sizes than single-expressing cells. Homotypic doublets
(two cells in one droplet) inflate library size AND co-expression.

Outputs (this folder):
    credible_counts_per_pseudobulk.csv     headline table
    credible_counts_top.png/.svg           bar chart of top co-expressing pbs
    credible_counts_striatal.png/.svg      striatal MSN focus + literature line
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
# Resolve the per-cell parquet relative to the deposit root (.project_root sentinel).
_PARQUET = next((_r / "per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet"
                for _r in [HERE, *HERE.parents] if (_r / ".project_root").exists()),
               HERE / "per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet")
_DEFAULT_PARQUETS = [
    _PARQUET,
    _PARQUET,
]
PARQUET = next((p for p in _DEFAULT_PARQUETS if p.exists()), _DEFAULT_PARQUETS[0])

# ── Thresholds ───────────────────────────────────────────────────────────────
UMI_THRESH      = 2       # credible-detection UMI threshold for each receptor
MIN_CELLS_PB    = 100     # ignore very tiny pseudobulks (descriptive analysis OK at this size)
MIN_MEDIAN_LIB  = 3000    # ignore shallow-sequenced pseudobulks
MIN_CO_FOR_PLOT = 10      # only plot pseudobulks with at least this many co-cells

CLASS_COLOR = {
    'MSN':          '#8E44AD',
    'Excitatory':   '#C0392B',
    'Inhibitory':   '#2E75B6',
    'Dopaminergic': '#E8792B',
    'Other':        '#888888',
}

def classify(cell_type):
    t = str(cell_type).lower()
    if 'medium spiny' in t or 'direct pathway' in t or 'indirect pathway' in t:
        return 'MSN'
    if 'dopaminergic' in t:
        return 'Dopaminergic'
    if ('gaba' in t or 'interneuron' in t or 'pvalb' in t or 'sst' in t
            or 'vip' in t or 'lamp5' in t or 'sncg' in t or 'chandelier' in t):
        return 'Inhibitory'
    if ('glutamatergic' in t or 'pyramidal' in t
            or re.search(r'^l[0-9]', t)
            or 'intratelencephalic' in t or 'extratelencephalic' in t
            or 'corticothalamic' in t or 'near-projecting' in t):
        return 'Excitatory'
    return 'Other'

# ── Load lean ────────────────────────────────────────────────────────────────
print(f'Loading {PARQUET.name} ...', flush=True)
cols = ['pb_id', 'cell_type', 'tissue', 'total_umi', 'DRD1', 'DRD2']
df = pq.read_table(str(PARQUET), columns=cols).to_pandas()
for c in ('pb_id', 'cell_type', 'tissue'):
    df[c] = df[c].astype('category')
print(f'  {len(df):,} cells loaded', flush=True)

# ── Per-pseudobulk credible counts ───────────────────────────────────────────
# Pre-extract numpy arrays for speed.
A = (df['DRD1'].to_numpy() >= UMI_THRESH).astype(np.int8)
B = (df['DRD2'].to_numpy() >= UMI_THRESH).astype(np.int8)
L = df['total_umi'].to_numpy(dtype=np.float64)
pb_codes = df['pb_id'].cat.codes.to_numpy()
pb_cats = df['pb_id'].cat.categories.to_list()
ct_codes = df['cell_type'].cat.codes.to_numpy()
ct_cats = df['cell_type'].cat.categories.to_list()
ti_codes = df['tissue'].cat.codes.to_numpy()
ti_cats = df['tissue'].cat.categories.to_list()

order = np.argsort(pb_codes, kind='stable')
A, B, L = A[order], B[order], L[order]
pbs, cts, tis = pb_codes[order], ct_codes[order], ti_codes[order]
boundaries = np.concatenate(
    [[0], np.flatnonzero(np.diff(pbs)) + 1, [len(pbs)]])

rows = []
for bi in range(len(boundaries) - 1):
    i0, i1 = int(boundaries[bi]), int(boundaries[bi+1])
    n = i1 - i0
    if n < MIN_CELLS_PB:
        continue
    a, b, l = A[i0:i1], B[i0:i1], L[i0:i1]
    n_d1 = int(a.sum()); n_d2 = int(b.sum())
    n_co = int(((a + b) == 2).sum())
    n_single_d1 = n_d1 - n_co
    n_single_d2 = n_d2 - n_co

    # Library size by group (doublet sniff test)
    if n_co > 0:
        med_lib_co = float(np.median(l[(a + b) == 2]))
    else:
        med_lib_co = np.nan
    mask_single = ((a + b) == 1)
    med_lib_single = float(np.median(l[mask_single])) if mask_single.any() else np.nan
    med_lib_pb = float(np.median(l))

    rows.append(dict(
        pb_id=pb_cats[int(pbs[i0])],
        cell_type=ct_cats[int(cts[i0])],
        region=ti_cats[int(tis[i0])],
        cell_class=classify(ct_cats[int(cts[i0])]),
        n_cells=n,
        median_lib=med_lib_pb,
        n_DRD1_pos=n_d1,
        n_DRD2_pos=n_d2,
        n_co=n_co,
        n_single_DRD1=n_single_d1,
        n_single_DRD2=n_single_d2,
        pct_DRD1=100 * n_d1 / n,
        pct_DRD2=100 * n_d2 / n,
        pct_co=100 * n_co / n,
        pct_co_of_expressing=(100 * n_co / (n_d1 + n_d2 - n_co)
                              if (n_d1 + n_d2 - n_co) > 0 else 0.0),
        median_lib_co=med_lib_co,
        median_lib_single=med_lib_single,
        # Doublet flag: co cells have library size > 1.5x single-expressing median
        doublet_concern=((med_lib_co > 1.5 * med_lib_single)
                         if not (np.isnan(med_lib_co) or np.isnan(med_lib_single))
                         else False),
    ))
res = pd.DataFrame(rows)
print(f'\n{len(res)} pseudobulks pass min cell count ({MIN_CELLS_PB})')

# Depth filter
res_deep = res[res['median_lib'] >= MIN_MEDIAN_LIB].copy()
print(f'{len(res_deep)} pseudobulks pass depth filter '
      f'(median library size >= {MIN_MEDIAN_LIB})')

# Save full table (both pre- and post-depth filter, with flag)
res['passes_depth_filter'] = res['median_lib'] >= MIN_MEDIAN_LIB
res = res.sort_values('n_co', ascending=False)
res.to_csv(HERE / 'credible_counts_per_pseudobulk.csv', index=False)
print(f'Wrote {HERE / "credible_counts_per_pseudobulk.csv"}')

# ── Summary by cell class ────────────────────────────────────────────────────
print('\n=== Summary by cell class (depth-filtered pseudobulks) ===')
summary = (res_deep.groupby('cell_class')
           .agg(n_pbs=('pb_id', 'size'),
                total_cells=('n_cells', 'sum'),
                total_DRD1=('n_DRD1_pos', 'sum'),
                total_DRD2=('n_DRD2_pos', 'sum'),
                total_co=('n_co', 'sum'),
                median_pct_co=('pct_co', 'median'),
                max_pct_co=('pct_co', 'max'))
           .round(3))
summary['pct_co_pooled'] = (100 * summary['total_co']
                            / summary['total_cells']).round(3)
print(summary.to_string())

# ── Striatal MSN focus (literature anchor) ───────────────────────────────────
print('\n=== Striatal MSN pseudobulks (compare to 3-5% literature) ===')
msn = res_deep[res_deep['cell_class'] == 'MSN'].sort_values('n_co', ascending=False)
print(msn[['cell_type', 'region', 'n_cells', 'pct_DRD1', 'pct_DRD2',
           'n_co', 'pct_co', 'doublet_concern']]
      .to_string(index=False, float_format=lambda x: f'{x:.2f}'))

# ── Top co-expressing pseudobulks (overall) ──────────────────────────────────
print(f'\n=== Top 20 pseudobulks by absolute n_co (UMI >= {UMI_THRESH}) ===')
top = (res_deep[res_deep['n_co'] >= MIN_CO_FOR_PLOT]
       .sort_values('n_co', ascending=False).head(20))
print(top[['cell_type', 'region', 'cell_class', 'n_cells',
           'pct_DRD1', 'pct_DRD2', 'n_co', 'pct_co']]
      .to_string(index=False, float_format=lambda x: f'{x:.2f}'))

# ── Figure 1: bar chart of top pseudobulks ───────────────────────────────────
top_plot = (res_deep[res_deep['n_co'] >= MIN_CO_FOR_PLOT]
            .sort_values('n_co', ascending=False).head(25)).iloc[::-1]
fig, (axL, axR) = plt.subplots(1, 2, figsize=(12, 7.5),
                                gridspec_kw=dict(width_ratios=[1, 1]))
y = np.arange(len(top_plot))
colors = [CLASS_COLOR.get(c, '#888888') for c in top_plot['cell_class']]
labels = [f"{ct[:30]} ({r[:18]})" for ct, r in zip(top_plot['cell_type'],
                                                    top_plot['region'])]

# Left: absolute counts
axL.barh(y, top_plot['n_co'], color=colors, edgecolor='black', linewidth=0.3)
axL.set_yticks(y); axL.set_yticklabels(labels, fontsize=7)
axL.set_xlabel(f'Co-expressing cells (DRD1 ≥ {UMI_THRESH} UMI AND DRD2 ≥ {UMI_THRESH} UMI)')
axL.set_title(f'Absolute co-expression counts\n'
              f'(top 25 pseudobulks, depth-filtered)')
for s in ('top', 'right'):
    axL.spines[s].set_visible(False)
# Show numeric values
for i, v in enumerate(top_plot['n_co']):
    axL.text(v, i, f' {int(v):,}', va='center', fontsize=6.5)

# Right: percent of cells
axR.barh(y, top_plot['pct_co'], color=colors, edgecolor='black', linewidth=0.3)
axR.set_yticks(y); axR.set_yticklabels([])
axR.set_xlabel(f'% of cells in pseudobulk')
axR.set_title('% of pseudobulk cells co-expressing')
for s in ('top', 'right'):
    axR.spines[s].set_visible(False)
for i, v in enumerate(top_plot['pct_co']):
    axR.text(v, i, f' {v:.1f}%', va='center', fontsize=6.5)

# Legend
from matplotlib.patches import Patch
handles = [Patch(color=c, label=cls) for cls, c in CLASS_COLOR.items()]
fig.legend(handles=handles, loc='lower center', ncol=5, fontsize=9,
           frameon=False, bbox_to_anchor=(0.5, -0.01))
fig.suptitle('Where do DRD1+DRD2 co-expressing neurons exist in human brain?\n'
             f'CellxGene Census, {len(df):,} neurons, UMI ≥ {UMI_THRESH} threshold',
             fontsize=11)
fig.tight_layout()
fig.subplots_adjust(bottom=0.10)
fig.savefig(HERE / 'credible_counts_top.png', dpi=200, bbox_inches='tight')
fig.savefig(HERE / 'credible_counts_top.svg', bbox_inches='tight')
print(f'\nSaved {HERE / "credible_counts_top.png"}')

# ── Striatal MSN figure with 3-5% literature band ────────────────────────────
if len(msn):
    fig, ax = plt.subplots(figsize=(8, 5))
    msn_plot = msn.iloc[::-1]
    y = np.arange(len(msn_plot))
    ax.barh(y, msn_plot['pct_co'], color=CLASS_COLOR['MSN'],
            edgecolor='black', linewidth=0.4)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{ct[:30]} ({r})" for ct, r
                        in zip(msn_plot['cell_type'], msn_plot['region'])],
                       fontsize=8)
    ax.axvspan(3, 5, color='gray', alpha=0.18, zorder=0,
               label='Literature 3-5% hybrid MSN range')
    ax.set_xlabel(f'% of MSN cells with DRD1 ≥ {UMI_THRESH} UMI AND DRD2 ≥ {UMI_THRESH} UMI')
    ax.set_title('Striatal MSN co-expression vs literature anchor')
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for i, (v, n) in enumerate(zip(msn_plot['pct_co'], msn_plot['n_co'])):
        ax.text(v + 0.3, i, f'{v:.1f}% (n={int(n)})', va='center', fontsize=8)
    ax.legend(loc='lower right', fontsize=9, frameon=False)
    fig.tight_layout()
    fig.savefig(HERE / 'credible_counts_striatal.png', dpi=200)
    fig.savefig(HERE / 'credible_counts_striatal.svg')
    print(f'Saved {HERE / "credible_counts_striatal.png"}')
