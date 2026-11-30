#!/usr/bin/env python3
"""
Test the "hybrid hidden in dMSN cluster" hypothesis directly.

Compares 28-gene expression profiles across four groups within the same
brain region:
  1. DRD2-  dMSN  — canonical direct-pathway MSN identity
  2. DRD2+  dMSN  — the cells we suspect are hybrids hiding in dMSN cluster
  3. unlabeled MSN — the suspected hybrid cluster the atlas couldn't classify
  4. iMSN          — canonical indirect-pathway MSN, for reference

If group 2 (DRD2+ dMSN) profiles cluster with group 3 (unlabeled MSN), that
supports the hypothesis that the 5% co-expressers in the dMSN cluster are
mis-classified hybrids, not random dMSNs with stochastic DRD2 detection.

Outputs:
    dMSN_DRD2pos_vs_unlabeled_<region>.png/.svg
        Heatmap: 28 genes × 4 groups, detection rate (% of cells with UMI>=1)
        Plus Pearson correlation matrix between the 4 group profiles.
    dMSN_DRD2pos_vs_unlabeled_profiles.csv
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

GENES = ['DRD1','DRD2','DRD3','DRD4','DRD5',
         'ADCY1','ADCY2','ADCY3','ADCY4','ADCY5','ADCY6','ADCY7','ADCY8','ADCY9','ADCY10',
         'ADORA1','ADORA2A','ADORA2B','ADORA3',
         'PDE4A','PDE4B','PDE4C','PDE4D',
         'GNAS','GNAI1','GNAI2','GNAI3','GNAO1']

# Load only MSN cells from caudate/putamen to keep memory tight
print('Loading MSN cells from caudate/putamen...', flush=True)
table = pq.read_table(str(PARQUET), columns=['cell_type','tissue']+GENES)
msn_types = pa.array(['direct pathway medium spiny neuron',
                       'indirect pathway medium spiny neuron',
                       'medium spiny neuron'])
striatal = pa.array(['caudate nucleus', 'putamen'])
table = table.filter(pc.and_(
    pc.is_in(table['cell_type'], value_set=msn_types),
    pc.is_in(table['tissue'], value_set=striatal),
))
df = table.to_pandas()
del table
print(f'  {len(df):,} MSN cells loaded', flush=True)

def classify_group(row):
    ct = row['cell_type']
    if ct == 'indirect pathway medium spiny neuron':
        return 'iMSN'
    if ct == 'medium spiny neuron':
        return 'unlabeled_MSN'
    if ct == 'direct pathway medium spiny neuron':
        return 'dMSN_DRD2+' if row['DRD2'] >= 2 else 'dMSN_DRD2-'
    return None

df['group'] = df.apply(classify_group, axis=1)
df = df[df['group'].notna()]

GROUP_ORDER = ['dMSN_DRD2-', 'dMSN_DRD2+', 'unlabeled_MSN', 'iMSN']
GROUP_COLOR = {
    'dMSN_DRD2-':    '#777777',
    'dMSN_DRD2+':    '#C0392B',
    'unlabeled_MSN': '#8E44AD',
    'iMSN':          '#2E75B6',
}

# Per region (caudate, putamen): detection rate for each of 28 genes × 4 groups
for region in ['caudate nucleus', 'putamen']:
    sub = df[df['tissue'] == region]
    rates = pd.DataFrame({g: {grp: float((s[g] >= 1).mean())
                              for grp, s in sub.groupby('group')}
                          for g in GENES}).T
    # Reorder columns to GROUP_ORDER
    rates = rates[[c for c in GROUP_ORDER if c in rates.columns]]
    counts = sub['group'].value_counts().to_dict()
    print(f'\n=== {region} ===')
    print(f'  group sizes: {[f"{g}={counts.get(g,0)}" for g in GROUP_ORDER]}')
    print(f'\nDetection rates (% of cells with UMI >= 1), per gene × group:')
    print((rates * 100).round(1).to_string())

    # Pearson correlation between group profiles (on detection-rate vector)
    corr = rates.corr(method='pearson')
    print(f'\nPearson correlation between group detection profiles:')
    print(corr.round(3).to_string())

    rates.to_csv(HERE / f'dMSN_DRD2pos_vs_unlabeled_profiles_{region.replace(" ","_")}.csv')

    # ── Figure: heatmap of detection rates ──
    fig, axes = plt.subplots(1, 2, figsize=(13, 9),
                             gridspec_kw=dict(width_ratios=[3, 2]))
    axL, axR = axes
    im = axL.imshow((rates * 100).values, aspect='auto', cmap='viridis',
                    vmin=0, vmax=100)
    axL.set_xticks(range(len(rates.columns)))
    axL.set_xticklabels(rates.columns, rotation=20, ha='right')
    axL.set_yticks(range(len(rates.index)))
    axL.set_yticklabels(rates.index, fontsize=9)
    axL.set_title(f'{region}: % of cells with UMI ≥ 1, by gene and MSN subgroup')
    for i in range(len(rates.index)):
        for j in range(len(rates.columns)):
            v = rates.values[i, j] * 100
            color = 'white' if v < 50 else 'black'
            axL.text(j, i, f'{v:.0f}', ha='center', va='center',
                     fontsize=7, color=color)
    cbar = fig.colorbar(im, ax=axL, shrink=0.7)
    cbar.set_label('% cells detecting (UMI ≥ 1)')

    # Right panel: correlation between group profiles
    im2 = axR.imshow(corr.values, cmap='RdBu_r', vmin=-1, vmax=1)
    axR.set_xticks(range(len(corr.columns)))
    axR.set_xticklabels(corr.columns, rotation=20, ha='right')
    axR.set_yticks(range(len(corr.index)))
    axR.set_yticklabels(corr.index)
    axR.set_title('Pearson correlation between\ngroup gene-detection profiles')
    for i in range(len(corr.index)):
        for j in range(len(corr.columns)):
            v = corr.values[i, j]
            axR.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=10,
                     color='white' if abs(v) > 0.7 else 'black')
    fig.colorbar(im2, ax=axR, shrink=0.7)

    fig.suptitle(f'Test: are DRD2+ dMSN cells transcriptionally similar to '
                 f'unlabeled MSN cells?  ({region})', fontsize=12)
    fig.tight_layout()
    safe = region.replace(' ', '_')
    fig.savefig(HERE / f'dMSN_DRD2pos_vs_unlabeled_{safe}.png', dpi=200)
    fig.savefig(HERE / f'dMSN_DRD2pos_vs_unlabeled_{safe}.svg')
    print(f'  saved {HERE / f"dMSN_DRD2pos_vs_unlabeled_{safe}.png"}')
