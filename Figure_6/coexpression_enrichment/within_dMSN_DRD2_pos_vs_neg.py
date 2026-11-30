#!/usr/bin/env python3
"""
Quick check: within direct-pathway MSN clusters, do DRD2+ cells differ from
DRD2- cells across the other 26 genes we have?

Limited by our 28-gene panel — we don't have the canonical MSN identity
markers (TAC1, PDYN, PENK, FOXP2, etc.), only the cAMP signaling machinery
(DRDs, ADCYs, ADORAs, PDE4s, G-proteins). So this can only detect signaling-
machinery differences, not pan-transcriptome cell-type-identity differences.

If even one or two AC / G-protein / PDE / ADORA genes differ noticeably,
that's a tiny breadcrumb toward "DRD2+ dMSN cells configure their cAMP
machinery differently." If everything looks identical, that's not strong
evidence either way (a true hybrid subpopulation might differ at TFs and
projection genes we don't have).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import fisher_exact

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
OTHER_GENES = [g for g in GENES if g not in ('DRD1','DRD2')]

print('Loading parquet (memory-aware: filter dMSN cells via pyarrow before pandas)...',
      flush=True)
import pyarrow as pa
import pyarrow.compute as pc
# Read as pyarrow Table (lower peak memory than direct to_pandas)
table = pq.read_table(str(PARQUET), columns=['cell_type','tissue']+GENES)
# Filter to direct-pathway MSN cells from striatal regions before pandas-ifying
striatal_set = pa.array(['caudate nucleus', 'putamen', 'nucleus accumbens'])
mask = pc.and_(
    pc.equal(table['cell_type'], 'direct pathway medium spiny neuron'),
    pc.is_in(table['tissue'], value_set=striatal_set),
)
table = table.filter(mask)
print(f'  filtered to dMSN cells: {table.num_rows:,}', flush=True)
df = table.to_pandas()
del table
print(f'  loaded {len(df):,} cells', flush=True)

# dMSN pseudobulks we care about
TARGETS = [
    ('direct pathway medium spiny neuron', 'caudate nucleus'),
    ('direct pathway medium spiny neuron', 'putamen'),
    ('direct pathway medium spiny neuron', 'nucleus accumbens'),
]

for ct, tis in TARGETS:
    mask = (df['cell_type'] == ct) & (df['tissue'] == tis)
    sub = df[mask].copy()
    if len(sub) < 200:
        continue

    # Split by DRD2 status (UMI >= 2 threshold, consistent with figure 1)
    drd2_pos = sub['DRD2'] >= 2
    drd2_neg = sub['DRD2'] == 0
    n_pos = int(drd2_pos.sum())
    n_neg = int(drd2_neg.sum())
    pos = sub[drd2_pos]
    neg = sub[drd2_neg]

    print('\n' + '='*82)
    print(f'{ct} ({tis})')
    print(f'  total cells: {len(sub):,}   DRD2+ (UMI>=2): {n_pos}   DRD2- (UMI==0): {n_neg}')

    rows = []
    for g in OTHER_GENES:
        p_pos = (pos[g] >= 1).mean() if n_pos else 0
        p_neg = (neg[g] >= 1).mean() if n_neg else 0
        med_pos = float(pos.loc[pos[g] >= 1, g].median()) if (pos[g] >= 1).any() else 0
        med_neg = float(neg.loc[neg[g] >= 1, g].median()) if (neg[g] >= 1).any() else 0
        # Fisher exact on detection rates
        a = int((pos[g] >= 1).sum())
        b = n_pos - a
        c = int((neg[g] >= 1).sum())
        d = n_neg - c
        if a + b > 0 and c + d > 0 and (a + c) > 0:
            try:
                _, pval = fisher_exact([[a, b], [c, d]])
            except Exception:
                pval = np.nan
        else:
            pval = np.nan
        rows.append(dict(
            gene=g,
            pct_DRD2pos=100*p_pos,
            pct_DRD2neg=100*p_neg,
            ratio=(p_pos / p_neg) if p_neg > 0 else np.nan,
            log2_ratio=np.log2(p_pos / p_neg) if (p_pos > 0 and p_neg > 0) else np.nan,
            med_UMI_pos=med_pos,
            med_UMI_neg=med_neg,
            p_fisher=pval,
        ))
    r = pd.DataFrame(rows)
    # BH adjust across 26 tests
    m = len(r)
    r_sorted = r.sort_values('p_fisher').reset_index(drop=True)
    rank = np.arange(1, m+1)
    q = (r_sorted['p_fisher'].values * m / rank)
    r_sorted['q_BH'] = np.clip(np.minimum.accumulate(q[::-1])[::-1], 0, 1)

    # Show genes ranked by absolute log2 ratio (and significance)
    r_show = r_sorted.sort_values('q_BH').head(15)
    print('  Top 15 genes by Fisher significance (DRD2+ vs DRD2- dMSN subsets):')
    with pd.option_context('display.width', 130):
        print(r_show[['gene','pct_DRD2pos','pct_DRD2neg','ratio','log2_ratio','med_UMI_pos','med_UMI_neg','p_fisher','q_BH']]
              .to_string(index=False, float_format=lambda x: f'{x:.3g}' if pd.notna(x) else 'nan'))
    # Save full
    safe = f'{ct.replace(" ","_")}__{tis.replace(" ","_")}'
    r_sorted.to_csv(HERE / f'within_dMSN_DRD2pos_vs_neg__{safe}.csv', index=False)
