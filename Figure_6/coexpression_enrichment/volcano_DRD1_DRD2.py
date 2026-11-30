#!/usr/bin/env python3
"""
Per-pseudobulk volcano plot for DRD1+DRD2 co-expression.

x-axis: log2(observed / expected) under within-pseudobulk independence.
y-axis: -log10(BH-adjusted q-value) from Fisher's exact test on the per-pb
        2x2 detection table.
Each point = one neuronal pseudobulk. Color = cell class.

Cell classes:
  MSN              striatal medium spiny neurons (direct, indirect, unlabeled)
  Excitatory       cortical glutamatergic / pyramidal / L#-projecting neurons
  Inhibitory       cortical GABAergic / interneuron subclasses
  Dopaminergic     SNc/VTA dopaminergic neurons
  Other            anything not matching the above

Outputs:
    volcano_DRD1_DRD2.png/.svg
    volcano_DRD1_DRD2_results.csv   per-pb table behind the plot
"""
import re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
_CANDIDATES = [
    HERE / '..' / '..' / 'data' / 'gpcr_patterns_pseudobulk_FULL.csv',
    HERE / '..' / '..' / '..' / 'data' / 'gpcr_patterns_pseudobulk_FULL.csv',
]
DATA = next((c for c in _CANDIDATES if c.exists()), _CANDIDATES[-1])

MIN_ALL = 200      # min cells in pseudobulk
MIN_EXP = 5        # min expected co-detection count (for ratio stability)

NEURON_PAT = (r'neuron|interneuron|gabaergic|glutamatergic|pyramidal|medium spiny|'
              r'granule cell|purkinje|stellate|unipolar brush|brush cell|'
              r'cajal-retzius|chandelier|dopaminergic|noradrenergic|'
              r'intratelencephalic|extratelencephalic|corticothalamic|near-projecting')

RECS = {'DRD1', 'DRD2', 'DRD3', 'DRD4', 'DRD5'}

# ── Load + parse ─────────────────────────────────────────────────────────────
df = pd.read_csv(DATA)
ct = df['cell_type'].astype(str).str.strip().str.lower()
is_neuron = (ct.str.contains(NEURON_PAT, regex=True, na=False)
             | ct.str.contains(r'^l[0-9]', regex=True, na=False))
dop = df[(df['family'] == 'dopamine') & is_neuron].copy()
for c in ('n_cells', 'n_cells_all', 'n_cells_expr'):
    dop[c] = pd.to_numeric(dop[c])

def parse_pat(s):
    return frozenset(t for t in re.split(r'[+/]', str(s).strip().upper())
                     if t in RECS)

dop['recset'] = dop['pattern'].map(parse_pat)
dop = dop[dop['recset'].map(len) > 0]

# ── Cell class classifier ────────────────────────────────────────────────────
def classify(cell_type):
    t = cell_type.lower()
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

# ── Per-pseudobulk test ──────────────────────────────────────────────────────
rows = []
for pb, g in dop.groupby('pb_id'):
    n_all = int(g['n_cells_all'].iloc[0])
    if n_all < MIN_ALL:
        continue
    n1 = sum(int(n) for rs, n in zip(g['recset'], g['n_cells']) if 'DRD1' in rs)
    n2 = sum(int(n) for rs, n in zip(g['recset'], g['n_cells']) if 'DRD2' in rs)
    nb = sum(int(n) for rs, n in zip(g['recset'], g['n_cells'])
             if 'DRD1' in rs and 'DRD2' in rs)
    if n1 == 0 or n2 == 0:
        continue
    exp = n1 * n2 / n_all
    if exp < MIN_EXP:
        continue
    both, i_only, j_only, neither = nb, n1 - nb, n2 - nb, n_all - n1 - n2 + nb
    OR, p = fisher_exact([[both, i_only], [j_only, neither]],
                         alternative='two-sided')
    rows.append(dict(
        pb_id=pb,
        cell_type=g['cell_type'].iloc[0],
        region=g['tissue_label'].iloc[0],
        cell_class=classify(g['cell_type'].iloc[0]),
        n_all=n_all,
        DRD1_pct=100 * n1 / n_all,
        DRD2_pct=100 * n2 / n_all,
        both_pct=100 * nb / n_all,
        exp_pct=100 * exp / n_all,
        obs_over_exp=nb / exp,
        log2_OE=np.log2(nb / exp) if nb > 0 else np.nan,
        p_fisher=p,
    ))
res = pd.DataFrame(rows).reset_index(drop=True)

# BH-adjusted q-values across all tested pseudobulks
res = res.sort_values('p_fisher').reset_index(drop=True)
m = len(res)
res['rank'] = np.arange(1, m + 1)
q = (res['p_fisher'] * m / res['rank']).values
q = np.minimum.accumulate(q[::-1])[::-1]
res['q_BH'] = np.clip(q, 0, 1)
res['neg_log10_q'] = -np.log10(res['q_BH'].clip(lower=1e-300))
res = res.drop(columns='rank')
res.to_csv(HERE / 'volcano_DRD1_DRD2_results.csv', index=False)

print(f'Pseudobulks tested: {m}')
print(f'BH q<0.05         : {(res["q_BH"]<0.05).sum()}')
print(f'   ...of those enriched (log2_OE>0): '
      f'{((res["q_BH"]<0.05) & (res["log2_OE"]>0)).sum()}')
print(f'   ...of those depleted (log2_OE<0): '
      f'{((res["q_BH"]<0.05) & (res["log2_OE"]<0)).sum()}')

# ── Volcano plot ─────────────────────────────────────────────────────────────
CLASS_COLOR = {
    'MSN':          '#8E44AD',   # purple
    'Excitatory':   '#C0392B',   # red
    'Inhibitory':   '#2E75B6',   # blue
    'Dopaminergic': '#E8792B',   # orange (Gs convention)
    'Other':        '#888888',   # grey
}
CLASS_ORDER = ['MSN', 'Excitatory', 'Inhibitory', 'Dopaminergic', 'Other']

fig, ax = plt.subplots(figsize=(7.5, 6.2))

# Reference lines
ax.axvline(0, color='0.7', lw=0.8, zorder=1)
ax.axhline(-np.log10(0.05), color='0.5', lw=0.8, ls='--', zorder=1)
ax.text(ax.get_xlim()[1] if ax.get_xlim()[1] > 0 else 1.5,
        -np.log10(0.05), '  q = 0.05', color='0.4', fontsize=8,
        va='center', ha='left')

# Marker size proportional to sqrt of cell count
sizes = 8 + 20 * np.sqrt(res['n_all'] / 1000).clip(upper=12)

for cls in CLASS_ORDER:
    m = res['cell_class'] == cls
    if not m.any():
        continue
    ax.scatter(res.loc[m, 'log2_OE'], res.loc[m, 'neg_log10_q'],
               s=sizes[m], c=CLASS_COLOR[cls], alpha=0.75,
               edgecolor='black', linewidth=0.3,
               label=f'{cls} (n={int(m.sum())})', zorder=3)

# Annotate the most extreme points (top 3 per direction)
to_label = pd.concat([
    res[res['q_BH'] < 0.05].nlargest(4, 'log2_OE'),
    res[res['q_BH'] < 0.05].nsmallest(3, 'log2_OE'),
])
for _, r in to_label.iterrows():
    short = f"{r['cell_type'].split()[0][:18]} ({r['region'][:18]})"
    ax.annotate(short,
                xy=(r['log2_OE'], r['neg_log10_q']),
                xytext=(6, 4), textcoords='offset points',
                fontsize=7, color='0.2', zorder=4)

ax.set_xlabel('log2(observed / expected)  '
              '— right: co-expressed above chance')
ax.set_ylabel('-log10(BH-adjusted q)')
ax.set_title('DRD1 + DRD2 co-expression per pseudobulk\n'
             f'({len(res)} neuronal pseudobulks, n_cells ≥ {MIN_ALL}, '
             f'expected co-count ≥ {MIN_EXP})')
ax.legend(loc='lower right', fontsize=8, framealpha=0.9)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
ax.grid(True, alpha=0.2, zorder=0)

fig.tight_layout()
fig.savefig(HERE / 'volcano_DRD1_DRD2.png', dpi=200)
fig.savefig(HERE / 'volcano_DRD1_DRD2.svg')
print(f'\nSaved {HERE / "volcano_DRD1_DRD2.png"}')
