#!/usr/bin/env python3
"""Plots from the per-pseudobulk DRD1+DRD2 robust-logistic results.

Generates:
  volcano_adjusted_DRD1_DRD2.png    log2 OE × -log10(q), colored by cell class
  naive_vs_adjusted_DRD1_DRD2.png   naive vs library-size-adjusted log-OR
  threshold_sensitivity_DRD1_DRD2.png  adjusted log-OR per pb at UMI 1/2/3
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent

CLASS_COLOR = {
    'MSN':          '#8E44AD',
    'Excitatory':   '#C0392B',
    'Inhibitory':   '#2E75B6',
    'Dopaminergic': '#E8792B',
    'Other':        '#888888',
}
CLASS_ORDER = ['MSN', 'Excitatory', 'Inhibitory', 'Dopaminergic', 'Other']

r1 = pd.read_csv(HERE / 'results_DRD1_DRD2_UMI1.csv')
r2 = pd.read_csv(HERE / 'results_DRD1_DRD2_UMI2.csv')
r3 = pd.read_csv(HERE / 'results_DRD1_DRD2_UMI3.csv')

for r in (r1, r2, r3):
    r['log2_OE_clip'] = r['log2_OE'].clip(lower=-5, upper=8)
    r['neg_log10_q'] = -np.log10(r['q_BH'].clip(lower=1e-300))

# ── Volcano: adjusted log-OR × -log10(q) at UMI≥1 ───────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

for ax, r, title in [(axes[0], r1, 'UMI ≥ 1  (n=304 pbs)')]:
    sizes = 8 + 25 * np.sqrt(r['n_cells'] / 1000).clip(upper=15)
    ax.axvline(0, color='0.7', lw=0.8, zorder=1)
    ax.axhline(-np.log10(0.05), color='0.5', lw=0.8, ls='--', zorder=1)
    for cls in CLASS_ORDER:
        mask = r['cell_class'] == cls
        if not mask.any():
            continue
        ax.scatter(r.loc[mask, 'beta_adjusted'], r.loc[mask, 'neg_log10_q'],
                   s=sizes[mask], c=CLASS_COLOR[cls], alpha=0.75,
                   edgecolor='black', linewidth=0.3,
                   label=f'{cls} (n={int(mask.sum())})', zorder=3)
    ax.set_xlabel('library-size-adjusted log-OR (DRD2 | DRD1)')
    ax.set_ylabel('-log10(BH q)')
    ax.set_title(f'Volcano: DRD1+DRD2 ({title})')
    ax.legend(fontsize=8, loc='upper right')
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    # Annotate the extremes
    sig = r[r['q_BH'] < 0.05]
    if len(sig):
        for _, row in pd.concat([sig.nlargest(4, 'beta_adjusted'),
                                 sig.nsmallest(3, 'beta_adjusted')]).iterrows():
            label = f"{str(row['cell_type']).split()[0][:16]} ({str(row['region'])[:18]})"
            ax.annotate(label, xy=(row['beta_adjusted'], row['neg_log10_q']),
                        xytext=(5, 4), textcoords='offset points',
                        fontsize=6.5, color='0.2', zorder=4)

# ── Naive vs adjusted scatter ───────────────────────────────────────────────
ax = axes[1]
sig1 = r1[r1['q_BH'] < 0.05].copy()
ax.axhline(0, color='0.7', lw=0.6); ax.axvline(0, color='0.7', lw=0.6)
xy = (min(r1['beta_naive'].min(), r1['beta_adjusted'].min()) - 0.2,
      max(r1['beta_naive'].max(), r1['beta_adjusted'].max()) + 0.2)
ax.plot(xy, xy, 'k--', lw=0.7, alpha=0.5, label='y=x (no adjustment effect)')
for cls in CLASS_ORDER:
    mask = r1['cell_class'] == cls
    if not mask.any():
        continue
    ax.scatter(r1.loc[mask, 'beta_naive'], r1.loc[mask, 'beta_adjusted'],
               s=14, c=CLASS_COLOR[cls], alpha=0.55,
               edgecolor='black', linewidth=0.2,
               label=f'{cls} (n={int(mask.sum())})', zorder=3)
ax.set_xlabel('naive log-OR (no library-size covariate)')
ax.set_ylabel('library-size-adjusted log-OR')
ax.set_title('Naive vs adjusted log-OR per pseudobulk (UMI ≥ 1)\n'
             'Points below y=x: signal weakened by depth adjustment')
ax.legend(fontsize=8, loc='upper left')
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)

fig.tight_layout()
fig.savefig(HERE / 'volcano_naive_vs_adjusted_DRD1_DRD2.png', dpi=200)
fig.savefig(HERE / 'volcano_naive_vs_adjusted_DRD1_DRD2.svg')
print(f'Saved {HERE / "volcano_naive_vs_adjusted_DRD1_DRD2.png"}')

# ── Threshold sensitivity tracking ──────────────────────────────────────────
# For pseudobulks present at all three thresholds with q<0.05 at T=1, track
# how beta_adjusted changes as T tightens. Real biology should be stable;
# noise-driven enrichment should collapse.
common = (set(r1.loc[r1['q_BH'] < 0.05, 'pb_id'])
          & set(r2['pb_id']) & set(r3['pb_id']))

r1_top = r1[r1['pb_id'].isin(common)].nlargest(12, 'beta_adjusted')
r1_bot = r1[r1['pb_id'].isin(common)].nsmallest(6, 'beta_adjusted')

track_ids = list(r1_top['pb_id']) + list(r1_bot['pb_id'])
beta_t = {1: dict(zip(r1['pb_id'], r1['beta_adjusted'])),
          2: dict(zip(r2['pb_id'], r2['beta_adjusted'])),
          3: dict(zip(r3['pb_id'], r3['beta_adjusted']))}

fig, ax = plt.subplots(figsize=(10, 6))
for pb in track_ids:
    cls = r1.loc[r1['pb_id'] == pb, 'cell_class'].iloc[0]
    label = f"{r1.loc[r1['pb_id'] == pb, 'cell_type'].iloc[0].split()[0][:18]}, " \
            f"{str(r1.loc[r1['pb_id'] == pb, 'region'].iloc[0])[:22]}"
    ys = [beta_t[T].get(pb, np.nan) for T in [1, 2, 3]]
    ax.plot([1, 2, 3], ys, marker='o', color=CLASS_COLOR.get(cls, '#888'),
            alpha=0.7, lw=1.2)
    if not np.isnan(ys[2]):
        ax.annotate(label, xy=(3.02, ys[2]), fontsize=6.5, va='center',
                    color=CLASS_COLOR.get(cls, '#888'))
ax.axhline(0, color='0.6', lw=0.7)
ax.set_xticks([1, 2, 3])
ax.set_xlabel('UMI detection threshold')
ax.set_ylabel('library-size-adjusted log-OR (DRD2 | DRD1)')
ax.set_title('Threshold sensitivity: top-enriched (lines climb) and '
             'top-depleted (lines drop) DRD1+DRD2 pseudobulks\n'
             '(Stable lines → robust biology; collapsing lines → '
             'ambient RNA / noise)')
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
ax.set_xlim(0.85, 3.6)

fig.tight_layout()
fig.savefig(HERE / 'threshold_sensitivity_DRD1_DRD2.png', dpi=200)
print(f'Saved {HERE / "threshold_sensitivity_DRD1_DRD2.png"}')
