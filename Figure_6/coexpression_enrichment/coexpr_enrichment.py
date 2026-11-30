#!/usr/bin/env python3
"""
Dopamine receptor co-expression enrichment vs an independence null.

Question
--------
Given how prevalent each single dopamine receptor is, are receptor PAIRS
co-expressed more often than chance? This script quantifies the deviation
from a "receptors are expressed independently" null model.

Data
----
<thesis root>/data/gpcr_patterns_pseudobulk_FULL.csv
    One row per (exact co-expression pattern x pseudobulk). `n_cells` is
    the number of cells in that pseudobulk whose dopamine-receptor set is
    EXACTLY `pattern`. Because every exact pattern is enumerated, the full
    per-pseudobulk joint distribution of DRD1..DRD5 presence is recoverable.

Two universes (run side by side)
--------------------------------
ENGAGED : only "engaged" neuronal pseudobulks (>=20% of cells express any
          DRD, and >=50 expressing cells). This is the universe used by
          Fig 1 panels b/c. ~1.7M neurons, ~32% express >=1 DRD.
ALL     : every neuronal pseudobulk, no expression-based pre-selection.
          ~5.2M neurons, ~17% express >=1 DRD. Cleaner "above random" test
          because it does not condition on regions being DRD-rich.

Universe convention
-------------------
All neurons in the chosen pseudobulks. Cells expressing zero DRDs are
included via n_cells_all - (cells expressing >=1 DRD). The all-neuron
universe keeps the independence null clean: each receptor is Bernoulli(p_i)
and the expected pair rate is simply p_i * p_j.

Three analyses (per universe)
-----------------------------
1. Pooled per-pair enrichment: observed P(i & j both present) vs expected
   p_i * p_j, observed/expected ratio, log2 enrichment, Fisher exact OR + p.
2. Stratified per-pair enrichment (Mantel-Haenszel): pools per-pseudobulk
   2x2 tables and CMH test, controlling for cell-type confounding
   (Simpson's paradox: a pair each enriched in the same cell type looks
   correlated even if independent within every cell type).
3. Independence null for the receptor-count distribution: per pseudobulk
   the count of DRD types per cell is a Poisson-binomial of its five
   marginals; we compute the exact expected 0/1/2/3/4/5 distribution and a
   Monte Carlo sampling envelope, then compare to observed.

Outputs (this folder)
---------------------
    coexpr_enrichment_results_ENGAGED.csv   per-pair table, engaged universe
    coexpr_enrichment_results_ALL.csv       per-pair table, all-neuron universe
    coexpr_enrichment_compare.csv           side-by-side key columns
    coexpr_count_distribution_ENGAGED.csv   count dist, engaged universe
    coexpr_count_distribution_ALL.csv       count dist, all-neuron universe
    coexpr_enrichment.png/.svg              4-panel figure (both universes)
"""
import re
from pathlib import Path
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent
_CANDIDATES = [
    HERE / '..' / '..' / 'data' / 'gpcr_patterns_pseudobulk_FULL.csv',
    HERE / '..' / '..' / '..' / 'data' / 'gpcr_patterns_pseudobulk_FULL.csv',
]
DATA = next((c for c in _CANDIDATES if c.exists()), _CANDIDATES[-1])

# ── Config ───────────────────────────────────────────────────────────────────
FAMILY = 'dopamine'
RECS = ['DRD1', 'DRD2', 'DRD3', 'DRD4', 'DRD5']
THR_FRAC_ANY = 0.20      # "engaged": >=20% of cells express any DRD
MIN_CELLS_EXPR = 50      # ...and >=50 expressing cells
N_MC = 20000             # Monte Carlo iterations for the count-dist envelope
RNG = np.random.default_rng(0)

NEURON_PAT = (r'neuron|interneuron|gabaergic|glutamatergic|pyramidal|medium spiny|'
              r'granule cell|purkinje|stellate|unipolar brush|brush cell|'
              r'cajal-retzius|chandelier|dopaminergic|noradrenergic|'
              r'intratelencephalic|extratelencephalic|corticothalamic|near-projecting')

# ── Load + neuron filter (shared across both universes) ──────────────────────
df = pd.read_csv(DATA)
ct = df['cell_type'].astype(str).str.strip().str.lower()
df['is_neuron'] = (ct.str.contains(NEURON_PAT, regex=True, na=False)
                   | ct.str.contains(r'^l[0-9]', regex=True, na=False))
dop_all = df[(df['family'] == FAMILY) & df['is_neuron']].copy()

def parse_pattern(s):
    toks = re.split(r'[+/]', str(s).strip().upper())
    return frozenset(t for t in toks if t in RECS)

dop_all['recset'] = dop_all['pattern'].map(parse_pattern)
dop_all = dop_all[dop_all['recset'].map(len) > 0]

def mantel_haenszel(tables):
    """tables: list of (a, b, c, d) 2x2 counts (a=both+, b=i+j-, c=i-j+, d=both-).
       Returns (OR_MH, chi2_CMH, p_CMH)."""
    from scipy.stats import chi2 as chi2_dist
    num = den = 0.0
    sum_a = sum_Ea = sum_Va = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n == 0:
            continue
        num += a * d / n
        den += b * c / n
        r1, r2 = a + b, c + d
        c1, c2 = a + c, b + d
        sum_a += a
        sum_Ea += r1 * c1 / n
        if n > 1:
            sum_Va += (r1 * r2 * c1 * c2) / (n * n * (n - 1))
    or_mh = num / den if den > 0 else np.inf
    if sum_Va > 0:
        chi2 = (abs(sum_a - sum_Ea) - 0.5) ** 2 / sum_Va
        p_cmh = float(chi2_dist.sf(chi2, 1))
    else:
        chi2, p_cmh = np.nan, np.nan
    return or_mh, chi2, p_cmh

def run_universe(name, engaged_only):
    """Run the full enrichment analysis on one universe.
       Returns (per_pair_df, count_dist_df, summary_dict)."""
    dop = dop_all
    pb_meta = (dop.groupby('pb_id', as_index=False)
                  .agg(n_cells_all=('n_cells_all', 'first'),
                       n_cells_expr=('n_cells_expr', 'first')))
    pb_meta['frac_expr_any'] = pb_meta['n_cells_expr'] / pb_meta['n_cells_all']
    if engaged_only:
        keep = pb_meta[(pb_meta['frac_expr_any'] >= THR_FRAC_ANY)
                       & (pb_meta['n_cells_expr'] >= MIN_CELLS_EXPR)]
    else:
        keep = pb_meta
    dop = dop[dop['pb_id'].isin(keep['pb_id'])]

    N_PB = keep.shape[0]
    N_ALL = int(keep['n_cells_all'].sum())
    N_EXPR = int(keep['n_cells_expr'].sum())

    # Per-pseudobulk joint distribution: recset -> count, plus frozenset() zeros.
    pb_tables = []
    for pb_id, g in dop.groupby('pb_id'):
        n_all = int(g['n_cells_all'].iloc[0])
        counts = {}
        for rs, n in zip(g['recset'], g['n_cells']):
            counts[rs] = counts.get(rs, 0) + int(n)
        n_expr = sum(counts.values())
        counts[frozenset()] = max(n_all - n_expr, 0)
        pb_tables.append(counts)

    # Pooled marginals
    C = {r: sum(n for tbl in pb_tables for rs, n in tbl.items() if r in rs)
         for r in RECS}
    p = {r: C[r] / N_ALL for r in RECS}

    # Per-pair table
    rows = []
    for a, b in combinations(RECS, 2):
        O = sum(n for tbl in pb_tables for rs, n in tbl.items()
                if a in rs and b in rs)
        E = p[a] * p[b] * N_ALL
        both = O
        i_only = C[a] - O
        j_only = C[b] - O
        neither = N_ALL - C[a] - C[b] + O
        or_pool, p_fisher = fisher_exact([[both, i_only], [j_only, neither]],
                                         alternative='two-sided')
        strat = []
        n_pbs_present = 0
        for tbl in pb_tables:
            n_all = sum(tbl.values())
            aa = sum(n for rs, n in tbl.items() if a in rs and b in rs)
            ai = sum(n for rs, n in tbl.items() if a in rs and b not in rs)
            bj = sum(n for rs, n in tbl.items() if b in rs and a not in rs)
            dd = n_all - aa - ai - bj
            strat.append((aa, ai, bj, dd))
            if aa > 0:
                n_pbs_present += 1
        or_mh, chi2_cmh, p_cmh = mantel_haenszel(strat)
        rows.append(dict(
            universe=name, pair=f'{a}+{b}',
            obs_cells=O, obs_frac_pct=100 * O / N_ALL,
            exp_cells=E, exp_frac_pct=100 * E / N_ALL,
            obs_over_exp=O / E if E > 0 else np.nan,
            log2_enrich=np.log2(O / E) if O > 0 and E > 0 else np.nan,
            OR_pooled=or_pool, p_fisher=p_fisher,
            OR_mantel_haenszel=or_mh, p_CMH=p_cmh,
            n_pbs_with_pair=n_pbs_present,
        ))
    per_pair = pd.DataFrame(rows).sort_values('obs_over_exp', ascending=False)

    # Receptor-count distribution
    obs_dist = np.zeros(len(RECS) + 1)
    for tbl in pb_tables:
        for rs, n in tbl.items():
            obs_dist[len(rs)] += n

    exp_dist = np.zeros(len(RECS) + 1)
    pb_pmfs, pb_ns = [], []
    for tbl in pb_tables:
        n_all = sum(tbl.values())
        if n_all == 0:
            continue
        pis = [sum(n for rs, n in tbl.items() if r in rs) / n_all for r in RECS]
        pmf = np.array([1.0])
        for pi in pis:
            pmf = np.convolve(pmf, [1 - pi, pi])
        exp_dist += pmf * n_all
        pb_pmfs.append(pmf)
        pb_ns.append(n_all)

    mc = np.zeros((N_MC, len(RECS) + 1))
    for pmf, n_all in zip(pb_pmfs, pb_ns):
        mc += RNG.multinomial(n_all, pmf, size=N_MC)
    mc_lo = np.percentile(mc, 2.5, axis=0)
    mc_hi = np.percentile(mc, 97.5, axis=0)

    count_dist = pd.DataFrame({
        'universe': name,
        'n_receptors': np.arange(len(RECS) + 1),
        'observed': obs_dist.astype(int),
        'expected_indep': exp_dist,
        'mc_lo_2.5': mc_lo, 'mc_hi_97.5': mc_hi,
        'obs_frac_pct': 100 * obs_dist / N_ALL,
        'exp_frac_pct': 100 * exp_dist / N_ALL,
    })

    summary = dict(name=name, N_PB=N_PB, N_ALL=N_ALL, N_EXPR=N_EXPR,
                   expr_rate=N_EXPR / N_ALL, p=p,
                   obs_multi=obs_dist[2:].sum(), exp_multi=exp_dist[2:].sum())
    return per_pair, count_dist, summary

# ── Run both universes ───────────────────────────────────────────────────────
results = {}
for name, engaged in [('ENGAGED', True), ('ALL', False)]:
    pp, cd, summ = run_universe(name, engaged)
    results[name] = (pp, cd, summ)
    pp.to_csv(HERE / f'coexpr_enrichment_results_{name}.csv', index=False)
    cd.to_csv(HERE / f'coexpr_count_distribution_{name}.csv', index=False)

    print(f'\n{"="*72}\nUNIVERSE: {name}')
    print(f'  pseudobulks {summ["N_PB"]}   neurons {summ["N_ALL"]:,}   '
          f'express >=1 DRD {summ["N_EXPR"]:,} ({summ["expr_rate"]*100:.1f}%)')
    print('  marginal prevalence (all neurons): '
          + '  '.join(f'{r} {summ["p"][r]*100:.2f}%' for r in RECS))
    print('\n  Per-pair enrichment (sorted by observed/expected):')
    with pd.option_context('display.width', 170, 'display.max_columns', None):
        print(pp[['pair', 'obs_cells', 'obs_frac_pct', 'exp_frac_pct',
                  'obs_over_exp', 'log2_enrich', 'OR_pooled',
                  'OR_mantel_haenszel', 'p_CMH', 'n_pbs_with_pair']]
              .to_string(index=False, float_format=lambda x: f'{x:.4g}'))
    print('\n  Receptor-count distribution:')
    with pd.option_context('display.width', 170):
        print(cd[['n_receptors', 'observed', 'expected_indep', 'mc_lo_2.5',
                  'mc_hi_97.5', 'obs_frac_pct', 'exp_frac_pct']]
              .to_string(index=False, float_format=lambda x: f'{x:.4g}'))
    om, em = summ['obs_multi'], summ['exp_multi']
    print(f'\n  Cells expressing >=2 DRDs: observed {om:,.0f} vs null {em:,.0f}'
          f'  ->  {om/em:.2f}x above chance')

# ── Side-by-side comparison table ────────────────────────────────────────────
ppE = results['ENGAGED'][0].set_index('pair')
ppA = results['ALL'][0].set_index('pair')
cmp = pd.DataFrame({
    'obs_over_exp_ENGAGED': ppE['obs_over_exp'],
    'obs_over_exp_ALL': ppA['obs_over_exp'],
    'OR_MH_ENGAGED': ppE['OR_mantel_haenszel'],
    'OR_MH_ALL': ppA['OR_mantel_haenszel'],
}).sort_values('obs_over_exp_ALL', ascending=False)
cmp.to_csv(HERE / 'coexpr_enrichment_compare.csv')
print(f'\n{"="*72}\nSIDE-BY-SIDE (pooled observed/expected and Mantel-Haenszel OR):')
print(cmp.to_string(float_format=lambda x: f'{x:.3f}'))

# ── Figure: 4 panels (forest + count dist, for each universe) ────────────────
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

fig, axes = plt.subplots(2, 2, figsize=(10, 8))

for row, name in enumerate(['ENGAGED', 'ALL']):
    pp, cd, summ = results[name]
    axL, axR = axes[row]

    r2 = pp.sort_values('log2_enrich')
    y = np.arange(len(r2))
    axL.axvline(0, color='0.6', lw=0.8, zorder=1)
    axL.scatter(np.log2(r2['OR_pooled']), y - 0.12, s=22, color='#888888',
                label='Pooled OR', zorder=3)
    axL.scatter(np.log2(r2['OR_mantel_haenszel']), y + 0.12, s=22,
                color='#2E75B6', label='Mantel-Haenszel OR', zorder=3)
    axL.set_yticks(y)
    axL.set_yticklabels([s.replace('DRD', 'D') for s in r2['pair']])
    axL.set_xlabel('log2 odds ratio  (>0 = co-expressed above chance)')
    axL.set_title(f'{name}: pair co-expression enrichment\n'
                  f'({summ["N_ALL"]:,} neurons, '
                  f'{summ["expr_rate"]*100:.0f}% express >=1 DRD)')
    if row == 0:
        axL.legend(fontsize=7, loc='lower right')
    for spine in ('top', 'right'):
        axL.spines[spine].set_visible(False)

    x = cd['n_receptors'].values
    w = 0.38
    N_ALL = summ['N_ALL']
    axR.bar(x - w/2, cd['obs_frac_pct'], width=w, color='#444444',
            label='Observed', zorder=3)
    axR.bar(x + w/2, cd['exp_frac_pct'], width=w, color='#BBBBBB',
            label='Independence null', zorder=3)
    axR.errorbar(x + w/2, 100 * (cd['mc_lo_2.5'] + cd['mc_hi_97.5']) / 2 / N_ALL,
                 yerr=100 * (cd['mc_hi_97.5'] - cd['mc_lo_2.5']) / 2 / N_ALL,
                 fmt='none', ecolor='0.4', capsize=2, lw=0.8, zorder=4)
    axR.set_yscale('log')
    axR.set_xlabel('# DRD subtypes expressed per neuron')
    axR.set_ylabel('% of neurons (log scale)')
    axR.set_title(f'{name}: receptor-count distribution')
    if row == 0:
        axR.legend(fontsize=7)
    for spine in ('top', 'right'):
        axR.spines[spine].set_visible(False)

fig.tight_layout()
fig.savefig(HERE / 'coexpr_enrichment.png', dpi=200)
fig.savefig(HERE / 'coexpr_enrichment.svg')
print(f'\nSaved: {HERE / "coexpr_enrichment.png"}')
