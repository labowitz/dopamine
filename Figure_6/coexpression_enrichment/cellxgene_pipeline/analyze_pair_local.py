#!/usr/bin/env python3
"""
Local replacement for nb 05's logistic-regression analysis, using a
robust solver (sklearn LBFGS + weak L2) instead of statsmodels.Logit
(which fails to converge on rare-events scRNA data with quasi-separation).

Memory-aware: loads only the columns needed for the pair under test,
casts string metadata to category, so the 14.6M-cell parquet fits
comfortably in <2 GB RAM.

CLI:
    python analyze_pair_local.py --gene-a DRD1 --gene-b DRD2 [--thresholds 1 2 3]

Output (per gene pair):
    results_<A>_<B>_UMI<T>.csv     per-pseudobulk naive vs adjusted log-OR + BH q
"""
import argparse
import re
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from sklearn.linear_model import LogisticRegression
from scipy.stats import fisher_exact

warnings.filterwarnings('ignore')

HERE = Path(__file__).resolve().parent
# Resolve the per-cell parquet relative to the deposit root (.project_root sentinel).
_PARQUET = next((_r / "per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet"
                for _r in [HERE, *HERE.parents] if (_r / ".project_root").exists()),
               HERE / "per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet")
_DEFAULT_PARQUETS = [
    _PARQUET,
    _PARQUET,
    HERE / 'per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet',
]
PARQUET = next((p for p in _DEFAULT_PARQUETS if p.exists()), _DEFAULT_PARQUETS[0])

NEURON_PAT = (r'neuron|interneuron|gabaergic|glutamatergic|pyramidal|medium spiny|'
              r'granule cell|purkinje|stellate|unipolar brush|brush cell|'
              r'cajal-retzius|chandelier|dopaminergic|noradrenergic|'
              r'intratelencephalic|extratelencephalic|corticothalamic|near-projecting')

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

def load_lean(gene_a, gene_b):
    # NOTE: dataset_id intentionally omitted — adding it spikes peak memory
    # past the sandbox limit on to_pandas() before category conversion.
    cols = ['pb_id', 'cell_type', 'tissue', 'total_umi', gene_a, gene_b]
    print(f'Loading {PARQUET.name} (columns: {cols}) ...', flush=True)
    table = pq.read_table(str(PARQUET), columns=cols)
    df = table.to_pandas()
    for c in ('pb_id', 'cell_type', 'tissue'):
        df[c] = df[c].astype('category')
    df['log10_lib'] = np.log10(df['total_umi'].clip(lower=1))
    print(f'  loaded {len(df):,} cells, '
          f'~{df.memory_usage(deep=False).sum()/1e9:.2f} GB (shallow)', flush=True)
    return df

def per_pb_logistic(df, gene_a, gene_b, threshold=1,
                    min_cells=200, min_pos=5):
    """Per-pseudobulk: fit logit P(B>=T) ~ I(A>=T) + log10(total_umi)
       using sklearn LBFGS with weak L2 (C=10, ~no bias).
       Avoids reordering the DataFrame: works directly on numpy views
       indexed by an argsort of pb codes."""
    # Pull numpy arrays — avoid pandas iteration overhead entirely.
    A_full = (df[gene_a].to_numpy() >= threshold).astype(np.int8)
    B_full = (df[gene_b].to_numpy() >= threshold).astype(np.int8)
    L_full = df['log10_lib'].to_numpy(dtype=np.float64)
    pb_codes = df['pb_id'].cat.codes.to_numpy()
    pb_categories = df['pb_id'].cat.categories.to_list()
    ct_codes = df['cell_type'].cat.codes.to_numpy()
    ct_categories = df['cell_type'].cat.categories.to_list()
    ti_codes = df['tissue'].cat.codes.to_numpy()
    ti_categories = df['tissue'].cat.categories.to_list()

    # Sort by pb_codes once → contiguous slices per pb_id.
    order = np.argsort(pb_codes, kind='stable')
    A = A_full[order]; B = B_full[order]; L = L_full[order]
    pbs_sorted = pb_codes[order]
    cts_sorted = ct_codes[order]
    tis_sorted = ti_codes[order]
    # Boundaries between distinct pb_codes.
    boundaries = np.concatenate([
        [0],
        np.flatnonzero(np.diff(pbs_sorted)) + 1,
        [len(pbs_sorted)],
    ])
    rows = []
    n_total_pbs = len(boundaries) - 1
    for bi in range(n_total_pbs):
        i0, i1 = int(boundaries[bi]), int(boundaries[bi+1])
        k = int(pbs_sorted[i0])
        n = i1 - i0
        if n < min_cells:
            continue
        a = A[i0:i1]; b = B[i0:i1]; l = L[i0:i1]
        a_pos = int(a.sum()); b_pos = int(b.sum())
        if a_pos < min_pos or b_pos < min_pos:
            continue
        # Skip if quasi-separation guarantees nonsense (everyone or no one).
        if a_pos == n or b_pos == n:
            continue
        n_both = int(((a + b) == 2).sum())

        # Adjusted (sklearn LBFGS, weak L2)
        X = np.column_stack([a.astype(np.float64), l])
        try:
            lr = LogisticRegression(C=10.0, max_iter=500, solver='lbfgs')
            lr.fit(X, b)
            beta_adj = float(lr.coef_[0, 0])
            beta_lib = float(lr.coef_[0, 1])
        except Exception:
            beta_adj = beta_lib = np.nan

        # Naive (no library-size covariate)
        try:
            lr_n = LogisticRegression(C=10.0, max_iter=500, solver='lbfgs')
            lr_n.fit(a.reshape(-1, 1).astype(np.float64), b)
            beta_naive = float(lr_n.coef_[0, 0])
        except Exception:
            beta_naive = np.nan

        # Fisher exact for the headline p-value (more reliable than Wald)
        i_only = a_pos - n_both
        j_only = b_pos - n_both
        neither = n - a_pos - b_pos + n_both
        try:
            _, p_fisher = fisher_exact(
                [[n_both, i_only], [j_only, neither]], alternative='two-sided')
        except Exception:
            p_fisher = np.nan

        # Observed/expected (within-pseudobulk independence)
        expected = (a_pos / n) * (b_pos / n) * n
        oe = n_both / expected if expected > 0 else np.nan

        pb_str = pb_categories[k]
        ct_str = ct_categories[int(cts_sorted[i0])]
        ti_str = ti_categories[int(tis_sorted[i0])]
        rows.append(dict(
            pb_id=pb_str,
            cell_type=ct_str,
            region=ti_str,
            cell_class=classify(ct_str),
            n_cells=n,
            n_A_pos=a_pos, n_B_pos=b_pos, n_both=n_both,
            obs_pct=100 * n_both / n,
            exp_pct=100 * expected / n,
            obs_over_exp=oe,
            log2_OE=np.log2(oe) if oe > 0 else np.nan,
            beta_naive=beta_naive,
            beta_adjusted=beta_adj,
            beta_log_lib=beta_lib,
            p_fisher=p_fisher,
        ))

    res = pd.DataFrame(rows)
    if len(res):
        res = res.sort_values('p_fisher').reset_index(drop=True)
        m = len(res)
        rank = np.arange(1, m + 1)
        q = (res['p_fisher'].values * m / rank)
        res['q_BH'] = np.clip(np.minimum.accumulate(q[::-1])[::-1], 0, 1)
    return res

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--gene-a', default='DRD1')
    ap.add_argument('--gene-b', default='DRD2')
    ap.add_argument('--thresholds', nargs='+', type=int, default=[1, 2, 3])
    ap.add_argument('--out-dir', default=str(HERE))
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = load_lean(args.gene_a, args.gene_b)

    for T in args.thresholds:
        print(f'\n=== {args.gene_a} + {args.gene_b}  at UMI >= {T} ===', flush=True)
        res = per_pb_logistic(df, args.gene_a, args.gene_b, threshold=T)
        out = out_dir / f'results_{args.gene_a}_{args.gene_b}_UMI{T}.csv'
        res.to_csv(out, index=False)
        sig = res[res['q_BH'] < 0.05] if len(res) else res
        print(f'  pseudobulks tested        : {len(res)}')
        print(f'  significant (q<0.05)      : {len(sig)}')
        if len(sig):
            print(f'  ...enriched   (log2 OE>0) : {(sig["log2_OE"]>0).sum()}')
            print(f'  ...depleted   (log2 OE<0) : {(sig["log2_OE"]<0).sum()}')
            print(f'  median naive  beta (sig)  : {sig["beta_naive"].median():+.3f}')
            print(f'  median adjusted beta (sig): {sig["beta_adjusted"].median():+.3f}')
            print(f'  median lib-size beta (sig): {sig["beta_log_lib"].median():+.3f}')
        print(f'  -> wrote {out}')

if __name__ == '__main__':
    main()
