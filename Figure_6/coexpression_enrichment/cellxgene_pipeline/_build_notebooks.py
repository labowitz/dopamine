#!/usr/bin/env python3
"""Generate the four pipeline notebooks from inline source.

This file is the source of truth for the notebooks. To regenerate after
editing:
    python _build_notebooks.py

Each notebook is a list of (cell_type, source) tuples. cell_type is
either 'md' (markdown) or 'py' (code). source is a list of lines OR a
single string (which we split on newlines).
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

def make_notebook(cells):
    nb_cells = []
    for kind, src in cells:
        if isinstance(src, str):
            lines = src.splitlines(keepends=True)
        else:
            lines = src
        if kind == 'md':
            nb_cells.append({
                'cell_type': 'markdown',
                'metadata': {},
                'source': lines,
            })
        else:
            nb_cells.append({
                'cell_type': 'code',
                'execution_count': None,
                'metadata': {},
                'outputs': [],
                'source': lines,
            })
    nb = {
        'cells': nb_cells,
        'metadata': {
            'kernelspec': {
                'display_name': 'Python 3',
                'language': 'python',
                'name': 'python3',
            },
            'language_info': {'name': 'python'},
        },
        'nbformat': 4,
        'nbformat_minor': 5,
    }
    return nb

# ── 01_discover_datasets.ipynb ───────────────────────────────────────────────
NB_01 = [
    ('md', """# 01 — Discover brain neuron datasets in CellxGene Census

Lists every dataset in the current Census that contains human brain
neurons we'd want to extract. Saves a manifest CSV that drives the rest
of the pipeline.

**Inputs:**  Census connection only.
**Output:** `manifest_datasets.csv` (dataset_id, source, n_neuronal_cells,
                                     tissues, assay) in this folder.
**Runtime:** 1–3 minutes (metadata-only query).
"""),
    ('py', """from pathlib import Path
import sys
import pandas as pd

HERE = Path('.').resolve()
sys.path.insert(0, str(HERE))
from _genes import NEURON_PAT

import cellxgene_census as cxg

CENSUS_VERSION = '2025-01-30'   # bump if you want a specific release tag
OUT = HERE / 'manifest_datasets.csv'
"""),
    ('py', """# Pull obs metadata (no expression yet) for human brain primary data.
# We restrict to a few columns to keep this query small and fast.
with cxg.open_soma(census_version=CENSUS_VERSION) as census:
    obs = (census['census_data']['homo_sapiens']
           .obs.read(
               value_filter="tissue_general == 'brain' and is_primary_data == True",
               column_names=['dataset_id', 'cell_type', 'tissue',
                             'assay', 'donor_id'],
           )
           .concat()
           .to_pandas())

print(f'Pulled {len(obs):,} brain cell metadata rows.')
obs.head()
"""),
    ('py', """# Apply the same neuron classifier we use elsewhere.
ct = obs['cell_type'].astype(str).str.strip().str.lower()
is_neuron = (ct.str.contains(NEURON_PAT, regex=True, na=False)
             | ct.str.contains(r'^l[0-9]', regex=True, na=False))
neurons = obs[is_neuron].copy()
print(f'Neurons: {len(neurons):,} cells ({100*len(neurons)/len(obs):.1f}% of brain cells)')
"""),
    ('py', """# Per-dataset summary.
agg = (neurons.groupby('dataset_id')
       .agg(n_neurons=('cell_type', 'size'),
            n_donors=('donor_id', 'nunique'),
            n_tissues=('tissue', 'nunique'),
            tissues=('tissue', lambda s: ', '.join(sorted(s.unique())[:6])),
            assay=('assay', lambda s: ', '.join(sorted(s.unique())[:3])))
       .sort_values('n_neurons', ascending=False)
       .reset_index())

# Drop any dataset with too few neurons to bother with (tune as you like).
MIN_NEURONS = 1000
agg_keep = agg[agg['n_neurons'] >= MIN_NEURONS].copy()

# Rough time estimate: ~1 min per 200k cells (very approximate).
agg_keep['est_minutes'] = (agg_keep['n_neurons'] / 200_000).clip(lower=0.5).round(1)

print(f'Keeping {len(agg_keep)} datasets (>= {MIN_NEURONS} neurons each)')
print(f'Total neurons across kept datasets: {agg_keep["n_neurons"].sum():,}')
print(f'Total estimated runtime if serial: {agg_keep["est_minutes"].sum():.0f} min')
agg_keep.head(15)
"""),
    ('py', """# Save manifest.
agg_keep.to_csv(OUT, index=False)
print(f'Wrote {OUT}')
agg_keep
"""),
]

# ── 03_extract_all.ipynb ─────────────────────────────────────────────────────
NB_03 = [
    ('md', """# 03 — Extract one chunk of datasets

**Workflow.** Open this notebook in N separate Jupyter sessions, each
running on its own SLURM allocation. In each session, set `CHUNK_INDEX`
to a different value (0, 1, 2, ...) and the same `N_CHUNKS` (the total
number of sessions you're launching). The manifest is partitioned
round-robin across chunks, so each session pulls a disjoint subset of
datasets. All sessions write to the same shared `extracted/` directory.

**Why chunked-by-session instead of process pool.** ProcessPool inside a
single Jupyter kernel is fragile on HPC — kernel death takes everything
down, and S3 contention from many workers in one allocation can
throttle. Independent SLURM jobs are isolated, easy to monitor, and
restartable.

**Output:** one parquet per dataset under `extracted/`. Idempotent:
re-running a chunk skips datasets already done.

**Recommended:** 2–6 sessions. More than that and you'll thrash S3.
"""),
    ('py', """from pathlib import Path
import sys, time, subprocess
import pandas as pd

HERE = Path('.').resolve()
SCRIPT = HERE / '02_extract_one_dataset.py'
OUT_DIR = HERE / 'extracted'
LOG_DIR = HERE / 'logs'
OUT_DIR.mkdir(exist_ok=True)
LOG_DIR.mkdir(exist_ok=True)

manifest = pd.read_csv(HERE / 'manifest_datasets.csv')
print(f'{len(manifest)} datasets in manifest')
print(f'Already extracted: {len(list(OUT_DIR.glob("*.parquet")))}')
"""),
    ('md', """## Set these per session

In session 0: `CHUNK_INDEX = 0, N_CHUNKS = 4`
In session 1: `CHUNK_INDEX = 1, N_CHUNKS = 4`
In session 2: `CHUNK_INDEX = 2, N_CHUNKS = 4`
In session 3: `CHUNK_INDEX = 3, N_CHUNKS = 4`

(Same `N_CHUNKS` in every session; only `CHUNK_INDEX` differs.)
"""),
    ('py', """CHUNK_INDEX    = 0       # 0..N_CHUNKS-1 — UNIQUE PER SESSION
N_CHUNKS       = 4       # total number of parallel sessions you're running
CENSUS_VERSION = '2025-01-30'
OVERWRITE      = False   # True to force re-extraction
"""),
    ('py', """# Partition manifest round-robin so chunks are roughly balanced by cell
# count (since manifest is sorted by n_neurons descending, round-robin
# distributes the big datasets across chunks).
my_datasets = manifest.iloc[CHUNK_INDEX::N_CHUNKS].copy()
print(f'This session (chunk {CHUNK_INDEX}/{N_CHUNKS}) will extract '
      f'{len(my_datasets)} datasets, totaling {my_datasets["n_neurons"].sum():,} neurons')
my_datasets[['dataset_id', 'n_neurons', 'est_minutes']]
"""),
    ('py', """# Run serially through this chunk's datasets. Per-dataset stdout/stderr
# is written to logs/<dataset_id>.log so you can `tail -f` from another
# terminal if you want live progress.
results = []
t_global = time.time()
for i, row in enumerate(my_datasets.itertuples(index=False), 1):
    ds = row.dataset_id
    log_path = LOG_DIR / f'chunk{CHUNK_INDEX}__{ds}.log'
    cmd = [sys.executable, str(SCRIPT),
           '--dataset-id', ds,
           '--output-dir', str(OUT_DIR),
           '--census-version', CENSUS_VERSION]
    if OVERWRITE:
        cmd.append('--overwrite')
    t0 = time.time()
    with open(log_path, 'w') as f:
        proc = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, text=True)
    dt = time.time() - t0
    flag = 'OK' if proc.returncode == 0 else 'FAIL'
    print(f'[{i}/{len(my_datasets)}] {flag}  {ds}  ({dt:.1f}s)  log: {log_path.name}')
    results.append(dict(chunk=CHUNK_INDEX, dataset_id=ds,
                        returncode=proc.returncode, seconds=dt,
                        log=str(log_path)))

print(f'\\nChunk {CHUNK_INDEX} done in {(time.time()-t_global)/60:.1f} min')
res_df = pd.DataFrame(results)
res_df.to_csv(HERE / f'extraction_log_chunk{CHUNK_INDEX}.csv', index=False)
res_df
"""),
    ('py', """# Any failures in this chunk? Inspect their logs.
fails = res_df[res_df['returncode'] != 0]
if len(fails):
    print(f'{len(fails)} failures in chunk {CHUNK_INDEX}:')
    for _, r in fails.iterrows():
        print('-'*60)
        print(r['dataset_id'])
        print(open(r['log']).read()[-800:])
else:
    print(f'Chunk {CHUNK_INDEX}: no failures. Wait for other chunks, then run nb 04.')
"""),
]

# ── 04_merge_and_qc.ipynb ────────────────────────────────────────────────────
NB_04 = [
    ('md', """# 04 — Merge per-dataset parquets and run QC

Concatenates everything under `extracted/`, validates cell counts and
gene-detection rates per dataset, runs the positive-control check
(ADORA2A + DRD2 co-detection in striatum), and writes the merged
`per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet` that the analysis notebook
consumes.
"""),
    ('py', """from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path('.').resolve()
sys.path.insert(0, str(HERE))
from _genes import GENES, DRD, ADCY, ADORA, PDE4, GPROT, POSITIVE_CONTROL

EXTRACTED = HERE / 'extracted'
OUT_MERGED = HERE / 'per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet'

files = sorted(EXTRACTED.glob('*.parquet'))
print(f'Merging {len(files)} per-dataset parquets')
"""),
    ('py', """# Concatenate (streaming-friendly: load each, append, drop ref).
parts = []
for fp in files:
    try:
        parts.append(pd.read_parquet(fp))
    except Exception as e:
        print(f'  failed to read {fp.name}: {e}')

cells = pd.concat(parts, ignore_index=True)
del parts
print(f'Total cells merged: {len(cells):,}')
print(f'Unique pseudobulks (pb_id): {cells["pb_id"].nunique():,}')
print(f'Unique datasets:           {cells["dataset_id"].nunique()}')
cells.head()
"""),
    ('py', """# Per-dataset sanity check.
per_dataset = (cells.groupby('dataset_id')
               .agg(n_cells=('cell_id', 'size'),
                    n_pbs=('pb_id', 'nunique'),
                    median_lib=('total_umi', 'median'),
                    p_DRD2=('DRD2', lambda x: 100*(x>0).mean()),
                    p_DRD1=('DRD1', lambda x: 100*(x>0).mean()),
                    p_ADORA2A=('ADORA2A', lambda x: 100*(x>0).mean()))
               .reset_index()
               .sort_values('n_cells', ascending=False))
per_dataset.head(20)
"""),
    ('py', """# Per-gene detection rates (overall).
gene_qc = pd.DataFrame({
    'gene': GENES,
    'frac_detected_pct': [100*(cells[g] > 0).mean() for g in GENES],
    'median_umi_if_detected': [
        cells.loc[cells[g] > 0, g].median() if (cells[g] > 0).any() else 0
        for g in GENES
    ],
}).sort_values('frac_detected_pct', ascending=False)
print('Per-gene detection rates:')
gene_qc
"""),
    ('py', """# Positive control: ADORA2A + DRD2 co-detection in striatum (indirect MSNs).
gA, gB, tissue_key = POSITIVE_CONTROL
striatal = cells[cells['tissue'].str.contains(tissue_key, case=False, na=False)
                 | cells['cell_type'].str.contains('medium spiny', case=False, na=False)]
print(f'Striatal-like cells: {len(striatal):,}')

a_pos = striatal[gA] > 0
b_pos = striatal[gB] > 0
both  = a_pos & b_pos
print(f'  {gA}+: {a_pos.sum():,} ({100*a_pos.mean():.1f}%)')
print(f'  {gB}+: {b_pos.sum():,} ({100*b_pos.mean():.1f}%)')
print(f'  both:  {both.sum():,} ({100*both.mean():.2f}%)')
exp = a_pos.mean() * b_pos.mean()
print(f'  expected under independence: {100*exp:.2f}%')
if exp > 0:
    print(f'  obs/exp: {(both.mean()/exp):.2f}  '
          '(literature says ADORA2A and DRD2 co-express in indirect-pathway MSNs)')
"""),
    ('py', """# Save merged parquet.
cells.to_parquet(OUT_MERGED, compression='snappy', index=False)
print(f'Wrote {OUT_MERGED}  ({OUT_MERGED.stat().st_size / 1e6:.1f} MB)')
"""),
]

# ── 05_analysis_coexpression.ipynb ───────────────────────────────────────────
NB_05 = [
    ('md', """# 05 — Library-size-adjusted co-expression analysis

Two upgrades on top of the existing pattern-CSV analysis:

1. **Detection-threshold sensitivity** — repeat the per-pseudobulk
   co-expression test at UMI ≥ 1, ≥ 2, ≥ 3. Real biology should be
   robust to threshold; ambient-RNA / dropout artifacts should not.

2. **Library-size-adjusted logistic regression** — for each pseudobulk,
   `logit P(geneB ≥ T) = β₀ + β₁·I(geneA ≥ T) + β₂·log10(total_umi)`.
   β₁ is the dropout-corrected log-odds-ratio.

Compare β₁ to the naive (no covariate) log-OR to see how much each
pseudobulk's co-expression signal was depth-driven.
"""),
    ('py', """from pathlib import Path
import sys
import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib.pyplot as plt

HERE = Path('.').resolve()
sys.path.insert(0, str(HERE))
from _genes import DRD, ADCY, ADORA, PDE4, GPROT, GENE_GROUP

cells = pd.read_parquet(HERE / 'per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet')
cells['log10_lib'] = np.log10(cells['total_umi'].clip(lower=1))
print(f'{len(cells):,} cells, {cells["pb_id"].nunique()} pseudobulks')
"""),
    ('py', """def per_pb_logistic(cells, gene_a, gene_b, threshold=1,
                    min_cells=200, min_pos=5):
    \"\"\"Fit logit P(B>=T) ~ I(A>=T) + log10(total_umi), per pseudobulk.
       Returns DataFrame with naive vs adjusted log-OR + BH q.\"\"\"
    A = (cells[gene_a] >= threshold).astype(int).values
    B = (cells[gene_b] >= threshold).astype(int).values
    L = cells['log10_lib'].values
    pb = cells['pb_id'].values

    rows = []
    pb_unique, inv = np.unique(pb, return_inverse=True)
    for k, p in enumerate(pb_unique):
        mask = inv == k
        n = int(mask.sum())
        if n < min_cells:
            continue
        a = A[mask]; b = B[mask]; l = L[mask]
        if a.sum() < min_pos or b.sum() < min_pos:
            continue
        # adjusted
        X = sm.add_constant(np.column_stack([a, l]))
        try:
            f = sm.Logit(b, X).fit(disp=False, maxiter=200)
            beta_adj = float(f.params[1]); se_adj = float(f.bse[1])
            p_adj = float(f.pvalues[1]);   beta_lib = float(f.params[2])
        except Exception:
            beta_adj = se_adj = p_adj = beta_lib = np.nan
        # naive
        Xn = sm.add_constant(a.reshape(-1, 1))
        try:
            fn = sm.Logit(b, Xn).fit(disp=False, maxiter=200)
            beta_naive = float(fn.params[1]); p_naive = float(fn.pvalues[1])
        except Exception:
            beta_naive = p_naive = np.nan
        rows.append(dict(
            pb_id=p, n_cells=n,
            n_A_pos=int(a.sum()), n_B_pos=int(b.sum()),
            n_both=int(((a + b) == 2).sum()),
            beta_naive=beta_naive, p_naive=p_naive,
            beta_adjusted=beta_adj, beta_adjusted_SE=se_adj,
            p_adjusted=p_adj, beta_log_lib=beta_lib,
        ))
    res = pd.DataFrame(rows)
    if len(res):
        res = res.sort_values('p_adjusted').reset_index(drop=True)
        m = len(res); rank = np.arange(1, m+1)
        q = (res['p_adjusted'].values * m / rank)
        res['q_BH'] = np.clip(np.minimum.accumulate(q[::-1])[::-1], 0, 1)
    return res
"""),
    ('py', """# Headline pair: DRD1 + DRD2.
results_by_threshold = {}
for T in [1, 2, 3]:
    print(f'\\n--- DRD1 + DRD2 at UMI >= {T} ---')
    r = per_pb_logistic(cells, 'DRD1', 'DRD2', threshold=T)
    results_by_threshold[T] = r
    sig = r[r['q_BH'] < 0.05]
    print(f'  pseudobulks tested: {len(r)}')
    print(f'  significant (q<0.05): {len(sig)}')
    print(f'  median naive  beta: {sig["beta_naive"].median():.3f}')
    print(f'  median adjusted beta: {sig["beta_adjusted"].median():.3f}')

# Save the UMI>=1 table.
results_by_threshold[1].to_csv(HERE / 'logistic_DRD1_DRD2_UMI1.csv', index=False)
"""),
    ('py', """# Compare naive vs adjusted: which pseudobulks have signal collapse?
r = results_by_threshold[1]
fig, ax = plt.subplots(figsize=(6, 6))
ax.scatter(r['beta_naive'], r['beta_adjusted'], s=14, alpha=0.6,
           edgecolor='black', linewidth=0.3)
lim = (-2, max(r['beta_naive'].max(), r['beta_adjusted'].max()) + 0.2)
ax.plot(lim, lim, 'k--', lw=0.7, alpha=0.5)
ax.axhline(0, color='0.7', lw=0.5); ax.axvline(0, color='0.7', lw=0.5)
ax.set_xlabel('beta_DRD1 (naive)')
ax.set_ylabel('beta_DRD1 (library-size adjusted)')
ax.set_title('Naive vs adjusted log-odds-ratio per pseudobulk\\n'
             '(points below the y=x line: signal weakened by adjustment)')
fig.tight_layout()
fig.savefig(HERE / 'naive_vs_adjusted_DRD1_DRD2.png', dpi=200)
plt.show()
"""),
    ('py', """# Threshold sensitivity: track beta_adjusted across UMI thresholds for the
# top-enriched pseudobulks. If a pseudobulk's beta collapses as T increases,
# its co-expression was ambient-RNA / noise driven.
top = results_by_threshold[1].nlargest(10, 'beta_adjusted')['pb_id'].tolist()

beta_track = []
for pb_id in top:
    row = {'pb_id': pb_id}
    for T in [1, 2, 3]:
        rdf = results_by_threshold[T]
        match = rdf[rdf['pb_id'] == pb_id]
        if len(match):
            row[f'beta_T{T}'] = float(match['beta_adjusted'].iloc[0])
            row[f'n_both_T{T}'] = int(match['n_both'].iloc[0])
        else:
            row[f'beta_T{T}'] = np.nan
            row[f'n_both_T{T}'] = 0
    beta_track.append(row)
pd.DataFrame(beta_track)
"""),
    ('py', """# Run the same analysis for additional pairs of interest.
# Add or comment out pairs as needed.
PAIRS = [
    ('DRD1', 'DRD2'),
    ('DRD1', 'DRD5'),
    ('DRD2', 'ADORA2A'),     # known indirect-MSN co-expression (positive control)
    ('DRD1', 'ADCY5'),       # AC5 is the dominant striatal AC
    ('DRD2', 'ADCY5'),
    ('DRD1', 'GNAS'),
    ('DRD2', 'GNAI1'),
]

all_results = {}
for a, b in PAIRS:
    r = per_pb_logistic(cells, a, b, threshold=1)
    all_results[(a, b)] = r
    sig = r[r['q_BH'] < 0.05]
    print(f'{a:8s} x {b:8s}: {len(r)} pbs tested, {len(sig)} sig, '
          f'median adjusted beta among sig = {sig["beta_adjusted"].median():.3f}')
"""),
]

# ── Build all four ───────────────────────────────────────────────────────────
def main():
    for name, cells in [
        ('01_discover_datasets.ipynb', NB_01),
        ('03_extract_all.ipynb',       NB_03),
        ('04_merge_and_qc.ipynb',      NB_04),
        ('05_analysis_coexpression.ipynb', NB_05),
    ]:
        nb = make_notebook(cells)
        out = HERE / name
        out.write_text(json.dumps(nb, indent=1))
        print(f'Wrote {out}')

if __name__ == '__main__':
    main()
