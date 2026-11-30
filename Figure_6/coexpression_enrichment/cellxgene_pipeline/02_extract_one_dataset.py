#!/usr/bin/env python3
"""
Extract per-cell raw UMI counts for one CellxGene Census dataset.

Pulls 28 genes (see _genes.py) plus library-size and metadata columns,
restricted to neuronal cell types in human brain. Writes one parquet per
dataset to OUTPUT_DIR.

Designed to be called either from a notebook (e.g. via
concurrent.futures.ProcessPoolExecutor) or directly:

    python 02_extract_one_dataset.py \\
        --dataset-id 12345abcd-... \\
        --output-dir extracted/ \\
        --census-version 2025-01-30

Behavior on rerun: if the output parquet already exists and --overwrite is
not passed, the script skips the extraction. This is what makes the parallel
launch notebook safely restartable after a partial failure.
"""
import argparse
import sys
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from _genes import GENES, NEURON_PAT   # noqa: E402

def extract_one_dataset(dataset_id, output_dir, census_version='2025-01-30',
                        overwrite=False, log=print):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / f'{dataset_id}.parquet'
    if out_path.exists() and not overwrite:
        log(f'[skip] {dataset_id} already extracted at {out_path}')
        return out_path

    # Imported inside the function so worker processes only import these
    # when they actually do work. (cellxgene_census import is slow.)
    import cellxgene_census as cxg

    t0 = time.time()
    log(f'[start] dataset {dataset_id} (census={census_version})')

    with cxg.open_soma(census_version=census_version) as census:
        # Server-side filter: this dataset, human brain, primary data only.
        obs_filter = (
            f"dataset_id == '{dataset_id}' "
            "and tissue_general == 'brain' "
            "and is_primary_data == True"
        )

        # Pull the cell x gene slice for our 28 genes + the obs columns we
        # need to (a) reconstruct pb_id and (b) run library-size adjustment.
        adata = cxg.get_anndata(
            census,
            organism='Homo sapiens',
            obs_value_filter=obs_filter,
            var_value_filter=f"feature_name in {GENES!r}",
            column_names={
                'obs': ['cell_type', 'tissue', 'tissue_general',
                        'tissue_ontology_term_id', 'assay', 'dataset_id',
                        'donor_id', 'suspension_type',
                        'raw_sum', 'nnz'],
            },
        )

    n_cells_pre = adata.n_obs
    log(f'  pulled {n_cells_pre:,} cells x {adata.n_vars} genes')

    # Client-side neuron filter (the regex matches our pseudobulk universe).
    ct_lower = adata.obs['cell_type'].astype(str).str.strip().str.lower()
    is_neuron = (ct_lower.str.contains(NEURON_PAT, regex=True, na=False)
                 | ct_lower.str.contains(r'^l[0-9]', regex=True, na=False))
    adata = adata[is_neuron.values].copy()
    log(f'  after neuron filter: {adata.n_obs:,} cells')

    if adata.n_obs == 0:
        log(f'  no neurons in {dataset_id}; writing empty parquet for bookkeeping')
        empty_cols = (['cell_id', 'pb_id', 'cell_type', 'tissue',
                       'tissue_ontology_term_id', 'assay', 'dataset_id',
                       'donor_id', 'total_umi', 'n_genes_detected']
                      + [g for g in GENES])
        pd.DataFrame({c: [] for c in empty_cols}).to_parquet(out_path)
        return out_path

    # Map gene order from adata.var to the canonical GENES list (some genes
    # may be missing in some datasets; we fill those columns with zeros).
    name_to_idx = {n: i for i, n in enumerate(adata.var['feature_name'].astype(str))}
    missing = [g for g in GENES if g not in name_to_idx]
    if missing:
        log(f'  WARNING: missing in this dataset: {missing}')

    # Dense materialization is fine for 28 genes x ~1M cells (~few hundred MB).
    X = adata.X.toarray() if hasattr(adata.X, 'toarray') else np.asarray(adata.X)
    X = X.astype(np.int32, copy=False)

    gene_cols = {}
    for g in GENES:
        if g in name_to_idx:
            gene_cols[g] = X[:, name_to_idx[g]]
        else:
            gene_cols[g] = np.zeros(adata.n_obs, dtype=np.int32)

    # pb_id convention: "<cell_type>__tid=<tissue_ontology_term_id>"
    # This matches the convention in gpcr_patterns_pseudobulk_FULL.csv so the
    # downstream merge can join cleanly.
    def clean(s):
        return re.sub(r'\s+', ' ', str(s).strip())
    pb_id = (adata.obs['cell_type'].astype(str).map(clean)
             + '__tid=' + adata.obs['tissue_ontology_term_id'].astype(str))

    df = pd.DataFrame({
        'cell_id':                  adata.obs.index.astype(str).values,
        'pb_id':                    pb_id.values,
        'cell_type':                adata.obs['cell_type'].astype(str).map(clean).values,
        'tissue':                   adata.obs['tissue'].astype(str).values,
        'tissue_ontology_term_id':  adata.obs['tissue_ontology_term_id'].astype(str).values,
        'assay':                    adata.obs['assay'].astype(str).values,
        'dataset_id':               adata.obs['dataset_id'].astype(str).values,
        'donor_id':                 adata.obs['donor_id'].astype(str).values,
        'total_umi':                adata.obs['raw_sum'].astype(np.float64).values,
        'n_genes_detected':         adata.obs['nnz'].astype(np.int32).values,
        **gene_cols,
    })
    df.to_parquet(out_path, compression='snappy', index=False)
    log(f'[done] {dataset_id}: {len(df):,} cells -> {out_path} '
        f'({time.time()-t0:.1f}s)')
    return out_path

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dataset-id', required=True,
                    help='CellxGene Census dataset_id to extract.')
    ap.add_argument('--output-dir', required=True,
                    help='Directory to write {dataset_id}.parquet into.')
    ap.add_argument('--census-version', default='2025-01-30',
                    help='Census release tag (default: stable).')
    ap.add_argument('--overwrite', action='store_true',
                    help='Re-extract even if output parquet exists.')
    args = ap.parse_args()

    extract_one_dataset(args.dataset_id, args.output_dir,
                        census_version=args.census_version,
                        overwrite=args.overwrite)

if __name__ == '__main__':
    main()
