# CellxGene per-cell re-extraction pipeline

Pulls raw per-cell UMI counts for 28 genes (5 DRDs, 10 ADCYs, 4 ADORAs,
4 PDE4s, 5 G-protein α subunits) across every human brain neuron in the
CellxGene Census, so the co-expression analysis can move from binary
"any UMI detected" patterns to threshold-controlled, library-size-adjusted
logistic regression.

## Designed for

Caltech HPC, multi-job parallelism. Open N separate Jupyter sessions in
N separate SLURM allocations, set `CHUNK_INDEX = 0, 1, 2, ...` and the
same `N_CHUNKS = N` in each, and they auto-partition the manifest.
All sessions write to a shared `extracted/` directory. The pipeline is
idempotent — re-running a chunk skips datasets already finished, so a
killed allocation is harmless.

The same parallelism is also available as a one-shot SLURM job array
via `submit_array.sh` if you'd rather fire-and-forget.

## Workflow

```
01_discover_datasets.ipynb         # ~2 min     metadata-only Census query
        │
        │  manifest_datasets.csv
        ▼
03_extract_all.ipynb (×N sessions) # parallel SLURM allocations
        │                          # set CHUNK_INDEX=0..N-1, same N_CHUNKS
        │  extracted/<dataset_id>.parquet  (one per dataset, shared dir)
        ▼
04_merge_and_qc.ipynb              # ~5 min     concat + QC + positive control
        │
        │  per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet
        ▼
05_analysis_coexpression.ipynb     # interactive — logistic regression, plots
```

### Two ways to run the extraction stage

**Multi-notebook (recommended for interactive monitoring):**

1. Run notebook 01 once on a small allocation to build the manifest.
2. Decide N (number of parallel sessions). 4 is a good default; max
   useful is ~6 before S3 contention bites.
3. `srun --pty ... jupyter notebook` or `salloc ...` N separate times.
   In each session, open nb 03 and set `CHUNK_INDEX` to a unique value
   (0, 1, 2, ...) and `N_CHUNKS = N`.
4. Run all cells. Each session extracts its chunk's datasets serially.

**SLURM job array (fire-and-forget):**

1. Run notebook 01 once to build the manifest.
2. Edit `submit_array.sh`: fill in `--partition`, `--account`, and the
   env-activation TODO line.
3. `sbatch --array=1-N%6 submit_array.sh` where N = number of datasets,
   %6 caps concurrent tasks.
4. When all tasks finish, run notebook 04.

## Files

| File | Role |
|---|---|
| `_genes.py` | Shared gene list and neuron classifier. Single source of truth. |
| `02_extract_one_dataset.py` | Standalone script. One dataset → one parquet. Called by notebook 03 in parallel. Idempotent (skips if output exists). |
| `_build_notebooks.py` | Generator. Notebook source-of-truth lives here as Python. Rerun if you edit notebook cells. |
| `01_*` `03_*` `04_*` `05_*` `.ipynb` | The four interactive notebooks. |

## Requirements (install on HPC before running)

```
pip install cellxgene-census pandas numpy scipy statsmodels matplotlib pyarrow
```

`cellxgene-census` pulls in `tiledbsoma` and `anndata` automatically.

## Tuning

- **CHUNK_INDEX / N_CHUNKS** in notebook 03: set per session, see above.
- **MIN_NEURONS** in notebook 01: skips datasets with too few neurons.
  Default 1000.
- **CENSUS_VERSION**: defaults to `'stable'`. Bump to a specific tag
  (e.g. `'2024-07-01'`) for reproducibility once you've decided on a
  release.
- **Allocation per session**: 2 cores × 8 GB is enough per chunk
  (each session runs one extraction at a time, serially). The merge
  notebook (04) wants more — 4 cores × 8 GB.

## Sanity check (positive control)

Notebook 04 runs an ADORA2A + DRD2 co-detection check in striatum.
Indirect-pathway MSNs are well-known to co-express both (D2 + adenosine
A2A); if the extraction reproduces that, the pipeline is trustworthy.
If obs/exp comes back near 1.0 in striatum at UMI ≥ 1, suspect either
a tissue-mapping issue or a too-loose detection threshold.

## What the analysis answers

For each (gene_a, gene_b) pair and each pseudobulk:
- naïve log-odds-ratio: P(B|A) at UMI ≥ T, no library-size covariate
- adjusted log-odds-ratio: same but with `+ log10(total_umi)` covariate.
  Difference = how much the pseudobulk's co-expression signal was
  driven by sequencing depth.
- BH-corrected q-values across pseudobulks.
- Threshold sensitivity at T = 1, 2, 3 UMI: pseudobulks where the
  adjusted β collapses as T tightens are ambient-RNA / dropout
  artifacts.

The headline pairs in notebook 05 are DRD1+DRD2 (Figure 1 question),
DRD1+DRD5 (the one MH-OR pair that held up), DRD2+ADORA2A (positive
control), DRD1/DRD2 × ADCY5 (striatal AC), DRD1+GNAS, DRD2+GNAI1. Add
or remove pairs in the PAIRS list at the bottom of nb 05.

## Restartability

The extraction script (nb 03's worker) skips datasets that already have
an output parquet. If a job is killed by the scheduler or you lose your
session, just re-run the cell in notebook 03 and it will only re-do
what failed.
