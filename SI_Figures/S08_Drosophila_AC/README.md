# Drosophila AC / dopamine-receptor validation (Supplementary Fig. 9)

Cross-species check that the principle of the paper, opposing dopamine receptors
co-expressed in one cell with the response shaped by a cell-type-specific adenylyl
cyclase (AC) profile, also appears in *Drosophila*. Referenced in the Discussion and
shown as **Supplementary Fig. 9**.

## Raw data source
- **Fly Cell Atlas** (Li et al., *Science* 2022), adult **head**, 10x dataset.
- Local file: `../../../s_fca_biohub_head_10x.h5ad` (repo root; legacy AnnData h5ad).
  - `raw.X`: raw counts, 100,527 cells x 13,056 genes (CSC sparse).
  - `obs['n_counts']`: per-cell total counts (used for normalization).
  - `obs['annotation']` (+ `uns['annotation_categories']`): cell-type labels (82 types).
- Confirm the exact FCA download URL / release before deposit (file provided locally).

## Scripts (reproduce everything)
```
python extract_fly_AC_profiles.py   # h5ad  ->  CSV tables
python plot_fly_dotplot.py          # CSV   ->  figure
```
Requires: numpy, pandas, h5py, scipy, matplotlib. Figure uses Arial; the
metric-compatible Liberation Sans is substituted if Arial is unavailable.

## Method
- log-norm(gene, cell) = ln(1 + raw_count / n_counts * 1e4)   (normalize per cell to
  10,000 counts, then log1p; the standard scanpy "log-normalized" value).
- CPM(gene, cell) = raw_count / n_counts * 1e6.
- pct_det(gene, group) = 100 x fraction of cells with raw_count > 0.
- Co-expression group = Both / Dop1R1-only / Dop2R-only / Neither, by detection
  (count > 0) of the D1-like receptor Dop1R1 and the D2-like receptor Dop2R.
- co-exp % (panel title) = 100 x (#Both) / (#cells of that type).
- Adenylyl cyclases shown: rut, Ac78C, Ac3, Ac13E, Ac76E.

Validation: `extract_fly_AC_profiles.py` reproduces the committed `AC_profile_PAM.csv`
exactly (PAM rut: Both n=105 45.7% / 511.7 CPM; Dop2R-only n=93 46.2% / 721.7 CPM).

## Files
Canonical (this pass):
- `extract_fly_AC_profiles.py`, `plot_fly_dotplot.py` — code.
- `fly_AC_coexp_groups.csv` — figure data (cell type x co-expression group x AC:
  pct_det + mean_lognorm + group n + co-exp % + total n).
- `fly_AC_receptor_profiles_ALL.csv` — per-cell-type pct_det + mean CPM (all 82 types).
- `fly_AC_coexp_dotplot.{png,svg,pdf}` — Supplementary Fig. 9 (600 dpi PNG; vector SVG/PDF).
  Single panel: cell types (rows, ordered by co-expression %) x adenylyl cyclases
  (columns), restricted to cells co-expressing Dop1R1 and Dop2R (the "Both" group).
- `fly_celltype_AC_summary.csv` — whole-cell-type receptor + AC summary (pct_det,
  mean_lognorm, mean_CPM) used for design exploration.

Original FCA-derived data tables (kept for provenance; reproduced by the extraction script):
- `AC_profile_{PAM,Kenyon,DAN,AllNeurons}.csv`, `celltype_receptor_AC_table.csv`.

Earlier exploratory figures (the two heatmaps, `fly_receptor_AC_dotplot`, and the
`AC_profile_dotplot` variants) were retired in favour of `fly_AC_coexp_dotplot`.

## Draft Supplementary Figure 9 caption
> **Supplementary Figure 9. Adenylyl cyclase expression in Dop1R1/Dop2R co-expressing
> *Drosophila* neurons.** Dot plot of the five adenylyl cyclases (rut, Ac78C, Ac3, Ac13E,
> Ac76E) in cells co-expressing the D1-like receptor Dop1R1 and the D2-like receptor Dop2R
> (both with raw count > 0), across *Drosophila* head cell types (Fly Cell Atlas, head 10x):
> three Kenyon-cell subtypes (γ, α′/β′, α/β), dopaminergic PAM neurons, and
> octopaminergic/tyraminergic neurons. Dot size, percentage of co-expressing cells with
> detectable transcript (raw count > 0); colour, mean log-normalized expression (counts
> normalized to 10,000 per cell, log1p). Row labels give each cell type's co-expression
> percentage and the number of co-expressing cells.

## Draft Methods paragraph
> **Drosophila single-cell analysis.** Adult-head single-cell expression was taken from
> the Fly Cell Atlas (Li et al., 2022), 10x dataset (`s_fca_biohub_head_10x.h5ad`;
> 100,527 cells, 13,056 genes, raw counts). Raw counts were normalized per cell to 10,000
> total counts and log1p-transformed. Within each annotated cell type, cells co-expressing
> both Dop1R1 (D1-like) and Dop2R (D2-like) (raw count > 0 for both) were identified, and for
> the five adenylyl cyclases (rut, Ac78C, Ac3, Ac13E, Ac76E) we computed, among these
> co-expressing cells, the percentage expressing each gene and the mean log-normalized
> expression (Supplementary Fig. 9). The complete split by co-expression group
> (Both / Dop1R1-only / Dop2R-only / Neither) is provided with the deposited data. Extraction
> and plotting code is in the deposited repository (`drosophila_AC_validation/`).
