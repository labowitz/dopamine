# Panel b — Dopamine receptor co-expression motif dictionary

**Status:** SKELETON — render with the same code path as panel c, swapping
the AC averaged-profile CSV for the dopamine averaged-profile CSV.

## What this panel shows

Heatmap of dopamine receptor (DRD1-DRD5) co-expression motifs across human
brain cell-type × region pseudobulks. Motifs are split by cell-state
diversity into **recurrent** (multi-cell-type, top) and **private**
(restricted, bottom). Side bars: cell-state diversity + n pseudobulks.

At silhouette-optimal k=11 from the R pipeline:
- 87 engaged neuronal pseudobulks
- 11 motifs total

## Data source

R-pipeline output, already computed:

```
Fig2_7/motif_analysis_code/data/motif_results/
  dopamine_eng15_minexpr10_thr1p40_minkhits1/tables/
    averaged_dopamine_profiles_..._k11_with_bars.csv     ← motif averages + bars
    dopamine_profiles_..._k11_with_region_group.csv      ← per-pseudobulk
    dopamine_silhouette_z_by_k.csv                        ← silhouette curve
```

There's also a letter-augmented CSV from the original Fig 3 work:

```
Fig2_7/archive/old_dopamine_motifs_iterations/
  averaged_dopamine_profiles_..._k11_with_bars_with_letters.csv
```

If we re-use the letter assignments from the old Fig 3 work, point at the
letters CSV; otherwise re-letter from the diversity-based ordering.

## Output

```
Fig2_7/figures/Fig2_7b_dopamine_dictionary_norm.{svg,png}
Fig2_7/figures/Fig2_7b_dopamine_dictionary_raw.{svg,png}   (optional alt)
```

## Implementation

Easiest path: clone `panels/panel_c_ac_dictionary/Fig6a_ac_motifs.ipynb`
and swap the input averaged-profile CSV from
`adenylyl cyclase_*_k14_with_bars.csv` to
`dopamine_*_k11_with_bars.csv`. The plotting code is gene-set-agnostic.
Save as `panel_b_dopamine_dictionary.ipynb`.

## Dependencies

- `_shared/src/figure_style.py` — publication figure styling
