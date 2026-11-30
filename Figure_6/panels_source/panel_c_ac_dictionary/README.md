# Figure 6a — Adenylyl Cyclase Co-expression Motif Dictionary

Heatmap showing recurrent and private AC co-expression motifs across human
brain cell types, with cell-state diversity and pseudobulk count side-bars.

## What this panel shows

Each row is a motif (cluster of pseudobulk cell states with similar AC
isoform expression). Columns are the 10 AC isoform genes (ADCY1–ADCY10).
Color intensity = mean normalized expression within each motif. Motifs are
split into "recurrent" (found across multiple cell types) and "private"
(restricted to ≤1 cell type). Side bars show cell-state diversity (number
of distinct cell types) and total pseudobulk count per motif.

Key functional annotations (from the three-AC model, Figure 4):
- **AC6-dominant motifs**: strong Gs-driven cAMP, forskolin-responsive,
  Gi-inhibitable via κ mechanism.
- **AC6+AC7 co-expression**: Gβγ potentiation — Gi-coupled GPCRs can
  *increase* cAMP via Gβγ release stimulating AC7.
- **AC9-enriched motifs**: forskolin-insensitive, low cAMP capacity.

## Data source

Motif assignments from the R pipeline (`motif_analysis_pipeline.Rmd`),
using CZ CellxGene Census human brain scRNA-seq multi-study aggregate.

Input CSV:
```
motif_analysis_code/data/motif_results/
  adenylyl_cyclase_eng15_minexpr10_thr1p40_minkhits1/tables/
    averaged_adenylyl cyclase_profiles_..._k14_with_bars.csv
```

## Output

```
Figure_6/panels/figures/
├── Fig6a_ac_motifs.svg    ← vector for Affinity Designer
└── Fig6a_ac_motifs.png    ← raster preview
```

## Panel dimensions

- **Width:** 17.4 cm (full width)
- **Height:** 7.5 cm
- **Fonts:** 7 pt Arial throughout (labels as text, not individual letters)

## Dependencies

- `src/figure_style.py` — publication figure styling
