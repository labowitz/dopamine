# Figure 6b — Dopamine Receptor → AC Motif Sankey

Flow diagram showing how dopamine receptor co-expression motifs connect to
adenylyl cyclase co-expression motifs through shared cell types.

## What this panel shows

Left nodes = dopamine receptor motifs (labeled A–K). Center nodes = cell types
(neuronal subtypes). Right nodes = AC motifs (labeled A–N). Flow width is
proportional to the number of pseudobulks (cell states) that share each
combination. This reveals many-to-many mapping: a single dopamine receptor
motif can map to multiple AC contexts, and vice versa.

Key message: the AC layer introduces combinatorial diversity *beyond* what
is present at the receptor level — the same receptor configuration can
produce different cAMP outputs depending on the AC isoform composition.

## Data source

Both pathway motif assignments merged on shared pseudobulk IDs:

```
motif_analysis_code/data/motif_results/
  dopamine_eng15.../tables/
    dopamine_profiles_..._k11_with_region_group.csv
  adenylyl_cyclase_eng15.../tables/
    adenylyl cyclase_profiles_..._k14_with_region_group.csv
```

## Output

```
Figure_6/panels/figures/
├── Fig6b_sankey.svg    ← vector for Affinity Designer
└── Fig6b_sankey.png    ← raster preview
```

## Panel dimensions

- **Width:** 10.5 cm
- **Height:** 8.0 cm
- **Fonts:** 7 pt Arial throughout

## Dependencies

- `src/figure_style.py` — publication figure styling
