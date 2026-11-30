# Figure 6c — Adjusted Mutual Information (AMI) Pathway Predictiveness

Bar chart ranking signaling pathway motif systems by their mean AMI with
all other pathways, highlighting AC as the most predictive *effector* layer.

## What this panel shows

For each pathway (dopamine receptors, AC isoforms, G-alpha proteins, etc.),
we compute the Adjusted Mutual Information between its motif assignments and
every other pathway's motif assignments across shared pseudobulks. The mean
inter-pathway AMI summarizes how well knowing one pathway's expression motif
predicts the expression patterns in other pathways.

Key result:
- **Adrenergic** has the highest mean AMI (0.315) — expected, as these are
  GPCRs that signal through overlapping transducer machinery.
- **Adenylyl Cyclase** is #2 overall (0.287) but **#1 among effectors** —
  higher than G-alpha (0.232) and all non-adrenergic receptor families.
- This supports the thesis that the AC layer is the key convergence point
  linking receptor diversity to downstream output.

Optional: a second set of bars for AMI vs context variables (cell type,
region group, region) to show pathway–context correlations.

## Data source

All 11 pathway motif assignments from the R pipeline:

```
motif_analysis_code/data/motif_results/
  {pathway}_eng15.../tables/{pathway}_profiles_..._with_region_group.csv
```

## Output

```
Figure_6/panels/figures/
├── Fig6c_ami.svg    ← vector for Affinity Designer
└── Fig6c_ami.png    ← raster preview
```

## Panel dimensions

- **Width:** 6.4 cm
- **Height:** 8.0 cm
- **Fonts:** 7 pt Arial throughout

## Dependencies

- `src/figure_style.py` — publication figure styling
- `sklearn.metrics.adjusted_mutual_info_score`
