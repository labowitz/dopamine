# Thesis Figure 2.6 — qPCR characterization of CHO-K1 AC isoforms

Self-contained portable bundle for the qPCR panel (Panel A of Figure 4 in the
Cell Systems manuscript / Figure 2.6 of the thesis).

Drop this folder anywhere in your thesis working tree — it has all the code,
processed data, and raw Bio-Rad Cq files needed to reproduce the figure
end-to-end.

## What's here

```
Fig2_6/panel_a_qPCR/
├── README.md                      ← this file
├── .gitignore                     ← suppresses __pycache__, .DS_Store, lock files
├── panel_4a_qpcr.ipynb            ← the figure notebook (run end-to-end)
├── panel_4a_qpcr.png/.svg/.pdf    ← pre-built outputs (PNG 600 dpi; SVG/PDF vector)
├── figure_style.py                ← canonical Cell-Systems styling (Arial 7pt, 17.4 cm)
│
├── data/                          ← processed qPCR data (used by the figure notebook)
│   ├── all_kd_fold_changes.csv    ← replicate-level FC, 147 rows, 4 prior outliers removed
│   ├── kd_summary_stats.csv       ← linear-space per-(condition, gene) summary
│   ├── all_plate_layouts.txt      ← human-readable layouts of every plate
│   ├── qPCR_comprehensive_audit.txt   ← exclusion rules + audit log
│   ├── qPCR_statistical_analysis.txt  ← stats from the original pipeline
│   └── qPCR_analysis.ipynb        ← ORIGINAL pipeline (raw Cq → FC CSV); needed to
│                                     regenerate `all_kd_fold_changes.csv` from raw data
│
└── raw_qpcr_data/                 ← raw Bio-Rad CFX outputs + plate plan
    ├── 20260406_AC/               ← Run 1 (Apr 6)
    ├── 20260407_AC_2/             ← Run 2 (Apr 7)
    ├── 20260407_AC_3_lowGNAS/     ← Run 3 (Apr 7) — EXCLUDED (GNAS dose-response only)
    ├── 20260414_AC4/              ← Run 4 (Apr 14) — first doubles
    ├── 20260417_AC5/              ← Run 5 (Apr 17) — doubles + replicates
    ├── 20260424_AC_Gi/            ← Run 6 (Apr 24) — siAC6 replicate, Gi primer test
    ├── 20260430_AC/               ← Run 7 (Apr 30) — final, doubles in duplicate
    ├── Plate_Plan_20260401.xlsx   ← lab plate plan / sample legend
```

## How to use

### 1. Just regenerate the figure (typical case)

Open `panel_4a_qpcr.ipynb` in Jupyter / VSCode and run all cells.

It reads only `data/all_kd_fold_changes.csv`, applies iterated Grubbs at
α = 0.10 (removes 1 additional outlier on top of 4 already filtered), recomputes
log₂-space stats, and saves `panel_4a_qpcr.{png,svg,pdf}` next to itself.

### 2. Re-parse from raw Cq files (if you ever change exclusions or add data)

The original pipeline is `data/qPCR_analysis.ipynb`. It reads raw Bio-Rad
Cq xlsx files from `raw_qpcr_data/`, applies the audit's exclusion rules,
removes 4 documented outliers, computes ΔΔCt fold changes, and writes
`all_kd_fold_changes.csv` + `kd_summary_stats.csv`.

To re-run end-to-end:

1. Open `data/qPCR_analysis.ipynb`.
2. Update the `BASE`/`DATA` path at the top so it points at this folder's
   `raw_qpcr_data/` directory.
3. Run all cells. Outputs will land in `data/`.
4. Then run `panel_4a_qpcr.ipynb` in this folder for the new figure.

## Figure summary

A single-row figure (17.4 cm × 5.8 cm, Cell Systems full width):

| Sub-panel | Content |
|---|---|
| 0 (left) | WT endogenous AC composition: 3 vertical bars (AC6 / AC7 / AC9) + per-run dots, % of total AC mRNA. |
| 1 (mid-left) | log₂ FC of AC6 mRNA across 8 conditions (WT + 7 ΔAC). Bars + replicate dots + small red significance stars at top. |
| 2 (mid-right) | log₂ FC of AC7 mRNA. |
| 3 (right) | log₂ FC of AC9 mRNA. |

Statistical test: one-sample t-test on log₂(FC) values vs 0 per (condition × gene)
group (equivalent to testing geometric-mean FC vs 1). Iterated Grubbs at α = 0.10
removes one additional outlier (Triple × ADCY6 Run 2 = 3.43) on top of 4 prior
removals.

## Caption draft

> **Figure 2.6. Endogenous AC composition and siRNA knockdown validation by qPCR.**
> *(Left)* WT endogenous mRNA composition of AC6, AC7, and AC9 in CHO-K1 cells,
> expressed as % of total AC mRNA from 2^−ΔCt values normalized to GAPDH (n = 7
> qPCR runs; mean ± SEM with individual runs as dots). *(Right, three sub-panels)*
> log₂ fold change in AC6, AC7, and AC9 mRNA across siRNA conditions. The
> leftmost "WT" position shows per-run technical variability (FC = 1 by
> definition). Subsequent bars show seven knockdown conditions: ΔAC6, ΔAC7, ΔAC9
> (single KDs); ΔAC6+7, ΔAC6+9, ΔAC7+9 (double KDs); ΔAC6+7+9 (triple KD). Bars
> with bold black borders mark on-target gene–condition pairs. Bars are mean
> ± SEM in log₂ space; dots are individual qPCR replicates. Red stars indicate
> one-sample t-test p-values vs log₂(FC) = 0 (* p < 0.05, ** p < 0.01,
> *** p < 0.001). Δ denotes siRNA-mediated knockdown. One outlier (Triple ×
> ADCY6, Run 2, FC = 3.43) was removed via iterated Grubbs' test (α = 0.10), in
> addition to four outliers identified in the qPCR audit (Methods).

## Methods one-liner (for thesis Methods)

> "AC isoform mRNA levels were measured by qPCR (Bio-Rad CFX, ΔΔCt method,
> GAPDH normalization) across 7 biological qPCR runs (Apr 6 – Apr 30, 2026).
> Outlier removal: 4 outliers identified in a comprehensive audit
> (`qPCR_comprehensive_audit.txt`), plus one additional outlier flagged by
> iterated Grubbs' test (Generalised ESD, α = 0.10) per (siRNA condition ×
> target gene) group. Statistical significance was assessed by one-sample
> t-test on log₂(FC) values vs 0 (equivalent to testing geometric-mean FC vs 1)."

## Provenance

Everything in `data/` and `raw_qpcr_data/` is copied verbatim from the working
project directory; no transformation was applied during copy.

Built: 2026-05-01.
