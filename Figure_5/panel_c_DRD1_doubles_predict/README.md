# Thesis Figure 2.6 — Panel c (DRD1 cold double-AC predictions)

DRD1 dose-response under double-AC siRNA knockdowns, with the Phase D6
per-AC operational model **forward-predicting** the curves. **No combo
data is in any fit** — every model parameter is locked from panel b
(per-AC enzymatic kinetics) and the prior calibrations
(`Fig2c_DRD1_params.json` for receptor binding,
`sensor_camping1_FSK.json` for sensor saturation).

Three sub-panels:

| Condition | siRNA | What it isolates |
|---|---|---|
| AC6+AC7 (ΔAC9) | siAC9 | AC6 and AC7 active |
| AC6+AC9 (ΔAC7) | siAC7 | AC6 and AC9 active |
| AC7+AC9 (ΔAC6) | siAC6 | AC7 and AC9 active |

**Color scale shared with panel b.** Both panels use viridis with the
same `LogNorm` over PE-A range [324.2, 2646.0] (verified identical
across all 8 siAC conditions in the cache). Caption should reference
panel b's colorbar — no separate colorbar is drawn here.

## Geometry (paired with panel b)

The plot area is **3/5 of the panel-b canvas width** = 3/5 × 15.5 cm
= **9.3 cm** (matches the column pitch of panel b's 5 sub-panels exactly).
The figure file adds **1 cm of whitespace on the left**, so the file is
**10.3 × 5.0 cm** total. Drop into Affinity Designer aligned to panel b's
left edge and the data axes will sit one column-width to the right of
panel b's first sub-panel; or place at canvas x=0 and the 1 cm margin
acts as a built-in left gutter.

## Layout

```
Fig2_6/panel_c_DRD1_doubles_predict/
├── README.md
├── panel_C.ipynb                          thin notebook wrapper
├── panel_4c_doubles_predict.{png,svg,pdf} pre-built outputs (PNG 600 dpi)
│
├── data/                                  cached processed inputs
│   ├── panel_4b_drd1.npz                  shared cache; 3 of 8 conditions used here
│   ├── panel_4b_meta.json                 REPORTER_BG, DENOM, f_contam_drd1, bin centres
│   ├── phase_d6_results.json              Phase D6 fit + predict_metrics R²s
│   ├── Fig2c_DRD1_params.json             locked DRD1 receptor binding (Kd, n_R)
│   └── sensor_camping1_FSK.json           locked cAMPing1 sensor (y_max, n_sens)
│
└── src/
    ├── figure_style.py                    canonical Cell-Systems styling (Arial 7pt)
    ├── d6_predict.py                      qPCR retentions + sensor locks + predict_drd1_d6
    ├── combo_model.py                     receptor_occupancy helper
    └── panel_4c_doubles_predict.py        the figure script
```

## How to run

```bash
python3 src/panel_4c_doubles_predict.py
# or
jupyter notebook panel_C.ipynb
```

Reads only the cached `data/` files. No raw flow cytometry needed.

## Per-condition prediction quality (from `data/phase_d6_results.json`)

| Condition | predict R² | RMS | n |
|---|---:|---:|---:|
| AC6+AC7 (ΔAC9) | +0.98 | 0.048 | 49 |
| AC6+AC9 (ΔAC7) | +0.95 | 0.080 | 49 |
| AC7+AC9 (ΔAC6) | +0.94 | 0.052 | 49 |

All three R² > 0.93 — the per-AC architecture identified from singletons
generalizes to novel pairs without any further parameter fitting.

## What "cold prediction" means here

The Phase D6 fit was performed jointly across panel b's 5 conditions
(WT + 4 isolations: AC6 only, AC7 only, AC9 only, ΔTriple). That fit
identified 12 per-AC enzymatic parameters (V_max,i, K_m,i, m_i, b_i for
i ∈ {6, 7, 9}) plus 3 globals (b_0, γ, K_sens). The 3 double-AC conditions
shown here were withheld from the fit. Evaluating the model on these
data with all parameters locked tests whether the per-AC framework is
truly additive, or whether the doubles harbor cooperativity that the
singletons could not predict. R² > 0.93 across all three says the
former.

## Caption draft

> **Figure 2.6c. Cold prediction of DRD1 dose-response under double-AC
> knockdowns.** Three siRNA combinations (each KD'ing two AC isoforms)
> evaluated against the Phase D6 per-AC operational model with **all
> parameters locked from panel b's singleton fit** — no further
> optimization. Curves overlaid on data are forward predictions, not
> fits. Per-bin medians ± SEM across replicate plates. **Color scale as
> in (b)**: viridis encodes PE-A (DRD1 surface expression). Three of
> three doubles predicted at R² > 0.93, validating the additive per-AC
> architecture.

## Provenance

Split from `panel_bc_DRD1_doseresponse/` 2026-05-03. Plotting function
(`plot_drd1_panel`) lifted verbatim from `panel_bcd_unified.py`; only
the colored "predict" tag color (#a83232 red) differs from panel b's
green "fit" tag, matching the original convention. Data caches and
locked-param JSONs are byte-identical copies of the source bundle —
re-fits propagate by re-copying the JSONs into `data/`.

Built: 2026-05-03.
