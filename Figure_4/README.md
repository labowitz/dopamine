# Figure 4 (paper version) — Combinatorial DRD1 + DRD2 integration

> Renamed 2026-06-10: this is paper **Figure 4** (was labeled "Fig 3" / thesis Fig 2.5). Folder
> files renamed `Fig3_*` → `Fig4_*`. Cross-figure references below to `Fig2_5/`, `Fig2c`, `Fig2b`,
> and `generate_fig3_v3.py` are historical thesis-tree paths and are intentionally left unchanged.

DRD1 + DRD2 combinatorial response measured at six dopamine
concentrations, compared against three nested model classes. Simple
additive cAMP convergence fails at high dopamine where both pathways
fire; cooperativity recovers most of the gap; the zero-parameter
three-AC composition model matches cooperativity without fitting an
interaction term.

> **Updated 2026-11-21.** Panel D is the zero-parameter cyclase-composition
> model. The κ-competition model it replaced is retired: eps6 = eps_fsk/F6
> makes F6·eps6 identically eps_fsk, so with F6+F7+F9 = 1 the cyclase
> fractions cancel exactly and the model carries no composition at all.
> Superseded renders, the presentation variants and the pre-revision
> composite live in `_superseded/`.

## Layout

4 rows × 6 columns. Each cell is a heatmap of normalized cAMP across
the (HALO-DRD1, SNAP-DRD2) surface-expression plane at a fixed
dopamine concentration.

| Row | Content | Free params | Pooled R² |
|---|---|---|---|
| 1 | **Data** (Cit/KO normalized) | — | — |
| 2 | **Simple additive model** (single-AC, Gs + Gi convergence) | 0 | 0.71 |
| 3 | **Cooperativity model** (DRD1·DRD2 heterodimer cross-talk γ) | 1 (γ) | 0.84 |
| 4 | **AC Composition model** (Gαi inhibits only the AC6 fraction) | 0 | 0.84 |

Columns: 0, 10 nM, 100 nM, 1 µM, 10 µM, 100 µM dopamine. 1 nM is
dropped because R² there is unstable (data variance is tiny when only
DRD2 is engaged).

## Fitted parameter values

- γ (cooperativity) = 5.44 × 10⁻⁸
- κ (AC6 Gs/Gi competition) = 0.00643  — RETIRED, not used in the published panel

## Per-concentration R²

| [DA] | Additive | Cooperativity | AC Composition |
|---|---|---|---|
| 10 nM  | 0.59 | 0.59 | 0.59 |
| 100 nM | 0.73 | 0.75 | 0.79 |
| 1 µM   | 0.65 | 0.84 | 0.87 |
| 10 µM  | 0.60 | 0.90 | 0.87 |
| 100 µM | 0.55 | 0.86 | 0.83 |

> Per-dose values above are read from the rendered figure (2026-11-21 AC Composition version)
> and match `fig4_model_selection.py`. Pooled: additive 0.710, cooperative 0.839,
> composition 0.840; ΔAICc 220.8 and 5.2 against the composition model.

The story across columns: at low DA (10–100 nM) all three models match
because DRD2's high-affinity Gi response dominates and additive ≈
"Gi alone" works. At 1 µM and above, DRD1 engages and the divergence
appears — additive collapses, cooperativity recovers part of the gap,
the AC Composition model captures the
residual without fitting an interaction term.

## Key correction over the original Fig 2.5a (2026-05)

The combo simulation previously used a hard-coded
`Y0_BASAL = 0.098` in `_shared/src/combo_model.py` that did not match
the new-batch DRD1 fit's y₀ = 0.142. Patching both
`_shared/src/three_ac_layer.py` and `Fig2_5/data_pipeline/generate_fig3_v3.py`
to use `params_gs.get('y0', Y0_BASAL)` improved every model class:

| Model | Pre-patch | Post-patch | Δ |
|---|---|---|---|
| Additive       | 0.46 | 0.55 | +0.09 |
| Cooperativity  | 0.68 | 0.75 | +0.07 |
| κ-competition  | 0.82 | 0.87 | +0.05 |

κ itself shrank ~3× (0.020 → 0.0064) because part of its original value
was absorbing the baseline mismatch — consistent with the
`docs/kappa_reattribution_2026-04.md` story (κ was partly absorbing
AC7-βγ potentiation and partly absorbing baseline misfit).

Dropping κ entirely costs ~0.32 in R² (model B = κ=0 gives R² = 0.55),
so the term still represents real biology after the patch.

## Files

| File | Role |
|---|---|
| `Fig4_combo_integration.py` | Reproducible script — exec's the v3 pipeline up to the `# 9. MAIN FIGURE` marker, then builds the 4-row layout |
| `Fig4_combo_integration.ipynb` | Notebook version (cell-segmented copy of the .py) |
| `Fig4_combo_integration.png` | Final raster (300 dpi) |
| `Fig4_combo_integration.svg` | Final vector |
| `Fig4_complete.{png,svg}` | Assembled figure (Affinity export) |
| `README.md` | This file |

## Cross-figure data dependencies

| External param | Used for | Resolved via |
|---|---|---|
| `Fig2_5/params/Fig2c_DRD1_params.json` | New-batch DRD1 baseline (y₀ = 0.142, A = 0.804, Km = 240, m = 2.95) | loaded by the v3 pipeline |
| `Fig2_5/params/Fig2b_fitted_params.json` | DRD2 baseline (Fig2b pooled) | loaded by the v3 pipeline |
| qPCR AC fractions (Apr 6–7, 2026) | F_AC6 = 0.634, F_AC7 = 0.139, F_AC9 = 0.227 | hard-coded at the top of the script |

## Reproducing

```bash
cd Figure_4
python Fig4_combo_integration.py
```

The script writes `Fig2_5_combo_integration.{png,svg}` next to itself
and prints the per-concentration R² table.

## Methods reference

Thesis Section 2.8.4, subsection "Multi-receptor integration model".
Model derivations: Appendix 1, Layer 6 (Dual-pathway integration
architectures). Models 1, 2, and 3 in the docx Methods correspond to
the Additive, Cooperativity, and AC-Integration rows here.

## Design history

This panel supersedes the previous `Fig2_5a.png` (2 rows: data +
simple additive only) and `Fig2_5b_model_comparison.png` (single
column at 100 µM, four models). Both stories now live in one figure:
the full-titration heatmap grid demonstrates that the additive
prediction breaks down at high DA exactly where DRD1 engages, while
the three-AC model captures the residual. Model schematics for each
row are composited in Affinity on the left strip.
