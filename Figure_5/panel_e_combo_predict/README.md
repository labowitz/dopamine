# Thesis Figure 2.6 — Panel e (DRD1+DRD2 cold combo prediction)

Self-contained portable bundle. Drop this folder anywhere in the thesis tree
and it will rebuild end-to-end without external dependencies.

**The figure.** 8 columns (siAC conditions, ordered to match panels b/c:
WT → AC6 only → AC7 only → AC9 only → ΔTriple → AC6+AC7 → AC6+AC9 → AC7+AC9)
× 4 rows (Data + Model for each of two dopamine doses, 100 nM and 100 µM).
Each cell is a 2D heatmap over HALO-DRD1 expression (x) × SNAP-DRD2
expression (y) bins. Missing data bins (n < 50 cells) are shown in light gray.
A horizontal separator line marks the dopamine concentration boundary; thin
vertical separators delineate each condition column.

**The claim.** No combo data is in any fit. All model parameters are locked
from independent fits — per-AC enzymatic kinetics from DRD1-only singles
(panel b), Gi sensitivities from DRD2 + 10 µM forskolin singles (panel d, AC6-
present subset only), receptor binding from Fig 2c, sensor calibration from
an independent FSK titration. The model then forward-predicts the
combinatorial DRD1+DRD2 plates.

## What's here

```
panel_E_combo_predict/
├── README.md                                      ← this file
├── panel_E.ipynb                                  ← annotated walkthrough notebook
├── build_notebook.py                              ← regenerates panel_E.ipynb from source
│
├── panel_E_combo_predict_locked.{png,svg,pdf}     ← γ_FSK = γ_Gs = 5.38 LOCKED  (default)
├── panel_E_combo_predict_free.{png,svg,pdf}       ← γ_FSK = 1.26 free  (alternative)
│
├── data/                                          ← all locks copied for portability
│   ├── combo_data.npz                              ← gridded medians per (cond, dose, bin)
│   ├── combo_meta.json                             ← bin centres, edges, normalization
│   ├── phase_d6_results.json                       ← per-AC enzymatic params (panel b D6)
│   ├── sensor_camping1_FSK.json                    ← cAMPing1 sensor calibration
│   ├── Fig2c_DRD1_params.json                      ← DRD1 receptor binding
│   ├── Fig2c_DRD2_params.json                      ← DRD2 receptor binding + transducer
│   ├── panel_d_gi_results.json                     ← ε_6/7/9 (γ_FSK free)
│   ├── panel_d_gi_results_gammaLocked.json         ← ε_6/7/9 (γ_FSK locked at γ_Gs)
│   ├── panel_E_results_locked.json                 ← R² metrics (γ-locked run)
│   └── panel_E_results_free.json                   ← R² metrics (γ-free run)
│
└── src/
    ├── figure_style.py                            ← Cell Systems styling (Arial 7pt) — local copy
    ├── extract_combo_data.py                      ← regenerate combo_data.npz from raw flow .npy
    └── panel_E_combo_predict.py                   ← prediction + figure script
```

## How to run

### Just regenerate the figure

```bash
cd thesis_figure_2_6/panel_E_combo_predict
python3 src/panel_E_combo_predict.py
```

Reads `data/combo_data.npz` + the locked-param JSONs in `data/`. No raw flow
cytometry needed.

### Open the annotated notebook

```bash
jupyter notebook panel_E.ipynb
```

Or rebuild it from source: `python3 build_notebook.py`.

### Switch γ_FSK between locked and free

Edit `GAMMA_MODE` at top of `src/panel_E_combo_predict.py`:
- `'locked'` (default) → ε from `panel_d_gi_results_gammaLocked.json` (γ_FSK = γ_Gs ≈ 5.38)
- `'free'` → ε from `panel_d_gi_results.json` (γ_FSK ≈ 1.26)

### Re-extract combo data from raw flow (fully reproducible from the thesis tree)

```bash
python3 src/extract_combo_data.py
```

Reads from the thesis-local
`../../DataGated_npy/HALO-DRD1+SNAP-DRD2__dopamine__{baseline-siNT,siAC-knockdown}/`
and the canonical pipeline at `Fig2_6/_shared_extraction/phase_a_loaders.py`.

As of 2026-05-04, the script paths were patched from the main-project layout
to the thesis layout — verified to produce `combo_data.npz` bit-identical to
the prior cached copy (md5 match across all 112 array keys, meta JSON identical).
A backup `combo_data_pre_reextract_BACKUP.npz` is kept for the verification
diff and can be deleted once the regeneration is established.

## Locked parameter provenance

| Block | Source file (in `data/`) | What it locks |
|---|---|---|
| Per-AC enzymatic (Gs side) | `phase_d6_results.json` | V_max,i, K_m,i, m_i, b_i for AC6/7/9; b_0; γ_Gs ≈ 5.38; K_sens |
| cAMPing1 sensor | `sensor_camping1_FSK.json` | y_max ≈ 0.92, n_sens ≈ 1.85 |
| DRD1 receptor binding | `Fig2c_DRD1_params.json` | Kd_DRD1, n_R_DRD1, ρ₀_DRD1 |
| DRD2 receptor binding + transducer | `Fig2c_DRD2_params.json` | Kd_DRD2, n_R_DRD2, ρ₀_DRD2, K_m_DRD2, m_DRD2 |
| Gi-side per-AC | `panel_d_gi_results_gammaLocked.json` | ε_6, ε_7, ε_9 (β = 0 locked) |

**Status note (2026-05-04):** Panels b/c/d adopted a refit Phase D6 with widened
V_max bounds (V_max,7 = 8.5 interior vs cached 10 at upper bound; cost dropped 4×).
Panel e is **kept on the cached D6 chain** for now (V_max,7 = 10) so its prediction
remains internally consistent with its own Gi-fit JSONs. Propagating the refit
to panel e is queued as a follow-up — at that point we re-fit the panel-d
Gi JSONs with refit D6 (already done in panel d, just need to copy the JSONs)
and re-render this panel.

## Model

```
ρ_DRD1  = ρ₀ + (1−ρ₀)·DA^n_R / (DA^n_R + Kd_DRD1^n_R)
D_Gs    = pea[j] · ρ_DRD1                                          # Gs drive

ρ_DRD2  = ρ₀ + (1−ρ₀)·DA^n_R / (DA^n_R + Kd_DRD2^n_R)
τ_DRD2  = max((apc[i] − APC_BG)·α_SNAP, 0)
D_drd2  = τ_DRD2 · ρ_DRD2
S_Gi    = D_drd2^m_DRD2 / (D_drd2^m_DRD2 + K_m_DRD2^m_DRD2)        # operational Gi

For each AC i ∈ {6, 7, 9}:
    cAMP_i^Gs   = b_i + V_max,i · D_Gs^m_i / (D_Gs^m_i + K_m,i^m_i)
    cAMP_i_eff  = cAMP_i^Gs · max(1 − ε_i · S_Gi, 0)               # κ-style Gi inhibition

D_total = b_0 + Σ F_i · cAMP_i_eff   with F_i = F_i_WT · retention_i^γ_Gs
y_pred  = y_max · D_total^n_sens / (D_total^n_sens + K_sens^n_sens)

Plus per-PE-A-bin contamination correction (Fig 3 v3 style):
    y_obs_corrected = (1 − f_contam[j]) · y_DRD1 + f_contam[j] · CONTAM_RESPONSE
```

## Fit quality (γ-locked default)

### Per-condition R² by displayed DA dose (figure column order)

| Condition | R² @ 100 nM | R² @ 100 µM |
|---|---:|---:|
| WT (siNT) | +0.83 | +0.79 |
| AC6 only (ΔAC7+9) | +0.87 | +0.81 |
| AC7 only (ΔAC6+9) | +0.90 | +0.88 |
| AC9 only (ΔAC6+7) | +0.25 | +0.59 |
| ΔTriple (all Δ) | (R² unreliable; near-zero variance) | same |
| AC6+AC7 (ΔAC9) | +0.72 | +0.78 |
| AC6+AC9 (ΔAC7) | +0.82 | +0.60 |
| AC7+AC9 (ΔAC6) | +0.88 | +0.88 |

**Pooled R² across both displayed doses = +0.86  (RMS = 0.107, n = 847).**

For the full 8 cond × 4 DA × all bins set, pooled R² = **+0.876** (n = 1695).

For comparison, yesterday's reference figure
(`Figure_4/panels/panel_4_phase_a/figures/phase_d2_heatmaps_grid.png`) used a
different architecture (single global K and n + UNCOND β + V_9 refit on combo
data) and reported global R² = 0.870. **Today's per-AC architecture matches
that fit quality at R² = 0.876 while strictly cold (no combo data in fit).**

## Caption draft

> **Figure 2.6 e. Cold prediction of DRD1+DRD2 combo heatmaps from singles
> only.** Forward prediction of cAMP responses on all 8 siAC conditions at
> 2 dopamine doses (100 nM, 100 µM), plotted as 2D heatmaps over HALO-DRD1
> surface (PE-A, x) and SNAP-DRD2 surface (APC-A, y) bins. Each column is one
> siAC condition; rows alternate observed data and model prediction within
> each [DA] group. R² annotated on each model panel. All model parameters are
> locked from independent fits — per-AC enzymatic params from panel b (DRD1
> singles, D6 fit), Gi sensitivities (ε_6, ε_7, ε_9) from panel d (DRD2+FSK +
> siAC fit, restricted to the 4 AC6-present conditions to avoid per-row
> FSK-drift normalization artifacts), receptor binding and sensor calibration
> from independent calibrations. Pooled R² = 0.86 across the displayed doses
> (R² = 0.88 across the full 4-dose set, n = 1695) with no combo data in the
> fit, validating the additive per-AC architecture across receptor + Gi modes.

## Notes

1. **AC9 only is the weakest condition** — data largely at noise floor (AC6 +
   AC7 both KD'd, AC9 V_max ≈ 0.10 by panel-b's reckoning), so the model
   correctly predicts near-zero, but residual data structure that the model
   can't reproduce drags R² down.

2. **AC6+AC9 (ΔAC7)** at R² ~ 0.6 — model under-predicts at high DRD2 surface.
   Same condition that struggled in the panel-d Gi fit. Suggests AC7 behavior
   under combined Gs+Gi isn't fully captured with β = 0.

3. **ΔTriple R² < 0** is a metric artifact (zero variance in data); RMS ≈ 0.05
   is the honest number.

4. **AC6-KD'd conditions stay in the panel-e visualization.** They were
   dropped from the panel-d Gi fit because per-row FSK-drift correction
   artifactually pinned their plateaus. On combo plates there's no FSK and
   no per-row correction, so the data is biology not artifact.

5. **β (Gβγ → AC7) locked at 0.** At FSK plateau (panel d), β is mathematically
   degenerate with ε_7. We absorb both into ε_7. On combo data β could in
   principle be re-identified, but doing so would mean fitting on combo data
   and the cold-prediction story disappears.

Built: 2026-05-02 — full per-AC architecture, AC6-KD'd panel-d conditions
dropped, two γ_FSK options.
