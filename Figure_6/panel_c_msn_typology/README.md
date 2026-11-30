# Figure 6C — MSN typology

Two-panel cold prediction showing how endogenous AC composition determines whether
the eccentric MSN (eMSN) can use receptor stoichiometry as a tunable integration
parameter, or collapses toward silence at DRD2-dominance.

- **Left panel** — AC5 + AC9 + AC2: the AC2 amplifier buffers the cell against
  Gαi-mediated AC5 suppression, so the eMSN response stays graded across DRD2/DRD1
  ratios from 0.5 (DRD1-dominant) → 2.0 (DRD2-dominant).
- **Right panel** — AC5 + AC9 only (ΔAC2): with the AC2 amplifier removed, the
  same ratio sweep produces a steep amplitude collapse — DRD1-dominant cells
  remain responsive (~0.78), but DRD2-dominant cells go to ~0.02.

## Files

- `Fig6C_msn_typology.py` — self-contained simulation script. Inlines the
  panel-E `predict_cAMP` body and `ac_fractions`, loads every model parameter
  from local `data/` JSONs. No external imports outside this folder.
- `figure_style.py` — Arial 7 pt, Cell Systems width conventions, Gs/Gi colors.
- `data/` — locked-parameter JSONs copied from `panel_e_combo_predict/data/`:
  - `phase_d6_results.json` — per-AC enzymatic params + γ_Gs + K_sens
  - `panel_d_gi_results_gammaLocked.json` — ε_6, ε_7, ε_9 (β locked = 0)
  - `Fig2c_DRD1_params.json` — DRD1 binding (K_d, n, ρ_0) + drive (K_m, m)
  - `Fig2c_DRD2_params.json` — DRD2 binding (K_d, n, ρ_0) + Gi transducer (K_m, m)
  - `sensor_camping1_FSK.json` — cAMPing1 sensor (y_max, n_sens)
- `Fig6C_msn_typology.{png,svg,pdf}` — paper-grade output (600 dpi PNG, vector SVG/PDF)

## Run

```
python3 Fig6C_msn_typology.py
```

## Receptor-drive conventions (panel-E)

- `τ_DRD1 = PEA-A bin centre` (raw, no background subtraction, no α scaling)
- `τ_DRD2 = max((APC-A bin centre − 297) · 9.5, 0)`
- For this figure: `DRD1 = 900`, `DRD2_iMSN = 900` (matched expression),
  eMSN sweeps DRD2 = {450, 900, 1800} for ratios {0.5, 1.0, 2.0}.

## AC fractions

WT (siNT): qPCR retentions (1.00, 1.00, 1.00) → (F6_WT, F7_WT, F9_WT) ·
γ_Gs scaling. ΔAC2 (siAC7 in CHO terms): retentions (1.00, 0.38, 1.00) — the
0.38 is the measured residual AC7 mRNA fraction after siAC7 knockdown.

## Normalisation

Per panel: positive deviations from baseline normalised to (dMSN_sat − dMSN_baseline);
negative deviations to (iMSN_baseline − iMSN_min). Both panels use their own
dMSN/iMSN reference at matched DRD1 = DRD2 = 900.

## Story for the caption

AC2 (the striatal AC2 isoform, equivalent to CHO AC7 in our system) is a Gαs-
stimulated, Gαi-insensitive isoform that is synergistically potentiated by the
Gβγ subunits liberated during Gαi activation. When the eMSN expresses AC2 alongside
AC5 + AC9, this Gβγ-rescue mechanism buffers the cell against the AC5 suppression
that DRD2-mediated Gαi would otherwise impose, allowing the cell to remain a
graded integrator across the receptor-stoichiometry landscape. Removing AC2 unmasks
the latent ratio dependence: DRD2-dominant cells collapse to near-zero amplitude,
because no Gβγ-coupled effector remains to absorb the Gαs drive.

## Reference

- Same model architecture as `panel_e_combo_predict` (Figure 5 cold combo prediction).
- Same parameter chain: AC-KD joint fits (Fig 2.6b) for per-AC enzymatic params,
  panel-d Gi fit for ε_i, Fig 2c new-batch single-receptor fits for DRD1 and DRD2,
  FSK calibration for the cAMPing1 sensor.
- No parameter retuning here.
