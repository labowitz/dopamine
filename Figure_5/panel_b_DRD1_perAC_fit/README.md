# Thesis Figure 2.6 — Panel b (DRD1 per-AC isolation fit)

DRD1 dose-response under per-AC isolation siRNA conditions, with the
Phase D6 per-AC operational model fit overlaid. Five sub-panels:

| Condition | siRNA combo | What it isolates |
|---|---|---|
| WT (siNT) | scrambled control | all three ACs intact |
| AC6 only | ΔAC7 + ΔAC9 | AC6's contribution alone |
| AC7 only | ΔAC6 + ΔAC9 | AC7's contribution alone |
| AC9 only | ΔAC6 + ΔAC7 | AC9's contribution alone |
| None (ΔTriple) | ΔAC6 + ΔAC7 + ΔAC9 | residual signal |

Plus a viridis colorbar at right encoding PE-A (DRD1 surface expression).

This bundle was split out from `panel_bc_DRD1_doseresponse/` so that the
Affinity Designer canvas can place panels b, c, d independently. Sized
to **15.5 × 5.0 cm** with Arial 7 throughout, matching the thesis
breathing-room margins used in `panel_a_qPCR/`.

## Layout

```
Fig2_6/panel_b_DRD1_perAC_fit/
├── README.md
├── panel_B.ipynb                     thin notebook wrapper (runs the script)
├── panel_4b_perAC_fit.{png,svg,pdf}  pre-built outputs (PNG 600 dpi; SVG/PDF vector)
│
├── data/                             cached processed inputs
│   ├── panel_4b_drd1.npz             per-bin medians + SEM across plates
│   │                                   (8 conds × 7 doses × 9 PE-A bins)
│   ├── panel_4b_meta.json            REPORTER_BG, DENOM, f_contam_drd1, PE-A bin centres
│   ├── phase_d6_results.json         Phase D6 fitted parameters + isolation R²s
│   ├── Fig2c_DRD1_params.json        locked DRD1 receptor binding (Kd, n_R)
│   └── sensor_camping1_FSK.json      locked cAMPing1 sensor (y_max, n_sens)
│
└── src/
    ├── figure_style.py               canonical Cell-Systems styling (Arial 7pt)
    ├── d6_predict.py                 qPCR retentions + sensor locks + predict_drd1_d6
    ├── combo_model.py                receptor_occupancy helper
    ├── fit_phase_d6.py               Phase D6 fitter (regenerates phase_d6_results.json
    │                                  from data/panel_4b_drd1.npz)
    ├── extract_panel_bc_from_npy.py  legacy v3 extraction script (now superseded by
    │                                  Fig2_6/_shared_extraction/extract_data.py)
    └── panel_4b_perAC_fit.py         the figure script
```

## How to run

### Just regenerate the figure

```bash
python3 src/panel_4b_perAC_fit.py
```

Reads the cached `data/` files only — no raw flow cytometry needed.

### Open the annotated notebook

```bash
jupyter notebook panel_B.ipynb
```

The notebook is a thin wrapper that `%run`s the script and displays the
output PNG inline.

### Re-fit (Phase D6) or re-extract data — fully reproducible from the thesis tree

The full pipeline (raw `.npy` → cache → fit → figure) lives in this thesis
tree as of 2026-05-04:

1. **Extract `panel_4b_drd1.npz` from raw flow:** `python3 ../../_shared_extraction/extract_data.py`
   (the canonical pipeline; produces panel_4b_drd1.npz bit-identically). Source folders:
   `DataGated_npy/HALO-DRD1__dopamine__{baseline-siNT,siAC-knockdown}/`.

2. **Fit Phase D6:** `python3 src/fit_phase_d6.py --bounds widened`
   - Multi-seed Nelder-Mead, 41 seeds (1 warm-start at cached + 40 random).
   - Default bounds: V_max ∈ [0.05, 100], Km ∈ [1, 10000], m ∈ [0.3, 8].
   - Output: `data/phase_d6_results_refit.json` (use `--out phase_d6_results.json` to
     overwrite the in-use copy).
   - The bounds-widening was motivated by the original cached fit hitting
     V_max,7 = 10 at the upper bound. The refit places V_max,7 at 8.5 (interior)
     and reduces global cost ~4× while keeping per-condition R² unchanged.

3. **Re-render:** `python3 src/panel_4b_perAC_fit.py`.

The fit reads cached calibrations (sensor, DRD1 binding) from local `data/`,
which were copied from sibling bundles (`SI_forskolin_sensor`,
`Fig2_5/params/`). Those are themselves regenerable from raw flow data via
the SI scripts. The full chain has no dependencies outside the thesis tree.

## Model architecture (Phase D6)

Five-layer cascade with three layers locked from independent calibrations:

1. **Receptor occupancy** — `ρ(DA) = ρ0 + (1−ρ0)·DA^n_R / (DA^n_R + Kd^n_R)`
   Locked: Kd = 2.36 µM, n_R = 0.41 (from Fig 2c WT operational fit).
2. **Drive** — `D_Gs = τ · ρ` (linear; Gαs in excess).
3. **Per-AC enzyme** — `cAMP_i = b_i + V_max,i · D_Gs^m_i / (D_Gs^m_i + Km_i^m_i)`.
   Free per isoform (12 params).
4. **Sum across ACs** — `D_total = b_0 + Σ_i F_i · cAMP_i`,
   F_i scales by `(qPCR_retention)^γ`, with γ a single global free param.
5. **cAMPing1 sensor** — `y = y_max · D_total^n_sens / (D_total^n_sens + K_sens^n_sens)`,
   y_max = 0.922 and n_sens = 1.85 LOCKED from the FSK titration calibration
   (28 wells, 4 replicates × 7 FSK doses, R²=0.996). K_sens free.

Plus per-PE-A-bin contamination correction:
`y_obs = (1 − f_contam[bin]) · y_DRD1 + f_contam[bin] · CONTAM_RESPONSE`

Free parameters: 12 per-AC + 3 globals (b_0, γ, K_sens) = **15 total**.

## Per-condition fit quality (from `data/phase_d6_results.json`)

| Condition | R² |
|---|---:|
| WT (siNT) | +0.97 |
| AC6 only (siAC7+9) | +0.98 |
| AC7 only (siAC6+9) | +0.98 |
| AC9 only (siAC6+7) | +0.55 |
| ΔTriple (siAC6+7+9) | −0.26 |

Notes on the two weak fits:
- **AC9 only (R² = 0.55)** — siAC6+7 pool's measured AC7 retention is
  high (0.62; only 38% mRNA KD), and even with γ ≈ 5 the residual AC7
  contribution drives the model above the data. A Bayesian-prior fit
  (Phase D7, main project tree) pulls this retention to 0.35 (−2.4σ),
  suggesting the qPCR overstates functional retention in this pool.
- **ΔTriple (R² = −0.26 but RMS = 0.04)** — small data variance makes R²
  unreliable. The small DA-driven climb (0.07 → 0.18) likely reflects
  non-AC678 cyclase contributions (other endogenous ACs / sAC) outside
  the model scope.

## Caption draft

> **Figure 2.6b. DRD1 dose-response with per-AC siRNA isolations and
> Phase D6 model fit.** Five conditions used to identify per-AC
> enzymatic parameters (V_max,i, K_m,i, m_i, b_i for i ∈ {6, 7, 9})
> plus shared globals (b_0, γ, K_sens). WT anchors the saturating
> regime; ΔTriple anchors residual signal. Each panel shows median
> Cit/KO ratio per PE-A expression bin (viridis colorbar) versus
> dopamine concentration; error bars are SEM across replicate plates.
> Solid curves are model fits. cAMPing1 sensor parameters (y_max,
> n_sens) are LOCKED from an independent forskolin titration (R²=0.996,
> 28 wells × 4 replicates). Receptor binding parameters (K_d, n_R) are
> LOCKED from the Fig 2c DRD1 baseline operational fit. Dashed gray
> line indicates WT vehicle baseline at the highest expression bin.

## Provenance

Split from `panel_bc_DRD1_doseresponse/` 2026-05-03. The plotting
function (`plot_drd1_panel`) is lifted verbatim from
`panel_bcd_unified.py` so the visual encoding stays in sync with the
combined figure during the transition. The data caches and locked-param
JSONs are byte-identical copies — re-fits propagate by re-copying the
JSONs.

Built: 2026-05-03.
