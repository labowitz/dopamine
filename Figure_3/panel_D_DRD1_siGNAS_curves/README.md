# Panel D — DRD1 + siGNAS dose-response curves

DRD1 dose-response curves binned by surface receptor abundance under
siGNAS-mediated knockdown of Gαs (siNT vs siGNAS 33 nM, possibly with
1 nM as a graded perturbation). Sets up the Km-only scaling argument
completed in Panel E (master-curve collapse).

## Files

| File | Role |
|---|---|
| `Fig3D_DRD1_siGNAS.ipynb` | Notebook (copied from `Fig2_4/panel_bc_DRD1_Gs_perturbation/Fig2_4bc_DRD1_Gs_perturbation.ipynb`) |
| `figure_style.py` | Canonical Cell-Systems styling |
| `params/Fig3D_DRD1_siGNAS_params.json` | Locked fit params (shared receptor params + per-condition [Gs]) |

## Action required

The copied notebook produces BOTH the perturbation curves (this panel)
AND the master-curve collapse (now Panel E). For Panel D specifically:
- Render only the LEFT subpanel from the original Fig 2.4 b+c layout
  (per-bin dose-response curves under siNT vs siGNAS)
- Export as `Fig3D_DRD1_siGNAS_curves.svg` / `.png`

The right subpanel (master-curve collapse) lives in
`panel_E_master_curve_collapse/`. Both panels share the same notebook
source and locked params; only the rendering differs.

## Inputs (referenced, not copied)

- `DataGated_npy/HALO-DRD1__dopamine__baseline-siNT/` (WT/siNT,
  n = 7 dates: Feb 27 to Apr 9 2026)
- `DataGated_npy/HALO-DRD1__dopamine__siGNAS/` (siGNAS at 33 nM and 1 nM)

Relative path from this notebook:
```python
DATA_ROOT = "../../../DataGated_npy"
```

## Fit details (from `Fig3D_DRD1_siGNAS_params.json`)

- Operational model with Km-only scaling: receptor-intrinsic params (n, m,
  Km, A, y0, ρ0) shared across siNT and siGNAS conditions
- Per-condition [Gs] is the single rescaling parameter:
  - siNT: [Gs] = 1.0 (anchor)
  - siGNAS 33 nM: [Gs] ≈ 0.21
  - siGNAS 1 nM:  [Gs] ≈ 0.5
- Baseline fit R² = 0.967
- ΔAIC favors Km-only over both-scale (Kd + Km) by ~30 → strongly supports
  the collision-coupling derivation that [Gs] enters as a Km rescale
- Bootstrap 95% CI on functional [Gs]: tight (see params JSON)

## Style parity

- Color encoding: siNT in darker shade, siGNAS curves in progressively
  lighter shades (or distinct hues) to convey graded perturbation
- Same per-bin layout as Fig 2C and Fig 3B
- Master-curve collapse (if kept as subpanel): log-x axis for composite
  drive D = τ · [Gs] · ρ([DA]), normalized signal fraction S on linear y

## Note on Gαs protein turnover

because Gαs protein turnover is slower than mRNA, the fitted functional
[Gs] (~0.21) is expected to be HIGHER than the qPCR-measured mRNA
knockdown (~0.09 = 91% KD). This is biologically consistent and worth
acknowledging in the Discussion or methods.
