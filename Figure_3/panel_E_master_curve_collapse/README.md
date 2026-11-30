# Panel E — Master-curve collapse

All DRD1 dose-response data (siNT + siGNAS) collapsed onto a single
S(D) curve when plotted against the composite drive
D = τ · [Gs] · ρ([DA]). The visual demonstration that one scalar [Gs] per
condition is sufficient to absorb the transducer perturbation. Together
with Panel D, completes the Km-only scaling argument.

## Files

| File | Role |
|---|---|
| `Fig3E_master_curve_collapse.ipynb` | Notebook (copied from same source as Panel D: `Fig2_4/panel_bc_DRD1_Gs_perturbation/Fig2_4bc_DRD1_Gs_perturbation.ipynb`) |
| `figure_style.py` | Canonical Cell-Systems styling |
| `params/Fig3E_master_curve_params.json` | Shared receptor params + per-condition [Gs] (same JSON as Panel D) |

## Action required

The copied notebook produces BOTH Panel D (curves) and Panel E (collapse)
in the original Fig 2.4 b+c layout. For Panel E:
- Render only the right subpanel (master-curve collapse on log-x)
- Export as `Fig3E_master_curve_collapse.svg` / `.png`

Notebook source is identical to `panel_D_DRD1_siGNAS_curves/`; the two
panels share data and fits but render different views.

## Plot

- X-axis: composite drive D = τ · [Gs] · ρ([DA]) on log scale
- Y-axis: normalized signal fraction S = (y − y0) / A on linear scale
- All conditions (siNT, siGNAS 33 nM, siGNAS 1 nM) collapse onto one
  sigmoid, demonstrating Km-only scaling
- One master sigmoid line overlaid on all collapsed points

## Style parity

Match Panel D's color encoding (siNT darker, siGNAS lighter or distinct
hue). Same Arial 7 pt convention.
