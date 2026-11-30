# Panel B — DRD1 and DRD2 baseline dose-response curves

Single-receptor dose-response measurements in CHO-K1::cAMPinG1 for DRD1
(Gs-coupled) and DRD2 (Gi-coupled), with cells binned by surface receptor
abundance. Establishes the receptor-level scaling that Panel D will then
perturb at the transducer level.

## Files

| File | Role |
|---|---|
| `Fig3B_DRD1_DRD2_baselines.ipynb` | Notebook (copied from `Fig2_4/panel_a_doseresponse/Fig2_4a_all_receptors.ipynb`); **NEEDS TO BE SUBSET to DRD1 + DRD2 only** |
| `figure_style.py` | Canonical Cell-Systems styling (Arial 7 pt, 17.4 cm) |
| `params/Fig3B_all_receptors_source_params.json` | Original 5-receptor fit params (DRD1, DRD2, DRD3, DRD4, DRD5); used as starting point |

## Action required

The copied notebook currently renders ALL FIVE RECEPTORS (DRD1-DRD5). To
adapt for Fig 3 Panel B:
1. Restrict the receptor loop to `["DRD1", "DRD2"]`
2. Update titles and legends accordingly
3. For DRD2: use `DataGated_npy/HALO-DRD2__dopamine__baseline-siNT+forskolin/`
   (DRD2 requires 10 µM forskolin to reveal Gi inhibition; document in
   Figure 3 caption)
4. Re-save fitted params as `params/Fig3B_DRD1_DRD2_params.json` (subset
   of the source 5-receptor params)
5. Export to `Fig3B_DRD1_DRD2_baselines.svg` / `.png` (600 dpi)

## Inputs (referenced, not copied)

- `DataGated_npy/HALO-DRD1__dopamine__baseline-siNT/` (DRD1, n = 4 dates:
  Feb 6, 7, 9, 10 2026)
- `DataGated_npy/HALO-DRD2__dopamine__baseline-siNT+forskolin/` (DRD2 with
  10 µM forskolin to expose Gi inhibition)

Notebooks use the same relative path convention as Fig2_4:
```python
DATA_ROOT = "../../../DataGated_npy"   # relative to this notebook
```
Depth: `Dopamine_Paper_Folders/Figure_3_new/panel_B_DRD1_DRD2_baselines/notebook.ipynb`
→ `../../../DataGated_npy/` reaches the workspace-root DataGated_npy folder.

## Fit details (from source params)

DRD1 (from `Fig3B_all_receptors_source_params.json`):
- Kd = 2.36 µM (locked from IUPHAR median)
- Km, n, m, A, y0, ρ0 fit per cell-level bootstrap (200 iter)
- R² = 0.980

DRD2 (from source params):
- Kd = 1.77 µM (locked from IUPHAR median, DRD2 + forskolin)
- Fitted via same operational model with [Gs] effectively = forskolin
  drive

## Style parity

- DRD1 curves: orange family (per Fig 1 schematic)
- DRD2 curves: blue family (per Fig 1 schematic)
- Bin colors: viridis or quantile-based, matching Fig 2C style
- Axis: dopamine [M] on log scale, normalized cAMP on linear y-axis
