# Figure 2 — Single-cell quantification of surface receptor abundance and dopamine-evoked cAMP

Establishes the single-cell flow assay on CHO-K1::cAMPinG1.

## Panels
- **A** Experimental workflow schematic — `panel_A_workflow/` (assay grid: `assay_readout_dense_grid_10x10.py`; source: thesis Fig 2.3).
- **B** HALO-DRD1 surface-expression histogram — `DRD1_titration_3panel/`.
- **C** DRD1-binned dopamine dose-response — `DRD1_titration_3panel/`.
- **D** cAMP vs surface DRD1 at fixed dopamine — `DRD1_titration_3panel/`.

Composite: `Fig2_version2_paper.{png,svg}` (the published assembly; editable: `Fig2_canvas.afdesign`).

Data: reads DRD1 baseline condition folders from `DataGated_npy/` (shipped separately).

> ⚠ Confirm which notebook in `DRD1_titration_3panel/` generates panels B–D.
