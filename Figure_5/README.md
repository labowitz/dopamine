# Figure 5 — Adenylyl cyclase composition shapes combinatorial dopamine integration

AC isoform knockdowns: single-AC dose-response fits and combinatorial AC-KD with receptor
co-expression. **All reproducibility code here was assembled from thesis Fig 2.6.**

## Panels
- **A** qPCR characterization of CHO-K1 AC isoforms — `panel_a_qPCR/panel_4a_qpcr.ipynb`.
- **B** DRD1 per-AC dose-response fit — `panel_b_DRD1_perAC_fit/panel_B.ipynb` (also `panel_bc_DRD1_doseresponse/`).
- **C** DRD1 dual-AC (doubles) predictions — `panel_c_DRD1_doubles_predict/panel_C.ipynb`.
- **D** DRD2 dose-response per-AC fit (Gαi inhibition) — `panel_d_DRD2_doseresponse/panel_D.ipynb`.
- **E** Full DRD1 + DRD2 combinatorial AC prediction — `panel_e_combo_predict/panel_E.ipynb`.
- `sensitivity/` — per-AC joint-fit profile likelihood (source for SI S8).

Composite: `Fig5_complete_revisions_export.{png,svg}` (the published assembly). Fit values → Table S3.

Data: reads AC-knockdown condition folders from `DataGated_npy/` (shipped separately).
Canonical fit JSONs live in each `panel_*/data/`.
