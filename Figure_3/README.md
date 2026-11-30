# Figure 3 (Nature Communications submission) — Receptor abundance and G-protein availability independently regulate dopamine signal transduction

Self-contained working folder for **Figure 3** of the Nature Communications
manuscript. Builds on the assay established in Figure 2 and demonstrates that
the dopamine response is jointly controlled by surface receptor abundance and
transducer availability, with Gs perturbation collapsing the response via
Km-only scaling.

This folder follows the Fig2_6 panel-by-panel bundle convention: each panel
gets its own subfolder containing a notebook, `figure_style.py`, locked-param
JSON, and cached/referenced data. Each subfolder is independently portable.

## Scope (decided 2026-05-28 → 2026-05-31)

Removed from earlier (thesis Fig 2.4) version:
- DRD3, DRD4, DRD5 dose-response curves → moved to SI (DRD3 has wide CIs;
  cross-subtype showcase distracts from the integration narrative)
- Operational model schematic → moved to SI (the full architecture lives in
  Appendix 1; main figure stays data-forward in the established Fig 2 style)

Kept in main:
- Perturbation schematic (siGNAS arrow on CHO-K1::cAMPinG1 + DRD1 cartoon)
- DRD1 and DRD2 baseline dose-response curves (binned by surface receptor,
  Fig 2 style)
- qPCR validation of siGNAS knockdown (simple bar plot)
- DRD1 + siGNAS dose-response curves (per-bin)
- Master-curve collapse onto a single S(D) sigmoid

Design rationale: "Better to trim than overload."
Style parity with Fig 1 + Fig 2, both of which Michael has approved.

## Panels

| Panel | Folder | Notebook |
|---|---|---|
| **A** Perturbation schematic | `panel_A_schematic/` | Jan draws in Affinity Designer |
| **B** DRD1 + DRD2 baseline dose-response | `panel_B_DRD1_DRD2_baselines/` | `Fig3B_DRD1_DRD2_baselines.ipynb` |
| ~~C qPCR validation of siGNAS~~ | **MOVED 2026-06-10 → `../Figure_5/GNAS_qPCR/`** (docx treats it as SI) | — |
| **D** DRD1 + siGNAS dose-response curves | `panel_D_DRD1_siGNAS_curves/` | `Fig3D_DRD1_siGNAS.ipynb` |
| **E** Master-curve collapse | `panel_E_master_curve_collapse/` | `Fig3E_master_curve_collapse.ipynb` |

Panels D and E share the same source notebook (`Fig2_4/panel_bc_...`)
and the same locked-param JSON. The notebook produces both views; each
panel folder renders one side of the original Fig 2.4 b+c layout.

DRD2-only data is included in Panel B (not as its own panel) so that
Figure 4 (DRD1/DRD2 co-expression) can reference both single-receptor
baselines without re-establishing them. DRD2 baseline uses the
`+forskolin` DataGated folder since DRD2-alone needs forskolin to
reveal Gi inhibition (the existing data already accommodates this).

DRD2 + forskolin / PTX (Gi-side perturbation) is intentionally NOT here.
It pairs naturally with the AC isoform story in Figure 5, where the Gi
mechanism becomes visible.

## Source bundles (where the data came from)

- **Panels B, D, E** derive from `Fig2_4/panel_a_doseresponse/` and
  `Fig2_4/panel_bc_DRD1_Gs_perturbation/`. The notebooks were copied; for
  Panel B, the notebook needs to be subset to DRD1 + DRD2 only (it currently
  renders all five receptors). Panels D and E share the same source notebook.
- **Panel C** derives from `Fig2_6/panel_a_qPCR/`. The pipeline notebook
  (`qPCR_analysis.ipynb`) currently EXCLUDES Run 3 (GNAS titration) and
  doesn't extract siGNAS validation data. Run 3 raw data is copied here;
  see `panel_C_qPCR_siGNAS_validation/README.md` for the extraction TODO.
  The AC-knockdown CSVs (`all_kd_fold_changes.csv`, `kd_summary_stats.csv`)
  are intentionally kept here even though they don't contain the siGNAS
  validation rows directly: they serve as off-target controls
  (siGNAS does not affect AC isoform expression, and vice versa).
- **Style** (`figure_style.py`) is the canonical Cell-Systems / Nature
  Communications style copied from `Fig2_6/panel_a_qPCR/figure_style.py`
  (Arial 7pt, 17.4 cm canvas). Michael-approved via Fig 1 + Fig 2.

## Raw data references

Notebooks resolve DataGated_npy paths relative to the workspace root. As
long as this folder lives under `Dopamine_Paper_Folders/` and the workspace
root contains `DataGated_npy/`, the notebooks will run without
modification.

Relevant DataGated folders:
- `HALO-DRD1__dopamine__baseline-siNT/` → DRD1 baseline
- `HALO-DRD2__dopamine__baseline-siNT+forskolin/` → DRD2 baseline
  (DRD2 is measured with 10 µM forskolin to reveal Gi inhibition; note this
  in the Panel B caption)
- `HALO-DRD1__dopamine__siGNAS/` → siGNAS at 33 nM and 1 nM
- `HALO-DRD1__dopamine__siGNAS-titration/` → finer siGNAS titration (SI)

## Style parity checklist

- Arial 7 pt, single-column width 8.7 cm (or 17.4 cm full-width)
- Color palette matches Fig 2 (DRD1 = orange, DRD2 = blue, per the Fig 1
  schematic)
- Panel labels (A, B, C, D, E) in Arial 8 pt bold, top-left of each panel
- All svgs exported via `figure_style.py` settings; final assembly in
  `canvas/Fig3_canvas.afdesign` (Jan creates)

## Regeneration order

1. `panel_B_DRD1_DRD2_baselines/Fig3B_DRD1_DRD2_baselines.ipynb` →
   produces `Fig3B.svg`
2. `panel_C_qPCR_siGNAS_validation/Fig3C_qPCR_siGNAS.ipynb` →
   produces `Fig3C.svg` (after siGNAS extraction TODO is resolved)
3. `panel_D_DRD1_siGNAS_curves/Fig3D_DRD1_siGNAS.ipynb` →
   produces `Fig3D.svg` (left subpanel of original Fig 2.4 b+c)
4. `panel_E_master_curve_collapse/Fig3E_master_curve_collapse.ipynb` →
   produces `Fig3E.svg` (right subpanel of original Fig 2.4 b+c)
5. Composite in Affinity Designer with `panel_A_schematic/` artwork →
   `canvas/Fig3_canvas.afdesign` → export `Fig3_paper_complete.{svg,png}`
