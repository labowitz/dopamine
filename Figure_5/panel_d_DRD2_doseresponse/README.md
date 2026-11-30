# Thesis Figure 2.6 — Panel d (DRD2 + 10 µM forskolin + siAC)

Self-contained portable bundle for **panel d** of thesis Figure 2.6 (=
Figure 4 panel d in the Cell Systems manuscript). DRD2 is co-expressed
with constitutive 10 µM forskolin to provide a Gs-driven cAMP plateau
that DRD2 (Gi-coupled) inhibits.

**Sized** to 8.5 × 4.49 cm (matches panel b/c heights; half-canvas width).

The all-7-condition Gi-fit validation panel (`panel_d_model_fit.*`) was
moved to `Fig2_6/SI/SI_panel_d_model_fit/` — it's diagnostic rather than
main-figure material at thesis sizing.

## What's here

```
panel_d_DRD2_doseresponse/
├── README.md
├── .gitignore
├── panel_D.ipynb                   ← thin notebook wrapper (runs the script)
├── panel_4bD_drd2_v2.{png,svg,pdf} ← pre-built outputs (PNG 600 dpi; SVG/PDF vector)
│
├── data/
│   ├── panel_4b_drd2fsk_raw.npz       TRULY RAW Cit/KO ratios. Used by left panel.
│   ├── panel_4b_drd2fsk.npz           Normalized + per-row drift-corrected. Used by right panel.
│   ├── panel_4b_meta.json             REPORTER_BG, DENOM, PE-A bin centres.
│   ├── Fig2c_DRD2_params.json         locked DRD2 receptor binding (Kd, n_R, etc.)
│   ├── phase_d6_results.json          per-AC enzymatic params from panel b.
│   ├── sensor_camping1_FSK.json       locked cAMPing1 sensor calibration.
│   ├── panel_d_gi_results.json        Gi-side fit (γ_FSK free).
│   └── panel_d_gi_results_gammaLocked.json  Gi-side fit (γ_FSK = γ_Gs locked, default).
│
└── src/
    ├── figure_style.py             Cell Systems styling (Arial 7pt) — local copy.
    ├── fit_panel_d_gi.py           Gi fit machinery (used here only for predict + fractions).
    └── panel_4bD_drd2_v2.py        Figure script.
```

## How to run

Open `panel_D.ipynb` in Jupyter / VSCode and run all cells. Outputs go next
to the notebook. Reads only the cached `data/` files — no raw flow
cytometry needed.

## What the figure shows

### Left panel — RAW Cit/KO ratio (unnormalized)

DRD2-expressing CHO cells challenged with 10 µM FSK + dopamine titration.
Curves are mean ± SEM across replicate plates of the per-(dose, high-PE-A
bin) median Cit/KO ratio.

- **WT (orange, bold)**: AC6 intact. FSK drives Cit/KO to ~14, DA-induced
  DRD2 inhibition dips it to ~9. The classic FSK-on-DRD2 inhibition window.
- **AC9 only / AC7+AC9 / Triple**: AC6 knocked down. FSK can no longer
  drive cAMP up — Cit/KO sits near instrument background (~3-5). The
  10-unit gap with WT is the **extent of forskolin-induction loss**
  caused by AC6 absence.

### Right panel — per-PE-A bin, WT vs ΔAC7 (siAC7 = AC6+AC9 only)

Each curve is normalized to its own DA=0 plateau (so baseline = 1.0).
The depth of the dip is the fractional Gi-mediated inhibition.
- **WT (warm/orange colormap)**: dips to ~0.65 — partial inhibition.
- **ΔAC7 (cool/blue colormap)**: dips to ~0.50 — **deeper inhibition**.

Colormap intensity encodes PE-A (DRD2 surface expression). At every
matched expression level, ΔAC7 dips deeper than WT. The biological reading:
removing AC7 removes the Gβγ-driven AC7 cAMP boost that normally buffers
Gi-mediated AC6 inhibition.

## Data provenance

- DRD2 raw flow data:
  - `DataGated_npy/HALO-DRD2__dopamine__baseline-siNT+forskolin/` (WT + FSK)
  - `DataGated_npy/HALO-DRD2__dopamine__siAC-knockdown+forskolin/` (siAC pools + FSK)
  - One bad-FSK plate excluded: `20260421` (siAC6+7 short-incubation, never
    plateaued).
- Channel mapping: FL1-A = Citrine (cAMP reporter), FL7-A = KO525 (volume
  reference), FL10-A = PE-A (DRD2 surface stain).
- Normalization (for right panel): `y_norm = (Cit/KO − REPORTER_BG) / DENOM`
  with REPORTER_BG ≈ 0.96 and DENOM ≈ 19.78 (FSK_CEILING − REPORTER_BG).
  Then per-row linear FSK-drift correction (per-plate, per-row) divides
  each well's signal by its own low-PE-A anchor.
- The right panel additionally normalizes to own-vehicle at DA=0 so
  inhibition depth is directly comparable across PE-A bins.

## How the raw data was extracted

Two extraction passes, both in the main project tree:

1. `Figure_4/panels/panel_4b_singles/extract_data.py` — extracts the
   normalized + drift-corrected `ratio_norm` per (cond, dose, bin) using
   `phase_a_loaders.extract_drd2fsk_per_bin`. Output:
   `panel_4b_drd2fsk.npz` — used for the right panel.

2. `Figure_4/panels/panel_4b_singles/extract_drd2_raw.py` — extracts the
   TRULY raw `ratio_median` (Cit/KO directly, no normalization, no drift
   correction). Output: `panel_4b_drd2fsk_raw.npz` — used for the left panel.

If you re-extract from raw flow (e.g. after a normalization change), copy
the resulting `panel_4b_drd2fsk*.npz` and `panel_4b_meta.json` into this
folder's `data/`.

## Caption draft

> **Figure 2.6 d. DRD2 + forskolin dose-response with siRNA-mediated AC
> perturbation.** *(Left)* Raw Cit/KO ratio (unnormalized) versus dopamine
> concentration in CHO-K1 cells expressing DRD2 with constitutive 10 µM
> forskolin to elevate cAMP. WT (intact AC6, orange) shows clear
> FSK-driven cAMP elevation that is dose-dependently inhibited by DRD2
> activation. AC6 knockdown (AC9 only, AC7+AC9, ΔTriple) collapses the
> FSK plateau to near instrument background, demonstrating that AC6
> carries essentially all of the receptor-pathway-accessible
> forskolin-stimulated activity in this cell line. Mean ± SEM across
> replicate plates of the per-bin Cit/KO median, averaged over PE-A ≥ 400
> bins. *(Right)* Per-PE-A-bin dose-response of WT (warm/orange colormap)
> vs ΔAC7 (siAC7 = AC6+AC9 only; cool/blue colormap), normalized to own
> DA=0 vehicle plateau. Colormap intensity encodes DRD2 surface expression.
> ΔAC7 consistently shows deeper Gi inhibition than WT at matched
> expression levels, consistent with loss of Gβγ-driven AC7 cAMP that
> normally buffers Gi-mediated AC6 inhibition.

## Notes

- The left panel's raw values include both biological signal AND instrument
  background (~0.96 in our flow setup). The instrument floor is plotted as
  a dashed reference.
- The "loss of FSK induction" arrow in the left panel marks the gap between
  the WT plateau (~14) and AC6-KD'd plateaus (~3-5). This is the most
  direct visualization of AC6's role as the FSK-responsive cyclase.
- Some predict-side conditions (AC9-only, AC7+AC9, Triple) had only n=1-3
  replicate plates — error bars on those points are SEM where computable,
  zero where n=1.

Built: 2026-05-02.
