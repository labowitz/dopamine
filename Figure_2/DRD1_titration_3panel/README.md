# Figure 2 — HALO-DRD1 single-cell dopamine titration (3-panel)

Three-panel descriptive view of HALO-DRD1 cAMP response to dopamine,
exposed by the project's single-cell flow cytometry assay (cAMPing1
reporter, Cit/KO ratiometric readout). Each PE-A bin is treated as a
discrete sample of cells with a specific surface receptor abundance,
and the cAMP response is read out per (bin × dopamine concentration).

This bundle is intended as the lead descriptive panel for the paper's
**Figure 2**, before any model fitting is introduced.

## What the panels show

```
┌───────────────────────────┬───────────────────────────────┬─────────────────────────────────┐
│ a  Receptor expression    │ b  Dose-response              │ c  Expression-response          │
│                           │    (per expression bin)       │    (per dopamine dose)          │
│                           │                               │                                 │
│ HALO-DRD1 surface         │ Normalized cAMP response      │ Normalized cAMP response        │
│ histogram (log₁₀ PE-A),   │ vs dopamine, one line per     │ vs log₁₀ PE-A, one line per     │
│ bars coloured by analysis │ PE-A bin (viridis low → high  │ dopamine dose (Purples ramp     │
│ bin (viridis); PBS        │ expression).                  │ 0 → 100 µM); discrete colorbar. │
│ untransfected overlay     │                               │                                 │
│ in pink.                  │                               │                                 │
└───────────────────────────┴───────────────────────────────┴─────────────────────────────────┘
```

- **a — Receptor expression.** Pooled log₁₀(PE-A) histogram across the
  full data range (80 bars). Each bar is coloured according to its
  position on the viridis ramp that the analysis bins occupy.
  PBS-only (untransfected CHO) overlay shown in pink, scaled so its
  peak sits at ~60 % of the main histogram for readability.
- **b — Dose-response per expression bin.** Median Cit/KO ratio per
  (concentration × PE-A bin), averaged across dates, then divided by
  the dataset maximum (max ≈ 21 raw Cit/KO units). 60 PE-A bins → 60
  overlaid traces, low PE-A dark, high PE-A bright yellow. Points are
  connected only — no model fits.
- **c — Expression-response per dopamine dose.** Same data
  re-projected: for each of the seven dopamine doses (0 → 100 µM),
  one line traversing the PE-A axis. Colour maps dose to a discrete
  Purples ramp (palest = 0 [DA], deepest = 100 µM). The x-axis is
  trimmed to the populated bin range; both response panels share the
  same y-axis (zoomed to just below the data minimum so the rising
  region of every curve fills the panel).

## Data and pipeline

| Slot | Source |
|---|---|
| HALO-DRD1 baseline expression + Cit/KO response | `DataGated_npy/HALO-DRD1__dopamine__baseline/` and `HALO-DRD1__dopamine__baseline-siNT/`, **old batch only** (dates Feb 6, 7, 9, 10 — 2026). 28 files × 7 dopamine concentrations × 4 dates. |
| PBS untransfected control | `DataGated_npy/control__PBS/`. ~174 k cells used for the pink overlay. |
| Gating, channel parsing | `_shared/src/qc_diagnostics.py :: load_and_gate()`. |
| Figure style (Arial 7 pt, COLOR_GS, BG_GS wash, etc.) | `_shared/figure_style.py :: apply_style()`. |

**Why old batch?** Matches the data underlying thesis Fig 2.4
(Fig2b in the scripts) — the cross-receptor comparison batch. The
new-batch (post-Feb 14 2026) version of this panel is preserved at
`archive/DRD1_titration_3panel_NEW_BATCH.{py,png,svg}` for reference.

**Per-bin response calculation.** For each file (=date × concentration),
cells are gated, log-binned by PE-A (60 bins from 1st–99th percentile),
and the median Cit/KO ratio is taken per bin (requiring ≥25 cells per
bin per file). These per-file bin medians are then averaged across the
4 dates. The full response matrix is finally divided by its global max
so both response panels read off a [≈0.2, 1.0] axis.

## Design choices

- **Viridis for bins (left + middle), Purples for doses (right).**
  Two semantically different gradients keep the panels visually
  distinct. Purples reads cleanly against the Gαs-orange (BG_GS)
  background wash, with no clash against the DRD2-blue (Gαi)
  convention used elsewhere in the project.
- **DRD1 (Gαs) orange wash on every axes** — consistent with the
  Fig 2.4c convention for flagging Gαs panels.
- **Discrete dopamine colorbar.** One swatch per concentration
  including 0 [DA] (palest violet). Labelled `0`, `10⁻⁹`, …, `10⁻⁴`.
- **Histogram extends to log₁₀ PE-A ≈ 6** so the full HALO-DRD1
  distribution is visible alongside the PBS untransfected baseline.
- **Right-panel x-axis tightened** to only the PE-A range that
  contains data (no empty stretch toward log₁₀ = 6).
- **Y-axis tightened to just below the minimum normalized response**
  (≈ 0.20) so the rising region of every curve fills the panel.

## Files

| File | Role |
|---|---|
| `Fig2_DRD1_titration_3panel.py` | Reproducible script — load → gate → bin → render |
| `Fig2_DRD1_titration_3panel.ipynb` | Cell-segmented notebook copy of the script |
| `Fig2_DRD1_titration_3panel.png` | Final raster (300 dpi) |
| `Fig2_DRD1_titration_3panel.svg` | Final vector |
| `README.md` | This file |
| `archive/DRD1_titration_3panel_NEW_BATCH.*` | Earlier new-batch (post-Feb 14 2026) version, kept for reference |

## Reproducing

```bash
cd Dopamine_Paper_Folders/Figure_2/DRD1_titration_3panel
python Fig2_DRD1_titration_3panel.py
```

The script writes `Fig2_DRD1_titration_3panel.{png,svg}` next to
itself and prints a one-line summary (dataset max, response-min, bin
counts).

## Methods reference

The single-cell assay, gating, and Cit/KO normalization convention
are documented in thesis §2.8.4 ("Quantification and Statistical
Analysis") and in `docs/QC_AND_NORMALIZATION.txt`. The PE-A binning
strategy and the choice of old-batch DRD1 data follow the canonical
Fig 2.4 / Fig2b workflow described in `docs/MODEL_PARAMETERS.txt`.

## Design history

- v1 (2026-05): initial three-panel using new-batch data; archived.
- v2 (2026-05): switched to old-batch data (matches thesis Fig 2.4);
  histogram moved to left; bin count bumped 30 → 60 for finer
  expression-response resolution; switched dose colormap from YlOrBr
  to Purples for higher contrast against the BG_GS orange wash;
  Cit/KO response normalized to dataset maximum so both response
  panels share a 0 – 1 axis; "Untransfected" replaced
  "Untransfected (PBS)" in the legend.
