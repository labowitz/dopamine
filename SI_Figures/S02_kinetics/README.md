# SI Figure — DRD1 kinetics (100 µM dopamine)

Three-panel SI figure for the multiplexed assay introduced in Figure 2.3.
Demonstrates that response speed (initial rate of cAMP accumulation) scales
monotonically with HALO-DRD1 surface density, supporting the receptor-density
binning convention used throughout Figures 2.4–2.6.

## Outputs

| File | Use |
|---|---|
| `SI_kinetics_DRD1.svg` | publication-ready vector (Affinity-compatible) |
| `SI_kinetics_DRD1.pdf` | vector PDF for direct use in the thesis |
| `SI_kinetics_DRD1.png` | raster preview |

## Panels

- **A. Response kinetics.** cAMP signal (Cit/KO ratio) vs. time, 0–400 s.
  One trace per HALO-DRD1 surface-density quantile; eight quantiles total
  with the GnBu colormap (light = low expression, dark = high). Smoothing:
  10 s rolling median in 1 s bins.
- **B. Expression gates.** Histogram of HALO-DRD1 surface intensity
  (log₁₀ PE-A) banded by quantile, using the same colors as panel A so
  the reader can map any kinetic trace back to its expression range.
- **C. Response velocity.** Initial rate per quantile gate (Q3–Q8),
  computed as the slope of a linear fit on the 0–80 s portion of each
  smoothed trace. Q1 and Q2 are omitted because their kinetic traces
  are flat (no measurable response in the lowest-expressing cells).

## Inputs

- `THESIS_ROOT/DataGated_npy/HALO-DRD1__dopamine__kinetics-100uM/`
  - `A1_HALO-DRD1_None_dopamine_1e-4_kinetics_20251124.npy` (~73 MB)
  - `A2_HALO-DRD1_None_dopamine_1e-4_kinetics_20251124.npy` (~58 MB)
  - `A3_HALO-DRD1_None_dopamine_1e-4_kinetics_20251124.npy` (~68 MB)

These are gated single-cell `.npy` files exported by the standard flow-gating
pipeline. Channel mapping (cytometer-native ↔ figure name):

| Cytometer (in `.npy`) | Figure label | Role |
|---|---|---|
| `FL1-A` | Citrine FITC-A | cAMPing1 sensor (Cit) |
| `FL7-A` | KO525-A | cAMPing1 reference (KO) |
| `FL10-A` | PE-A | HALO surface stain |

Wells were acquired sequentially. The script zeros each well's clock to its
first event, then offsets each well's clock by the cumulative duration of
prior wells (plus a 5 s gap) to produce a single continuous timeline.

## Settings

- Canvas: 17.4 cm × 5.5 cm (full SI text width).
- Font: Arial 7 pt for all text (forced via `mpl.rcParams` after
  `apply_style()`).
- Quantile gates: 8 (Q1–Q8) on HALO PE-A; metric panel uses Q3–Q8.
- Initial-rate window: 0–80 s (linear fit on smoothed trace).
- Smoothing: 10 s rolling median (1 s bins).
- Total events processed: 1,770,189 across 3 wells.

## Computed initial rates (from the current data)

| Gate | Initial rate (Cit/KO  s⁻¹) |
|---|---|
| Q3 | 0.0113 |
| Q4 | 0.0354 |
| Q5 | 0.0634 |
| Q6 | 0.0800 |
| Q7 | 0.0864 |
| Q8 | 0.1138 |

A roughly 10-fold span in initial rate from Q3 to Q8 corresponds to a
~3-decade span in HALO surface density.

## How to regenerate

```bash
cd Fig2_3/SI/SI_kinetics_DRD1
python SI_kinetics_DRD1.py
```

`SI_kinetics_DRD1.{svg,pdf,png}` is overwritten in place. The notebook
`SI_kinetics_DRD1.ipynb` runs the same code in 11 cells with markdown
explanations between sections, if you prefer interactive iteration.

## Provenance

This figure is extracted from cell 10 of the original exploratory notebook
`forskolin_kinetic.ipynb` (the experiment was misnamed "forskolin" in
the original notebook but is in fact a dopamine kinetic — the in-panel
annotation has always read "100 µM Dopamine"). The original notebook's
hard-coded data path `/Users/jangregrowicz/Documents/PhD/Exp_20251124_1_DRD1_kinetics`
was replaced with a path under the project's `DataGated_npy/` so the
analysis runs from a clean checkout. The source notebook and the
original raw-data folder are now archived at
`Fig2_3/archive/forskolin_kinetic.ipynb` and
`Fig2_3/archive/Exp_20251124_1_DRD1_kinetics/` respectively, with a
README describing what each item was superseded by.

## Suggested SI caption

> **Figure SX. Response kinetics scale with HALO-DRD1 surface density.**
> CHO-K1::cAMPinG1 cells transiently expressing HALO-DRD1 mRNA were
> stimulated with 100 µM dopamine and continuously monitored on the
> CytoFlex S for 400 s (three sequentially acquired wells, total
> n = 1,770,189 single-cell events).
>
> **(A)** Per-quantile median cAMP signal (Cit/KO ratio) versus time.
> HALO-DRD1 surface intensity (PE-A channel) was partitioned into eight
> quantile gates (Q1–Q8); each trace is the median of cells in that gate
> across 1 s bins, smoothed with a 10 s rolling median. Color encodes
> quantile, light to dark. The reporter background (~3.5 Cit/KO) and the
> forskolin-saturated ceiling (~22.0 Cit/KO) bracket the signal.
>
> **(B)** Histogram of log₁₀ HALO-DRD1 surface intensity, banded by
> quantile gate using the same colors as panel A.
>
> **(C)** Initial response velocity for the upper six quantile gates
> (Q3–Q8), computed as the slope of a linear fit on the 0–80 s window of
> each smoothed trace. Initial rate scales monotonically with HALO-DRD1
> density and spans roughly an order of magnitude across the population.
> Q1 and Q2 are omitted because their traces are indistinguishable from
> reporter baseline.
