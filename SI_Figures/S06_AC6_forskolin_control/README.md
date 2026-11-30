# Figure S5 — AC6 is the sole forskolin-responsive adenylyl cyclase

Built 2026-06-11. Supports the Fig 5 text ("AC6 is the sole forskolin-responsive isoform")
and underpins the DRD2 Gαi-inhibition assay (Fig 5D), which operates off a forskolin baseline.

## What it shows
Single panel: DRD2 dopamine dose-response against a 10 µM forskolin baseline in the AC6-knockdown
context (siAC6 = AC7+AC9 remaining), binned/colored by surface DRD2 abundance (PE-A ≥ 400). The
forskolin response is **flat at ~0.17 of the ceiling across every dopamine dose and every DRD2
bin** — AC7 and AC9 are present but do not respond to forskolin, identifying AC6 as the sole
forskolin-responsive isoform. (WT, which shows the responsive forskolin baseline + DRD2
inhibition, is already in main Fig 5D, so it is not repeated here.)

## Style / layout
Matches a Figure 5D sub-panel (Gαi-blue background, viridis PE-A binning, single dose-response
panel). Dashed line = forskolin ceiling (normalized 1.0).

## Normalization (important)
Absolute scale: `y = (Cit/KO − reporter_bg) / (FSK_ceiling − reporter_bg)`, 0 = reporter
background, 1 = forskolin ceiling. This differs deliberately from Fig 5D, which normalizes each
bin to its own zero-dopamine baseline — that per-bin normalization (and the per-row FSK-drift
correction) would rescale a flat low ΔAC6 baseline back to 1.0 and **hide** the effect. Here we
use the raw, uncorrected per-(cond,dose,bin) medians so the flatness is visible.

## Data + reproduce
Source: `Fig2_6/panel_d_DRD2_doseresponse/data/panel_4b_drd2fsk_raw_v3.npz` (raw Cit/KO medians +
SEMs; the AC-context DRD2+forskolin extraction). `DENOM = 20.74 − reporter_bg`.
```bash
python render_S06_AC6_forskolin.py   # writes SI_AC6_forskolin.{png,svg}
```

## Files
- `SI_AC6_forskolin.{png,svg}` — the figure
- `render_S06_AC6_forskolin.py` — renderer

This figure = Fig. S5. Resolves the Fig 5 text cross-ref "(Fig. SX / removing AC6 eliminates
forskolin responses)" → Fig. S5.
