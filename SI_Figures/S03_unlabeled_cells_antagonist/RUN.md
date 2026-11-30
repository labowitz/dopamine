# Supplementary Figure 3 — apparently unlabeled cells

The weak response of apparently unlabeled cells is HALO-DRD1-mediated.

## Run it

```bash
cd SI_Figures/S03_unlabeled_cells_antagonist
python3 -I analyze.py && python3 -I make_untransfected_antagonist_figure.py
```

Everything needed is in this folder. No download.

Writes: PNG SVG PDF and the per-bin tables

Typical run time: not measured

> **Note.** The per-well arrays ship in data/, so this runs as deposited. Re-run extract_data.py only to rebuild them from the gated tier.
