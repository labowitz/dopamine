# _shared — canonical figure style for Fig 3

Contains `figure_style.py`, the Cell-Systems / Nature Communications style
sheet used across all panels of Figure 3 (and Figures 1, 2 as approved by
Michael).

## File

| File | Source | Purpose |
|---|---|---|
| `figure_style.py` | `Fig2_6/panel_a_qPCR/figure_style.py` | Arial 7 pt, 17.4 cm canvas, palette, colormap helpers |

Each panel subfolder also has a local copy of `figure_style.py` so the
notebooks remain independently portable (per the Fig2_6 bundle convention).
If you change the canonical style, update all per-panel copies.

## Why duplicate?

Following Fig2_6's "drop any bundle anywhere in the thesis tree" convention,
each panel must be self-contained. The canonical copy here in `_shared/`
serves as the source of truth; the per-panel copies are deliberate
duplicates for portability.
