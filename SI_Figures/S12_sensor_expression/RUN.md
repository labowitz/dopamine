# Supplementary Figure 12 — sensor expression

Biosensor concentration does not explain receptor-dependent scaling.

## Run it

```bash
cd SI_Figures/S12_sensor_expression
python3 make_sensor_expression_figure.py
```

Everything needed is in this folder. No download.

Writes: figures/sensor_expression.{png,svg,pdf}

Typical run time: under 1 min

> **Note.** Self-contained: the 21 MB of per-well .npz it reads now ships in data/, and results/ holds the five result tables. Both subfolders were missing from the deposit until 26 Nov 2026, so the script could not run. Verified pixel-identical to the shipped figure.
