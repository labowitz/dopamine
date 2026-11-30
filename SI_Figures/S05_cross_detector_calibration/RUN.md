# Supplementary Figure 5 — cross-detector calibration

Calibration of the cross-detector conversion sSNAP.

## Run it

```bash
cd SI_Figures/S05_cross_detector_calibration
python3 SI_Fig_cross_detector.py
```

Everything needed is in this folder. No download.

Writes: PNG SVG PDF

Typical run time: under 1 min once the raw tier is present

> **Note.** The plotted series are cached in cache/, so this runs as deposited. With the raw tier unpacked at the repository root it recomputes them and refreshes the cache. Executes vendored/step8_tagswap_upperbins.py by slicing its source at a literal marker, so do not reformat that file.
