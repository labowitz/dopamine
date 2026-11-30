# Caption for the cross-detector calibration figure
# Number not yet assigned; placeholder [SX-CAL].

---

**Figure [SX-CAL]. Calibration of the cross-detector conversion *s*_SNAP.**

**(a)** Tag-swap calibration. CHO-K1::cAMPinG1 cells co-expressing DRD1 and DRD2 in both tag
orientations, SNAP-DRD1 with HALO-DRD2 (left) and HALO-DRD1 with SNAP-DRD2 (right), on the same
plate on the same day (n = 2 independent plates). Both orientations are shown at
10 µM dopamine, binned on a common log-spaced (DRD1, DRD2) grid in PE-equivalent units with
*s*_SNAP = 3.48. Color is the per-bin median Citrine/KO525 ratio, averaged across wells, without
normalization, operational model or fitted parameters. Cells were included where raw AF647
exceeded 500 units; because AF647 reports DRD1 in one orientation and DRD2 in the other, this
cell-level cut removes low-DRD1 bins on the left and low-DRD2 bins on the right. **Grey squares
denote bins excluded from the comparison**: the threshold removes low-DRD1 bins in the left
orientation and low-DRD2 bins in the right, and the lowest two bins on both axes fall below it in
both orientations. The 16 bins shared across orientations, outlined in red, determine the
estimate. *s*_SNAP is the value at which the signed mismatch between orientations changes sign,
3.48 (range 3.0 to 4.5; Methods).

**(b)** Independent calibration by potency superposition. DRD1 was expressed with each
tag in turn and the per-bin dose-response fitted for EC50 by interpolation of the half-maximal
crossing. **Each color is an independent biological replicate** (n = 4). Filled circles with solid
lines, HALO-DRD1 in the PE channel; open
squares with dashed lines, SNAP-DRD1 in the APC channel scaled by the *s*_SNAP fitted for that
replicate. Shading marks the common expression window, 200 to 5,000 PE-equivalent units, over
which the shift was fitted so that replicates covering different expression ranges are compared
over matched abundance. Per-replicate values are 3.54, 2.17, 2.91 and 3.87 (geometric mean 3.0).

**(c)** Sensitivity of the Figure 4 model comparison to *s*_SNAP. Additive model, Gαs and Gαi
converging independently on a homogeneous cyclase pool (no free parameters); cooperative model,
additive with one free parameter for receptor-level synergy between DRD1 and DRD2; composition
model, Gαi acting only on AC6, weighted by the measured AC6 transcript fraction, with AC7 and AC9
contributing unmodified (no free parameters). ΔAICc is the difference in sample-size-corrected
Akaike information criterion, positive values favoring the composition model. Shaded row,
*s*_SNAP = 3.48 as used throughout.

---

# NOT part of the caption. Notes for assembly.

- Panel a deliberately shows a single dopamine concentration. The two orientations differ by
  about 2 Citrine/KO525 units at zero dopamine and 0.08 at 10 µM, a baseline difference between
  the two construct pairs rather than a scaling error; pooling doses carries that offset into the
  display. Excluding zero dopamine from the estimator shifts the result from 3.49 to 3.55.
  for the RNA-seq knockdown figure.
- If length must be cut, panel c's model definitions can be replaced by a pointer to the Figure 4
  caption, where the same three models are defined.
