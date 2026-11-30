
## The comment, verbatim and complete (900 characters)

> 2. The experimental design used to analyze DRD2 activation is somewhat concerning. According to Fig. 2A and the Methods section, the cAMP baseline is elevated using forskolin (FSK) to measure DRD2-mediated responses, which is a common approach. However, the Methods section states that FSK is added after dopamine stimulation rather than before, as is typically done. The rationale for first stimulating the cells with dopamine and subsequently elevating cAMP levels is unclear. Adding dopamine prior to FSK could affect the final response due to receptor desensitization or other time-dependent processes. It is also unclear whether dopamine remains present when the FSK-containing buffer is added. Additionally, was ascorbic acid included in the buffers to prevent dopamine oxidation? If not, the effective dopamine concentration may have been lower than assumed, potentially affecting the results.

Four distinct questions: the rationale for the order, whether the order itself distorts the response, whether dopamine is still present when forskolin arrives, and whether ascorbate was used.

---

## Part 1 — order of addition

**Status: answered by protocol citation and mechanism. Optional experiment pending.**

The order is the standard one. The Promega GloSensor cAMP Assay Technical Manual, section 3.A, "Gi-Coupled Receptors", specifies agonist pre-incubation for 5 to 10 minutes, then a fixed forskolin concentration added to all wells, then measurement. Our 10 µM forskolin also sits within the 0.1 to 10 µM range the same protocol calls typical and matches its recommended positive control.

Two supporting arguments:

1. **Kinetics.** Forskolin acts on the cyclase directly; dopamine acts through DRD2 then Gαi, a slower cascade. Simultaneous addition would let the fast arm reach the enzyme before receptor-driven inhibition is established, so the result would partly report which input arrived first. Pre-incubating dopamine lets the receptor arm reach steady state (Fig. S2) before forskolin arrives.
2. **IBMX.** With phosphodiesterase blocked, cAMP accumulates and the only route down is degradation. Forskolin-first would ask whether Gαi can drain an already-full pool, which an accumulation readout cannot report.

**Dopamine remains present.** Forskolin is spiked into the well; the medium is not exchanged.

**Optional experiment**, designed but not run. `figures/forskolin_order_mockup.png` is a **mock-up with invented values**, not data. Design: arm A dopamine t=0 / forskolin t=5 / read t=10; arm B reversed; matched total exposure; forskolin-alone control within each arm; gate on high-DRD2 bins rather than the population mean; 100 µM dopamine; forskolin titration 0.1 to 10 µM; n ≥ 3 dates.

### Manuscript changes already applied

---

## Part 2 — ascorbic acid

**Status: answered with data.**

Ascorbate was **not** routinely included. The honest answer is therefore not "yes we used it" but "we did not, and we tested whether it matters".

### Result

| | |
|---|---|
| Pooled EC50 ratio, no ascorbate / +200 µM ascorbate | **0.88** (8 matched PE bins) |
| Plate 20260929 | 1.01 (n = 4 bins) |
| Plate 20261012 | 0.77 (n = 4 bins) |
| Amplitude ratio | 0.96 ± 0.06 |

Oxidation would lower the effective dopamine concentration and shift the no-ascorbate curves **right**, giving a ratio above 1. The observed ratio is slightly below 1, the two plates disagree in direction, and maximal response is unchanged.

**Do not quote a CI over bins.** Bins within a plate share wells and cells and are not independent. At the independent level, the plate, n = 2.

Defensible claim: *any effect of ascorbate is smaller than the variation between independent transfections, and what difference exists runs opposite to the oxidation hypothesis.*

### Concentration justification

200 µM follows Han & Cohen 1996, Neurochem Int, which uses 200 µM ascorbate in cell culture as "an agent that suppresses the autoxidation of L-DOPA and dopamine". doi:10.1016/s0197-0186(96)00029-0

A 200 mM arm was also run (Exp_20261007, two paired replicates) and **substantially reduced dopamine potency**. Measured, in the receptor bins where the curve is well determined:

| PE bin | rep 1 | rep 2 |
|---|---|---|
| 573–1,716 | 6.8× | 6.1× |
| 1,716–6,113 | 3.6× | 7.7× |
| 6,113–21,011 | 5.1× | 4.6× |

Right-shift in dopamine EC50. The two lowest bins show no shift but barely respond, so their EC50 is unreliable; including them drops the geometric mean to 2.7-fold. Basal Cit/KO falls to **0.72** of control, so 200 mM also depresses resting cAMP by roughly 28%. Response amplitude falls only to 0.91, so the effect is on potency and baseline rather than on the maximum.

This plate is excluded from the 200 µM analysis.

### Data and replicate structure

Two dates, three transfections, two paired comparisons.

| plate | +200 µM | no ascorbate | note |
|---|---|---|---|
| Exp_20260929 | row C | row D | one transfection split across rows; receptor levels matched |
| Exp_20261012 | row E | row F | two separate transfections; median PE ~3,350 vs ~4,550, controlled by binning |
| Exp_20261007 | — | novitC ×2 | only a 200 mM arm; excluded |

---

## Contents

```
README.md                          this file
ascorbate_analysis.ipynb           full analysis, runnable from data/ alone
make_ascorbate_figure.py           per-replicate figure
make_ascorbate_pooled_figure.py    pooled figure
data/                              34 wells, gated Cit/KO + corrected PE, float32 (25 MB)
figures/
  ascorbate_pooled.png        REAL DATA — main panel: the two replicates averaged,
                                   curves coloured by surface DRD1 density, ± ascorbate
                                   overlaid. This is the one for the response.
  ascorbate_control.png       REAL DATA — per-replicate version with the EC50 ratio
                                   panel. Diagnostic, kept for the record.
  forskolin_order_mockup.png  MOCK-UP, invented values, not data
results/
  ascorbate_per_bin.csv            per-bin EC50 and amplitude, both arms, both replicates
  ascorbate_pooled_curves.csv      pooled mean and SD per bin and concentration
```

In the pooled figure the two arms are visually superimposed at every receptor density. Mean
absolute difference between them, across all bins and concentrations, is **0.026** on a scale
where 1 is the full forskolin ceiling. Three of five common bins are shown; the lowest and
highest fail either the minimum cell count on one replicate or the 55% rule.

Pipeline applied to the data: sensor-positive gating, APC-to-PE bleedthrough correction (k = 0.0508), receptor-free PE background subtraction (194.1), common PE percentile bins across both arms of a plate, per-bin median Cit/KO, normalisation to reporter floor and forskolin ceiling, and the paper's 55% vehicle-ceiling exclusion for Gαs-coupled receptors.

## Open items

- Run the forskolin order-swap experiment, or drop it and rely on the citation plus mechanism.
- Decide whether the ascorbate result becomes a supplementary panel or stays as a response-only statement with data available on request.
- Methods currently say nothing about ascorbate. One sentence is needed either way.
