# Sample label correction, rep2. Found and applied 12 Nov 2026.

## The swap

In the `8BNYLM` delivery the rep2 non-targeting and GNAS-knockdown samples were transposed.
Gnas CPM in the matrix as delivered:

| index | label as delivered | Gnas CPM | Gnas counts |
|---|---|---|---|
| 2 | treatment_nt_rep1 | 801.0 | 3536 |
| 7 | treatment_GNAS_rep1 | 30.5 | 149 |
| 9 | **treatment_nt_rep2** | **40.8** | **149** |
| 14 | **treatment_GNAS_rep2** | **713.5** | **3229** |

A non-targeting control cannot be 95% depleted of GNAS and an siGNAS sample cannot sit at the
control level, so index 9 is the GNAS knockdown and index 14 is the non-targeting control.

**Corrected sheet:**

| index | corrected label |
|---|---|
| 9 | treatment_GNAS_rep2 |
| 14 | treatment_nt_rep2 |

All other twelve samples are unchanged. The expression matrix columns are keyed by index
(`8BNYLM_9_cpm`, `8BNYLM_14_cpm`), not by label, so the matrix needs no edit. The per-sample
mapping-stats and MultiQC filenames carried the labels and have been renamed; their index prefixes
are untouched so they still map onto the matrix columns. Original names are recoverable from this
file.

## Self-consistency after the correction

Each knockdown arm against the non-targeting control of its own replicate:

| arm | rep1 | rep2 |
|---|---|---|
| siAC6, Adcy6 | 80.9% down | 66.5% down |
| siAC9, Adcy9 | 86.0% down | 93.8% down |
| siGNAS, Gnas | 96.2% down | 94.3% down |
| siAC6+7+9, Adcy6 | 81.7% down | **no depletion (-2%)** |
| siAC6+7+9, Adcy9 | 100% down | **no depletion (-20%)** |
| siAC7, Adcy7 | uninformative | uninformative |

Two things to note, neither fixed by relabeling:

**1. The rep2 triple knockdown shows no knockdown.** Index 13 (`treatment_AC679_rep2`) depletes
neither Adcy6 nor Adcy9 against either candidate reference. No other rep2 sample looks like a
triple knockdown, so this is a failed sample rather than a second label swap. It should not be used
as a triple-knockdown measurement.

**2. Adcy7 cannot be assessed at this depth.** Adcy7 is 1 to 8 counts across all fourteen
libraries at roughly 19 M reads, so the siAC7 arms are uninformative in both replicates. This is
the known limit: bulk RNA-seq cannot validate AC7 knockdown at any practical depth.

Also worth knowing: index 11 (`treatment_AC7_rep2`) has 7.19 M uniquely mapped reads against
14.8 to 17.1 M for every other library, so it is half-depth independent of the Adcy7 problem.

## What this gives the revision

An independent, non-qPCR measurement of the GNAS knockdown at the canonical dose: 96.2% and 94.3%,
geometric mean fold change 0.047, so **95.3% depletion, n = 2 biological replicates**. This is a
second method on the same question and it agrees with the qPCR, which reports 93% (geometric mean,
n = 3, per-run 78 to 97%). see
