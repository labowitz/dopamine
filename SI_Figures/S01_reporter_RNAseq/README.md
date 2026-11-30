# SI Figure S1 — baseline expression in the CHO-K1::cAMPinG1 reporter line

Dopamine receptors, G-alpha subunits and adenylyl cyclase isoforms, from bulk RNA
sequencing of the reporter line used throughout the paper.

**Supersedes `../S1_CHO_RNAseq/`**, which was built from 2016 Cufflinks FPKM on the
*parental* CHO-K1 line. That line is not the one the experiments were done in: the reporter
line has since been through PiggyBac integration of the cAMPinG1 construct, monoclonal
selection, and years of passage.

## Contents

```
SI_Fig_S01_reporter_RNAseq.ipynb     annotated notebook, the readable version
SI_Fig_S01_reporter_RNAseq.py        same analysis as a script; produces the shipped files
SI_Fig_S01_reporter_RNAseq.{svg,png,pdf}   rendered figure, 600 dpi raster and vector
SI_Fig_S01_reporter_RNAseq.csv       every plotted value, with read counts and detection calls
SI_Table_Gbg_PDE.{csv,py}           companion table: G-beta, G-gamma, phosphodiesterases
figure_style.py                     local copy of the shared style module
data/
  8BNYLM-expression-matrix.tsv      batch 1, 14 libraries
  8BNYLM-methods.txt                batch 1 pipeline description
  5XSKSK-expression-matrix.tsv      batch 2, 11 libraries
  5XSKSK-methods.txt                batch 2 pipeline description
  sample_manifest.csv               every library: condition, siRNA target, how it is used
  SAMPLE_LABEL_CORRECTION.md        label correction in batch 1
```

Self-contained. No network access, no imports outside the local `figure_style.py`.

## Reproduce

```bash
cd SI_Figures/S01_reporter_RNAseq
python SI_Fig_S01_reporter_RNAseq.py        # writes svg, png, pdf and csv
python SI_Table_Gbg_PDE.py                 # writes the companion table
```

The notebook contains the same code with the reasoning written out. It is shipped without
stored outputs; running it reproduces the files above.

## Data

Two independent sequencing batches, run by Plasmidsaurus, delivered aligned and quantified.
Nothing here re-processes reads. Pipeline for both: fastp, STAR, UMI deduplication with
UMIcollapse, gene-level quantification with featureCounts, CPM normalised to library size.

**CPM is normalised to library size but not to transcript length**, unlike the FPKM in the
superseded figure. Same-gene comparisons across libraries are exact; between-gene
comparisons carry the length difference.

## Two conventions that matter

**Bars use the three untreated controls only.** Non-targeting siRNA is not inert: all three
expressed cyclases fall 30 to 40% relative to untreated, same direction, both batches
independently (ADCY6 0.59/0.66, ADCY7 0.77/0.45, ADCY9 0.63/0.70). Gi-family transcripts are
flat and GNAS falls only in batch 1, so the effect is specific to the cyclases. Pooling the
non-targeting libraries would understate the baseline pool.

**Detection is called on reads, over the same three untreated libraries as the bars.** A bar is
drawn only if the gene has at least one read in all three. On a log axis a transcript with two
reads in one library otherwise draws a bar that looks like real signal:

| | reads (3 untreated) | libraries detected |
|---|---|---|
| ADCY6 | 281 | 3/3 |
| ADCY9 | 208 | 3/3 |
| ADCY7 | 16 | 3/3 |
| ADCY3 | 2 | 1/3 |
| ADCY10 | 1 | 1/3 |
| ADCY4 | 0 | 0/3 |
| ADCY8 | 0 | 0/3 |
| DRD3 | 1 | 1/3 |

Three tiers, not two. ADCY6 and ADCY9 are abundant, **ADCY7 is low but present in every
library**, and the rest are not distinguishable from zero. ADCY3 is lower than ADCY7, which a
CPM-only plot makes look otherwise.

**Rule changed 19 Nov 2026.** Detection was previously called as "at least one read in at least
five of seven baseline libraries", the seven being the three untreated plus four non-targeting
controls. That rule returns an **identical set of eight genes**, but it made the figure depend on
two different library sets and put an arbitrary-looking 5-of-7 threshold into the caption. The
genes are in fact bimodal: eight sit at 3/3 and the rest at 1/3 or 0/3, with nothing at 2/3, so
the simpler rule is equally unambiguous and needs one sentence instead of a paragraph. Read
totals in the table above are now over the three untreated libraries, so they are lower than the
seven-library totals reported before (ADCY6 513 → 281, ADCY9 427 → 208, ADCY7 29 → 16).

## Changes against the superseded figure

| | old (parental, FPKM) | new (reporter, CPM) |
|---|---|---|
| GNAS | 773 | 906 |
| GNAL | 0.11 | below detection |
| GNAI1 | 13.3 | 17.6 |
| GNAI2 | 212 | 589 |
| GNAI3 | 90.3 | 16.0 |
| GNAO1 | 0.069 | 0.51 |
| ADCY6 | 8.71 | 16.9 |
| ADCY7 | 6.36 | 0.98 |
| ADCY9 | 2.64 | 11.3 |
| ADCY8 | absent from annotation | present, below detection |

**The ADCY7 change is not a units artifact.** FPKM is CPM divided by length in kb, so an
FPKM of 6.36 for a roughly 3.5 kb message implies a CPM near 22 against the 0.98 measured
here. The drop is about thirtyfold and in the wrong direction for a length explanation.
GNAI3 falls similarly. ADCY9 is essentially unchanged once length is accounted for.

**The cyclase ordering now agrees with the qPCR.** Old sequencing gave ADCY6 > ADCY7 > ADCY9.
The qPCR in Fig. 5A and the new sequencing both give **ADCY6 > ADCY9 > ADCY7**. The submitted
manuscript therefore contained an internal disagreement between two figures on the same cell
line; this replacement removes it. The pair that flipped is the mechanistically important
one: ADCY9 is the Gαi-insensitive isoform and ADCY7 the conditional amplifier.

The isoform *fractions* used by the model still come from the targeted qPCR, not from this
figure. Single-digit read counts cannot support a quantitative fraction. The two methods
agree on ordering, which is what the model depends on.

## Annotation note

**GAPDH carries no `gene_name` in the CriGri annotation.** The only GAPDH-named entry is
`Gapdhs`, the spermatogenic paralog, at zero in all 25 libraries. Somatic GAPDH is
`ENSCGRG00001006857`, identified from its cDNA: it translates to the canonical GAPDH
N-terminus `MVKVGVNGFGRIGRLVTRAAFT` and contains the reverse complement of the GAPDH qPCR
reverse primer in Table 2. Not plotted here, but the mapping is applied in the code so it
travels with the data.
