# Methods — Fig 2.7 panels a + b

This panel adds three ingredients on top of the pseudobulk-construction
methods already documented in Section 2.7.4 of the thesis (subsections
"Single-cell RNA sequencing data acquisition" and "Pseudobulk
construction"). The same 524 cell-type × region pseudobulks built from
~10.5 M brain cells in CellxGene Census v2025-01-30 are the input here.

## 1. Per-pseudobulk raw expression with library-size normalization

The CellxGene Census query produces a merged AnnData (`.h5ad`) object
with raw integer UMI sums per pseudobulk in `layers["counts"]`. We read
this object directly in Python (`anndata`), restrict to the pathway
gene set (DRD1–5; ADORA1/2A/2B/3; ADCY1–10), and compute three
expression representations per pseudobulk:

- **`raw_<gene>`** — raw pseudobulk-summed UMI count.
- **`cpm_<gene>`** — counts per million within the pseudobulk:
  `cpm = raw / pseudobulk_total_counts × 1e6`. This corrects for the
  ~5-orders-of-magnitude variation in pseudobulk library size
  (179,353 to 21.6 × 10⁹ total counts; median 38.7 × 10⁶) so different
  cell types are comparable.
- **`log1p_<gene>`** — `log1p(cpm)`, used as a stable proxy for the
  Seurat-style log-normalized expression. Not used in the panel itself,
  retained in the CSV for downstream comparisons.

CPM is the visualization scale for both the receptor and AC bars.

## 2. Antagonistic-pair purity score for population selection

For each pathway with at least one Gs-coupled and at least one
Gi-coupled receptor, we score each pseudobulk by

    score = pair_fraction × log10(pair_CPM + 1)

where `pair_CPM` is the sum of CPM across all Gs-coupled and Gi-coupled
receptors in the family, and `pair_fraction` is `pair_CPM /
total_family_CPM` (the share of family signal coming from the Gs-Gi
antagonistic pair, as opposed to other receptors in the family — Gq,
unrelated subtypes).

Pseudobulks are sorted by score and we display the top-N populations
per family. The score balances *abundance* (log-scaled total
antagonistic-pair CPM) and *purity* (the fraction of family signal
attributable to the antagonistic pair); a population with high pair
expression but heavy contamination from other family members ranks
below one with cleaner antagonistic-pair-only expression.

## 3. Shared / unique partition

Pseudobulks that appear in both the dopamine and adenosine top-N lists
are rendered once at the top of the figure as a "shared block" with
both receptor families displayed side by side. To keep this block
biology-driven rather than top-N-dependent, the shared cell-type set is
specified explicitly: indirect-pathway MSN, direct-pathway MSN, and
generic MSN annotations in caudate and putamen (six rows). All six are
striatal medium spiny neuron annotations from the CellxGene Census
metadata; they share the same canonical AC composition and the same
dopamine antagonistic pair, but differ on adenosine receptor
expression (only iMSN carries A2A in any quantity).

The unique block shows the highest-scoring populations *not* in the
shared set, with two pseudobulks dropped from the adenosine half
(NP-projecting glutamatergic in angular gyrus; hippocampal pyramidal
neuron) so the row counts match.

## 4. AC functional grouping

The cyclase composition bars are colored by functional group rather
than by gene number, following the antagonistic-pair-relevant
classification (Sadana & Dessauer 2009; Dessauer et al. 2017,
*Pharmacological Reviews*):

| Group | Members | Mechanism under Gs+Gi co-activation |
|---|---|---|
| Gs-Gi integrator | AC5, AC6 | Gαs stim, Gαi inhibits at catalytic core → cAMP ↓ |
| Gβγ-attenuator | AC1 | Ca/CaM stim; Gαi + Gβγ both inhibit → cAMP ↓↓ |
| Gβγ-amplifier | AC2, AC4, AC7 | Gβγ amplifies Gs (Gs-conditional) → cAMP ↑ |
| Ca²⁺-driven | AC3, AC8 | Gi has no direct effect; AC3 = CaMKII feedback, AC8 = clean Ca²⁺ stim |
| Weak Gs activator | AC9 | weak Gs stim, fsk-insensitive, calcineurin-inhibited |

The legend banner separates *Gi-sensitive* (AC5/AC6 + AC1, both groups
directly inhibited by Gαi at the catalytic core) from *Gi-insensitive*
(AC2/AC4/AC7 + AC3/AC8 + AC9, none directly Gαi-inhibited; AC2/4/7's
Gβγ amplification requires concurrent Gαs activation per Federman et
al. 1992, so the response to Gi alone is null). AC10 (sAC, soluble
bicarbonate sensor) is excluded from the figure as not relevant to
brain GPCR–cAMP integration.

## 5. Software

- Python 3.10; `anndata` 0.10, `pandas` 2.x, `numpy` 1.x, `matplotlib`
  3.x.
- AC motif assignments computed in R (Seurat ≥ 5.0, `cluster`, `stylo`)
  by `motif_analysis_pipeline.Rmd` per the Granados et al. 2024
  pathway-motif framework. Only the motif assignments are used here as
  cell-type-stable identifiers; the figure does not depend on the motif
  clustering itself.

## What is *not* new methodology here

The pseudobulk universe, per-cell GPCR co-detection bitmask data, and
all upstream gene-detection thresholds are identical to those used for
Fig 2.2 and documented in Section 2.7.4. This panel is a re-encoding of
the same data at three additional layers (raw counts → CPM →
antagonistic-pair score → joint visualization with AC composition);
no new sample, no new sequencing, no new gating threshold.
