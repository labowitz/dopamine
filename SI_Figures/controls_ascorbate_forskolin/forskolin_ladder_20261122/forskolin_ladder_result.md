# Forskolin ladder, 22 Nov 2026. The plate worked.

> ## CORRECTION, same day. The "acquisition drift" explanation below is WRONG.
>
> Jan pushed back: he waited before measuring and does not normally see drift. He was right.
> Testing it at the row boundaries, consecutive wells one minute apart:
>
> ```
> A7   8.00 at 10:56   ->  B1   5.87 at 10:57   RESETS
> C7  18.37 at 11:19   ->  D1  10.63 at 11:20   RESETS
> D7  18.61 at 11:26   ->  E1  11.70 at 11:32   RESETS
> ```
>
> If the rise were cAMP accumulating since a shared forskolin addition, B1 could not be lower
> than A7. **The rise is locked to the column, not to the clock**, and resets at every new row.
> Column is dopamine dose, so the receptor-free cells are rising with dopamine.
>
> **Consequence: the within-well normalization in the section "Result" below is invalid**, because
> the reference it divides by is itself dose-dependent. The suppression figures of 41 to 69% are a
> falling signal over a rising one and are inflated. **Do not quote them.** The uncompensated
> per-bin dose-responses further down are unaffected and show 39 to 47% suppression.
>
> **What is not explained.** Row F shows dopamine does nothing to untransfected cells, but those
> wells carried no forskolin, so the discriminating control is absent from this plate:
> untransfected cells, plus forskolin, plus a dopamine ladder. Until that exists, whether the
> receptor-free rise is receptor-independent potentiation of forskolin by dopamine, incomplete
> labelling of genuinely transfected cells, or something else, is open.
# Exp_20261122_1_FORSKOLIN_1_1_3_3_10_10_untrasfectedDopaAndFors

## Layout (confirmed by Jan, corroborated by the data)

Rows A to E are HALO-DRD2, columns 1 to 7 are dopamine 0, 1 nM, 10 nM, 100 nM, 1, 10, 100 uM.
Forskolin: A 1, B 1, C 3, D 3, E 10 uM. Row F is untransfected: F1 and F2 100 uM dopamine,
F3 and F4 PBS, F5 F6 F7 forskolin 1, 3, 10 uM.

## The well medians look flat. They are not. Two populations cancel.

Every transfected well contains both receptor-positive and receptor-free cells, and dopamine
moves them in opposite directions, so the well median is nearly flat while both components
respond strongly. Row A is the clearest case:

```
                  0     1nM    10nM   100nM     1uM    10uM   100uM
PE < 400       5.24    5.50    5.72    5.99    6.25    6.98    8.03     rises
PE > 10k       5.37    5.12    4.65    4.38    4.48    4.58    4.67     falls
well median    5.27    5.29    5.12    4.92    5.03    5.24    5.52     ~flat
```

**Do not read this plate from well medians.**

## Why the receptor-free cells rise: acquisition time, not dopamine

Wells were acquired strictly in order, one per minute, column 1 first:

```
A1 10:50:17 ... A7 10:56:14      six minutes across each row
```

So dopamine dose and acquisition time are perfectly confounded. Row F settles what the rise is:
untransfected cells given 100 uM dopamine (5.45, 5.44) are identical to PBS (5.35, 5.43), so
dopamine does nothing to receptor-free cells. The rise is cAMP still accumulating toward the
forskolin plateau over those six minutes, and by the last column the receptor-free cells have
reached the untransfected ceiling (row C 18.39 against a 3 uM ceiling of 17.79).

**This costs nothing**, because every well carries its own time-matched internal reference: the
receptor-free cells in that same well, read in the same minute. Normalizing the receptor-positive
bins to them removes the drift exactly.

## Result: clean, monotonic, dose-ordered DRD2 suppression at every forskolin level

Receptor-positive median divided by receptor-free median, same well:

```
row  FSK   PE bin        0    1nM   10nM  100nM    1uM   10uM  100uM   max suppression
A    1u    2k-10k    0.989  0.947  0.867  0.756  0.721  0.662  0.587        41%
A    1u      >10k    1.028  0.938  0.819  0.735  0.718  0.657  0.583        43%
B    1u    2k-10k    0.968  0.937  0.836  0.718  0.672  0.656  0.560        42%
B    1u      >10k    1.025  0.905  0.783  0.694  0.676  0.658  0.556        46%
C    3u    2k-10k    0.884  0.842  0.705  0.503  0.433  0.383  0.324        63%
C    3u      >10k    0.896  0.799  0.594  0.433  0.381  0.343  0.277        69%
D    3u    2k-10k    0.892  0.850  0.678  0.486  0.408  0.367  0.359        60%
D    3u      >10k    0.929  0.811  0.572  0.405  0.350  0.325  0.304        67%
E   10u    2k-10k    0.970  0.899  0.687  0.489  0.449  0.458  0.486        54%
E   10u      >10k    1.043  0.851  0.566  0.407  0.392  0.399  0.412        62%
```

Replicates agree closely (A against B, C against D), suppression deepens with receptor level in
every row, and the midpoint sits between 10 and 100 nM dopamine throughout.

## What this gives the revision

1. **DRD2 inhibition is not an artifact of the 10 uM forskolin baseline.** It is present and
2. **Suppression is deepest at 3 uM, not 10 uM** (69% against 62% in the brightest bin), and at
   10 uM the curve turns back up at the top two doses (0.392 to 0.412). Both are consistent with
   compression against the sensor ceiling at the highest forskolin, which supports the existing
   vehicle-ceiling exclusion rule rather than undermining it.
3. **Ligand-independent suppression is visible at dose 0** in the 3 uM rows (0.884 to 0.929),
   scaling with receptor level. Worth one sentence if constitutive activity ever comes up.

## Caveats

- The dose axis carries an acquisition-time component. Every number above is drift-corrected by
  the within-well reference, but any re-analysis that skips that step will be wrong.
- Receptor level is not matched across forskolin levels: rows A and B sit at PE p50 about 3,400
  against about 1,570 for C, D and E. Compare within a PE bin, never between rows at the well
  level.
- The 10 uM row has no replicate.
