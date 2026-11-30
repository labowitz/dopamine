# 8BNYLM_13 (treatment_AC679_rep2): failed knockdown, excluded
# Flagged 22 Nov 2026.

## What is wrong with it

The library labelled as the rep2 triple knockdown (siADCY6 + siADCY7 + siADCY9) depletes none of
its targets. Measured against the rep2 non-targeting control (index 14, after the label correction
documented in `../SAMPLE_LABEL_CORRECTION.md`):

```
          nt_rep2    AC679_rep2    change
Adcy6       13.92        14.25      -2.4%   (no depletion)
Adcy9        7.07         8.51     -20.3%   (no depletion; transcript is higher)
Adcy7        0.88         0.92      -4.0%   (uninformative at this depth, see below)
```

The rep1 triple knockdown from the same batch works normally: Adcy6 down 81.7%, Adcy9 down 100%.

## It is a failed sample, not a second label swap

No other rep2 library in the batch looks like a triple knockdown. Each of the other rep2 arms
depletes what its name says (siAC6 Adcy6 down 66.5%, siAC9 Adcy9 down 93.8%, siGNAS Gnas down
94.3%), so there is no candidate partner for a transposition. The most likely cause is a
transfection failure in that well.

## What has been done

- `sample_manifest.csv` in the deposit now carries `qc_pass = no` for `8BNYLM_13`, with the reason
  in `qc_note`, and `used_for_bars` and `used_for_detection` set to `no`.
- The library is excluded from the knockdown-validation figure and from every derived number.
- The raw library is NOT deleted. It stays in the delivered expression matrix, which is the vendor
  file and is never edited, so the deposit remains a faithful copy of what was received.

## The triple knockdown is still covered

Batch 2 (`5XSKSK`) carries two independent triple-knockdown libraries, `all_rep_1` and `all_rep_2`,
both of which deplete normally (Adcy6 down 78%, Adcy9 down 88%). Together with `8BNYLM_6` that
leaves three working triple-knockdown libraries, so excluding this one costs no condition.

## Separate issue, same batch: Adcy7 cannot be assessed here

Adcy7 runs 1 to 8 counts across all fourteen 8BNYLM libraries at roughly 19 M reads. The siAC7 arms
are therefore uninformative in both replicates, in this batch and in principle: bulk RNA-seq cannot
validate an ADCY7 knockdown at any practical depth in this line. This is a depth limitation, not a
failed sample, and the qPCR in Fig. 5B is the measurement that covers ADCY7.

Also note `8BNYLM_11` (`treatment_AC7_rep2`) has 7.19 M uniquely mapped reads against 14.8 to
17.1 M for every other library, so it is half-depth independently of the Adcy7 problem. It is
retained but flagged in the manifest.
