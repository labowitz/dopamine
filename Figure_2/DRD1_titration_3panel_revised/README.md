
Copy of `../DRD1_titration_3panel/` with one addition: an **untransfected dopamine
dose-response overlaid on the middle panel**, in the same `deeppink` used for the
untransfected outline in the left panel.

histogram are responding in the dose-response panel. The overlay shows they are not.

## Current state, and what to swap

**Two doses only.** The old batch (Feb 2026) has untransfected cells at vehicle only, so:

| dose | source | n |
|---|---|---|
| 0 | `DataGated_npy/control__PBS/` (old batch, 9 Feb) | 2 wells |

The line is dashed to mark that it spans doses it was not measured at. It becomes solid
automatically once the number of overlay doses matches the transfected series.

**To substitute the full curve**, edit `UNTX_SOURCES` near the top: one `(dose, kind,
glob)` entry per dose. Nothing else in the file changes. The dashed/solid switch, the
y-axis floor and the inline label all follow from the data.

## Batch offset, disclosed not corrected

The two sources differ by **0.021** on the normalised axis: old-batch vehicle lands at
0.164, October vehicle at 0.185. That is about 2% of the panel height, against a
transfected rise of 0.24 to 0.44 over the same doses. The offset shifts the line
vertically and cannot make a flat line rise, so the claim the panel makes is unaffected.

Measured values: untransfected 100 uM / vehicle = **1.008**, i.e. flat to 0.8%.

## Note on the dimmest bin

Bin 4 falls slightly with dopamine (0.243 to 0.213) rather than rising. It sits at the
about. The displayed range already starts above it.

## Regenerate

```
python3 Fig2_DRD1_titration_3panel_revised.py
```

Reads `DataGated_npy/` from the workspace root when the deposit bundle does not carry it.
