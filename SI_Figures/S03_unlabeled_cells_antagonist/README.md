# Supplementary Figure 3 - unlabelled cells and DRD1 antagonist

Cells at the bottom of the PE-A (receptor label) axis still show a small dopamine
response. This folder resolves that band finely and tests the response two ways:
against PE-matched genuinely untransfected cells, and against the selective DRD1
antagonist SCH-23390.

## Run it

```bash
cd SI_Figures/S03_unlabeled_cells_antagonist
python3 -I extract_data.py                        # needs DataGated_npy/
python3 -I analyze.py
python3 -I make_untransfected_antagonist_figure.py
```

`data/` already holds the extracted `.npz` arrays, so `analyze.py` and the figure
script run without the gated tier. Re-run `extract_data.py` only to rebuild them
from the per-cell arrays (see `../../DATA.md`).

## What each script does

| Script | Reads | Writes |
|---|---|---|
| `extract_data.py` | `DataGated_npy/` | `data/*.npz` (per-well PE-A and Cit/KO ratio) |
| `analyze.py` | `data/*.npz` | `results/*.csv` (medians per PE-A bin and dose) |
| `make_untransfected_antagonist_figure.py` | `results/*.csv` | `figures/untransfected_and_antagonist.{svg,png,pdf}` |

`untransfected_antagonist_analysis.ipynb` runs the same three steps in order with
the intermediate tables shown inline.

## Analysis settings

- PE-A bins: 0-50, 50-100, 100-200, 200-350, 350-550, 550-762, 762-2718.
  The last bin is a clearly labelled population, carried as a reference.
- Minimum 200 cells per bin; bins below that are reported as NaN, not pooled.
- Dopamine doses: 0, 1 nM, 10 nM, 100 nM, 1 uM, 10 uM, 100 uM.
- Untransfected control dates: 11, 12 and 13 Oct 2026, plus the matched
  seven-dose series of 19 Nov 2026. The 1 Oct plate is excluded: its reporter
  cells came from a different thaw and its vehicle baseline sits outside the
  range of all other days.
- Antagonist arm: SCH-23390 at 0 and 1 uM, same plate and same reporter batch.

## Outputs

`results/`

| File | Contents |
|---|---|
| `fine_bins_published_batch.csv` | median response per fine PE-A bin and dose, published batch |
| `untransfected_PE_matched.csv` | untransfected cells restricted to the PE-A range of the unlabelled band |
| `untransfected_per_replicate.csv` | per-well values behind the pooled means |
| `untransfected_partial_series.csv` | the four-dose 7 Oct series |
| `untransfected_PE_distribution.csv` | PE-A histogram of untransfected cells |
| `control_by_PE_bin.csv` | vehicle and dopamine by PE-A bin, control arm |
| `antagonist_fine_bins.csv` | fine-bin medians with and without SCH-23390 |
| `antagonist_by_PE_bin.csv` | the same, aggregated to the standard bins |

`figures/untransfected_and_antagonist.{svg,png,pdf}` is the panel as published.
The SVG keeps text as text; final labels were set in Affinity Designer.
