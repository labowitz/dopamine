# SI Fig — Unfiltered dopamine binding affinity

Companion to **Figure 2.1B** (`Fig2_1/panel_b_affinity/`). Shows the full
GtoP/ChEMBL dopamine affinity dataset against the curated stringent subset used
in the main figure, so the reader can see exactly how much the curation removes
and why.

## Outputs

| File | Use |
|---|---|
| `SI_affinity_unfiltered.svg` | publication-ready vector (Affinity Designer compatible) |
| `SI_affinity_unfiltered.pdf` | vector PDF for direct use in the thesis |
| `SI_affinity_unfiltered.png` | raster preview |

## Panels

- **A. Strip plot per receptor.** All parseable raw GtoP rows that infer to
  DRD1, DRD5, DRD2, DRD3, or DRD4 are plotted on the same pKi axis as Fig 2.1B.
  Light-grey points are rows excluded by the stringent filter; colored points
  (orange = Gs, blue = Gi) are the rows kept. Solid colored bars are the
  stringent median (matches Fig 2.1B); dashed black ticks are the unfiltered
  median, for direct comparison. The "n (kept/total):" header above each
  receptor advertises how aggressive the cut is.
- **B. Exclusion reasons.** Horizontal bars showing the count of rows the
  filter dropped and why. Categories applied in priority order
  (functional assay → species not specified → non-human species → other →
  unrecognized assay type), so each row is counted only once.

## Inputs and provenance

- **Raw annotated dataset:** `../../../data/gtop_dopamine_raw_annotated.csv`
  (301 rows, all dopamine-mentioning entries pulled from GtoP/ChEMBL with
  per-row sanity flags already attached).
- **Stringent dataset (kept):** `../../../data/gtop_dopamine_stringent_dataset.csv`
  (24 rows; matches Figure 2.1B exactly).
- **Receptor inference for raw rows:** the raw CSV's `receptor` column is
  populated by an upstream parser that maps DRD1–5 from "DRD2 receptor" /
  "D(2) dopamine receptor" / similar canonical names. It does **not** map
  splice-variant nomenclature like "D2L", "D2A", "D2long", or "D2short"
  (these end up as `receptor = NaN`). The SI script re-runs a more
  permissive description match so these rows are visible in Panel A —
  they are then automatically labelled "dropped" because the stringent
  CSV doesn't contain them. The README for Fig 2.1B already documents
  this; the SI panel makes its consequences visible.

## Why this figure exists

Two questions the reader of Figure 2.1B might reasonably ask:

1. **"How wide is the database scatter, before any curation?"** — Panel A
   answers directly. For DRD2 the unfiltered span is ~3.5 log units (pKi
   roughly 4–9); the stringent set narrows this to a 2-log subset. For DRD1
   the unfiltered span is similar; the stringent median is very close to the
   unfiltered one.
2. **"What does the filter remove?"** — Panel B answers directly: the largest
   single class removed is functional assays (which read out signalling, not
   binding), followed by rows where the species is not stated.

## Methods note for the SI caption

In addition to the `passes_stringent_filter` boolean already in the raw CSV,
the stringent dataset applies these conjunctions:

- `Assay Type == 'B'` (binding, not functional)
- `is_pki == True` (pKi reported numerically)
- `value_parsed_float` not NaN
- `standard_value_is_range == False`
- `has_unknown_origin_phrase == False`
- `receptor` parsed to DRD1–5 (this is the parser limitation that the SI
  script visualises by including D2L/D2long/D2A descriptions)

Together these reduce 301 raw rows to 24, distributed as DRD1 (n=6), DRD2
(n=5), DRD3 (n=10), DRD4 (n=2), DRD5 (n=1). The single DRD5 row's assay
description literally contains "(unknown origin)" — the stringent CSV was
generated before that flag was added to the upstream filter, so this row
slipped through. We retain it (with caveat) in the main figure because
no other DRD5 measurement exists in the underlying database.

## How to regenerate

```bash
cd Fig2_1/SI/SI_affinity_unfiltered
python SI_affinity_unfiltered.py
```

`SI_affinity_unfiltered.{svg,pdf,png}` is overwritten in place. The notebook
`SI_affinity_unfiltered.ipynb` runs the same code if you prefer interactive
inspection.

## Relevant methods section

Section 2.7.4 of the thesis, "Dopamine binding affinity curation". The body
sentence in Section 2.3.1 should be updated from "*radioligand binding assays
of dopamine on membranes*" to "*radioligand competition binding assays at
human recombinant dopamine receptors expressed in heterologous cell lines*",
which is what the filter actually does. Only 3 of 24 stringent rows
explicitly mention "membrane" preparations; the other 21 are HEK293, CHO,
LTK, or unspecified cell-based binding assays.
