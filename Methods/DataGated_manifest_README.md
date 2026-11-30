# DataGated_npy manifest for CaltechDATA upload

Two CSV files describe the gated single-cell flow-cytometry data backing
the figures of Chapter 2 (Combinatorial Signaling Dopamine Receptor System).

## Files

1. **DataGated_manifest.csv** (per-file, 996 rows)
   One row per `.npy` file in `DataGated_npy/`, with parsed metadata and a
   tag mapping the file to the thesis figure(s) it backs.

   Columns:
   - `relative_path` — path under `DataGated_npy/`
   - `condition_dir` — top-level condition folder
   - `well` — flow-cytometry plate well (e.g. A1)
   - `receptor1`, `receptor2` — N-terminally tagged dopamine receptor(s)
     transfected ("None" if absent). Tag versions HaloTag7 and SNAPf, see
     thesis Methods 2.7.3 and Table 2.6.
   - `ligand` — agonist (typically dopamine)
   - `ligand_conc_M` — agonist concentration in molar (0 = vehicle)
   - `modulator` — siRNA, forskolin, or other perturbation. Examples:
       `none` (no perturbation), `siNT-0ul` (non-targeting siRNA control),
       `siGNAS-2ul` (Gs alpha knockdown), `siAC-knockdown` (per-AC isoform
       knockdowns; per-well metadata in upstream raw data files),
       `forskolin-1e-5` (10 uM forskolin co-stimulation), etc.
   - `date` — acquisition date (YYYYMMDD)
   - `used_in_figure` — figure or panel that consumes this file
   - `include_in_caltechdata` — `yes` / `no` / `?` (latter for any rows
     that could not be auto-classified)
   - `exclude_reason` — why a file is excluded (e.g., retired experiment)

2. **DataGated_conditions_summary.csv** (per-condition rollup, 23 rows)
   One row per top-level condition folder, summarizing file counts,
   unique dates, and figure usage. Useful for sanity-checking that the
   correct condition folders are being copied.

## Inclusion summary

- `yes`: 968 files across 22 condition folders (raw data backing
  Figures 2.4A, 2.4B/C, 2.5, 2.6, 2.7, S2.3, plus PBS/forskolin/siNT
  controls and the forskolin-titration sensor calibration runs that
  underpin the FSK_CEILING normalization constant in Methods 2.7.4).
- `no`: 28 files in the two PTX folders (`HALO-DRD2__dopamine__PTX-3ng`
  and `HALO-DRD2__dopamine__PTX-100ng`). These were a candidate
  Gi-validation experiment; PTX was retired from the thesis (see
  `Fig2_4/archive/README.md`). Do not include in the deposit.
