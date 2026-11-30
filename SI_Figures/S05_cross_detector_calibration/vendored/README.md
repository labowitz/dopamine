# Vendored analysis steps

`SI_Fig_cross_detector.py` depends on these two files. They were originally in
`revisions_analysis/alpha/` in the authors' working tree, outside this deposit, and are copied
here unmodified so the figure is self-contained.

- `step8_tagswap_upperbins.py` — tag-swap binning and the sSNAP estimator. The figure script reads
  this file's source and executes it up to its print-out section, so **do not reformat it**: the
  slice is located by searching for the literal string `EFFECT OF THE RAW-APC FLOOR`.
- `step9_superposition_common_range.py` — common-range superposition helper, imported normally.

Both read raw per-well `.npy` from `DataRaw_fcs_eflq_npy/RawDataThesis/`. See `../../../DATA.md`.
