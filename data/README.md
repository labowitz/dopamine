# Data

Public datasets used by the figures, with source, version, licence, and the
scripts that consume them.

A note on dates. These files were retrieved in April 2026; the exact day was not
recorded at the time, and the earliest surviving copy of each is 26 April 2026.
Where the upstream source carries a release identifier, that identifier is given
below and is the reliable way to obtain the same data, since both GPCRdb and
GtoPdb release periodically and supersede earlier content.

## Files

### `neurotransmitter_couplings.xlsx`
- **Source**: GPCRdb, Families data sheet from the merged biosensor consensus.
- **URL**: <https://gpcrdb.org>
- **Retrieved**: April 2026.
- **Licence**: GPCRdb terms of use; per-receptor coupling values are
  redistributable for academic use.
- **Format**: Excel workbook, multi-index header. The relevant sheet is
  `Families data`; the relevant rows are filtered by
  `Source.Lab == 'gproteindb'` and `Source.Biosensor == 'merged data'`.
- **Used by**: `Figure_7/panels/network_schematic/Fig2_7c_schematic.py`

### `gtop_dopamine_stringent_dataset.csv`
- **Source**: IUPHAR/BPS Guide to Pharmacology (GtoPdb).
- **URL**: <https://www.guidetopharmacology.org>
- **Retrieved**: April 2026. Cite as Harding et al. 2024, NAR Database Issue.
- **Licence**: freely available for academic use.
- **Format**: 24 individual measurements (DRD1 N=6, DRD2 N=5, DRD3 N=10,
  DRD4 N=2, DRD5 N=1) after stringent filtering (human + recombinant +
  binding-type assay only).
- **Provenance**: derived from `gtop_dopamine_raw_annotated.csv` by the
  filtering rules documented in `SI_Figures/S10_binding_affinity/`.
- **Used by**: `SI_Figures/S10_binding_affinity/SI_affinity_unfiltered.py`
  and the notebook beside it.

### `gtop_dopamine_raw_annotated.csv`
- **Source**: IUPHAR/BPS Guide to Pharmacology, full and unfiltered.
- **Retrieved**: April 2026, same retrieval as the stringent dataset.
- **Format**: 301 rows. Audit trail showing which assays the stringent filter
  included or excluded.
- **Used by**: `SI_Figures/S10_binding_affinity/SI_affinity_unfiltered.py`,
  as the unfiltered comparison.

### `gpcr_patterns_pseudobulk_FULL.csv`
- **Source**: Derived. Output of the pseudobulk pipeline in
  `pipeline/pseudobulk_execute.ipynb`, which queries CellxGene Census.
- **Census release**: `2025-01-30`, pinned in the pipeline notebook. The
  pipeline was run on 12 April 2026.
- **Licence**: derived from CellxGene Census (CC-BY 4.0).
- **Size**: 17 MB. Kept in the deposit because re-running the pipeline takes
  several hours on a cluster. The pipeline itself is reproducible from the
  pinned Census release and the three config files in `config/`.
- **Format**: 82,034 rows. Each row is one (pseudobulk, GPCR family,
  configuration) triple with cell counts.
- **Used by**:
  - `Figure_6/coexpression_enrichment/coexpr_enrichment.py`
  - `Figure_6/coexpression_enrichment/volcano_DRD1_DRD2.py`
  - `Figure_6/coexpression_enrichment/cellxgene_pipeline/02_extract_one_dataset.py`
  - resolved for any script through `_shared/paths.py` as `DATA_DIR`

## Citation

Cite the upstream sources directly:

- CellxGene Census (release 2025-01-30): CZI single-cell biology programme.
  <https://chanzuckerberg.github.io/cellxgene-census/>
- GPCRdb: Pándy-Szekeres et al. 2023, NAR Database Issue.
- IUPHAR/BPS Guide to Pharmacology: Harding et al. 2024, NAR Database Issue.
