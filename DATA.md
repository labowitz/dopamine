# Data

The code is here. The data comes in three sizes, and only the smallest ships with it.

CaltechDATA record: **DOI 10.22002/g8586-gk090**

| Tier | What | Size | Where it lives |
|---|---|---|---|
| Processed | Per-figure tables, fitted parameters, qPCR and RNA-seq matrices | small | **in this repository**, inside each figure folder |
| Gated | `DataGated_npy/` — per-cell arrays after gating, one folder per condition | large | CaltechDATA, `dopamine_paper_data_npy.zip` |
| Raw | `DataRaw_fcs_eflq_npy/` — per-well arrays straight off the cytometer | ~17 GB | CaltechDATA, `dopamine_paper_data_fcs.zip` |
| Controls and validation | `data_2/` — per-well arrays from 14 control and validation experiments | 5.9 GB | CaltechDATA, `dopamine_paper_data_2.zip` |
| Single-cell table | `per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet` | 280 MB | CaltechDATA |
| RNA-seq results | Full Plasmidsaurus output for both orders: QC reports, mapping stats, PCA, correlation heatmaps | 95 MB | CaltechDATA, `dopamine_paper_rnaseq_results.zip` |

## How to install a tier

Unpack it at the **repository root**, keeping the folder name:

```
dopamine/
├── DataGated_npy/          <- unpack here
├── DataRaw_fcs_eflq_npy/   <- and here
├── per_cell_...parquet     <- and this file here
├── Figure_2/  Figure_3/  ...
└── .project_root
```

Every script finds these by walking up to the `.project_root` marker, so nothing needs editing.
If a tier is missing, the script says which archive to download and where to put it.

## Which tier does a figure need?

The `RUN.md` in each figure folder says, and `MANIFEST.csv` lists all of them in one table. The
short version:

- **Nothing to download:** Supplementary Figures 1, 4 and 10.
- **Processed only:** Figure 5 panels, Figure 6A to 6C, Supplementary Figures 6, 7, 8, 13, 14.
- **Gated:** Figures 2 and 3, Supplementary Figures 2, 3, 9, 12.
- **Raw:** Supplementary Figures 5 and 11, and only those two.
- **Network:** the Figure 6 CellxGene pipeline queries the Census live. The finished per-cell
  table is in the record, so you can skip to notebook 05 instead.

## Reference data from elsewhere

Not redistributed here; the scripts name their sources.

- Human striatal single-cell transcriptomes: CellxGene Census, release 2025-01-30.
- Drosophila head single-cell data: Fly Cell Atlas.
- Dopamine binding affinities: IUPHAR/BPS Guide to Pharmacology. The curated tables used in the
  paper ship in `SI_Figures/S10_binding_affinity/`.
- Bulk RNA sequencing of the reporter line was performed by Plasmidsaurus, orders `8BNYLM`
  (14 libraries) and `5XSKSK` (11 libraries). The expression matrices and the provider's pipeline
  description ship in `SI_Figures/S01_reporter_RNAseq/data/`, which is all Supplementary Figures 1
  and 4 need. The provider's complete output, including per-sample MultiQC reports, mapping
  statistics, PCA and correlation heatmaps, is in `dopamine_paper_rnaseq_results.zip` in the
  CaltechDATA record.
- **Raw sequencing reads** are deposited separately in GEO, as the journal requires; see the
  accession in the paper's Data availability statement. They are not in the CaltechDATA record.
