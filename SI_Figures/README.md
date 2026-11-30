# Supplementary Figures — index (S1–S8)

Supplementary figures for `Dopamine_Paper.docx`, ordered by first appearance. Each
subfolder holds the rendered png/svg + render script + (where applicable) data and a README.

> This index matches the manuscript and the on-disk folders. The earlier 9-figure scheme
> (with a ratiometric cAMP-vs-log(DRD1/DRD2) figure) is **superseded** — that figure was
> dropped, so there is no S9 and the AC6/binding/profile-likelihood figures are S5–S8.

| # | Folder | Content | First cited | Code/data status |
|---|---|---|---|---|
| **S1** | `S1_CHO_RNAseq/` | Baseline CHO-K1 bulk RNA-seq (endogenous transducers + AC background) | Results, Fig 2 | self-contained |
| **S2** | `S2_kinetics/` | cAMP response kinetics vs HALO-DRD1 surface density | Results, Fig 2 | depends on `DataGated_npy/` |
| **S3** | `S3_DRD345_titration/` | DRD3 / DRD4 / DRD5 dopamine dose-response | Results, Fig 3 | depends on `DataGated_npy/` |
| **S4** | `S4_GNAS_qPCR/` | siGNAS (Gαs) qPCR knockdown (93.2%) | Results, Fig 3 | self-contained |
| **S5** | `S5_AC6_forskolin_control/` | AC6 is the only forskolin-responsive AC in CHO-K1 | Results, Fig 5 | `render_S06_AC6_forskolin.py` + png/svg present |
| **S6** | `S6_binding_affinity/` | Dopamine binding-affinity curation (GtoPdb) | Methods (fixed-Kd) | self-contained (`data/gtop_*`) |
| **S7** | `S7_profile_likelihood_receptors/` | Per-receptor profile-likelihood identifiability (Fig 3, S3) | Table S1 / Methods | reproducible from cached outputs |
| **S8** | `S8_profile_likelihood_AC/` | Per-AC joint-fit profile-likelihood (Fig 5) | Table S3 / Methods | reproducible from cached outputs |

Supplementary **tables** are S1–S3 (see `../Tables/`): Table S1 per-receptor fits,
Table S2 DRD1 ± Gαs, Table S3 joint per-AC + DRD2 Gαi.

Caption drafts for the two newest figures (S3, S4) are in `SI_CAPTIONS_DRAFT.md`; captions
for the others live in each figure's source README.
