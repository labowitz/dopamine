# Figure 6 — Adenylyl cyclase composition dictates cell-type-specific dopamine integration

Transcriptomics + AC-diversity "dictionary" + MSN simulations. Projects the in-vitro
AC-integration model onto native human striatal neurons (dMSN / iMSN / eMSN) using
CellxGene Census data, and shows that the eMSN-enriched AC2 (≈ in-vitro AC7) buffers
concurrent DRD1/DRD2 input.

> Reorganized 2026-06-10: this folder previously also held the cut receptor-diversity
> figure ("old Fig 1"). Those assets were moved to `../Figure_oldFig1_receptor_diversity/`.

## Panels (paper Figure 6)

| Panel | Content | Source |
|---|---|---|
| **A** | Cell-type transcriptomic quantification: dopamine receptors, AC core, variable AC pool, adenosine receptors across dMSN/iMSN/eMSN | `panels_standalone/Fig6_A_composition.*`; data in `coexpression_enrichment/` (`dr_ac_core_variable_adora_striatal.*`) |
| **B** | Biochemical dictionary of AC integration logic (AC5 integrator, AC9 Gαi-insensitive, AC2 conditional Gβγ amplifier) | schematic — drawn in `Fig6_canvas.afdesign` |
| **C** | Operational-model sims of single-receptor-dominated MSNs (dopamine only) | `panel_cd_msn_triptych/plot1_unary.*`; `panels_standalone/Fig6_C_predictions.*` |
| **D** | eMSN simulated dopamine integration (WT vs ΔAC2) | `panel_cd_msn_triptych/plot2_eMSN.*` |
| **E** | Simulated dopamine + adenosine co-transmission | `panel_cd_msn_triptych/plot3_cotransmission.*` |

## Supporting folders

- `coexpression_enrichment/` — transcriptomics analysis hub (CellxGene pseudobulk → striatal AC/receptor/adenosine CPM, MSN typing, DRD2± contrasts). Also contains brain-wide co-expression/prevalence artifacts that fed the cut receptor-diversity figure and the intro co-expression stats.
- `panel_c_msn_typology/` — MSN subtype typing (dMSN/iMSN/eMSN definitions).
- `scan_ac_repertoire/` — AC isoform repertoire scan across cell types.

## Assembled figure
`Fig6_complete.{png,svg}` (editable: `Fig6_canvas.afdesign`).

## Methods reference (paper Methods)
Single-cell RNA-seq acquisition; pseudobulk construction; AC core/variable quantification;
MSN simulation = operational AC-integration model (Appendix 1, Layer 6) evaluated on
native transcript fractions.
