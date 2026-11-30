# Panel a — Motif analysis pipeline schematic (Granados-style)

**Status:** SKELETON — to be drawn in Affinity Designer (Day 2 of plan).

## What this panel shows

Conceptual schematic of the pathway-expression motif framework
(Granados et al., *Cell Genomics*, 2024) as applied here:

1. CellxGene Census human brain scRNA-seq → cell type × region pseudobulks
2. Pathway gene set (e.g. ADCY1-10) → engaged pseudobulks
3. Hierarchical clustering (Ward.D2 on cosine distances) → discrete motifs
4. Motif dictionary: recurrent (multi-cell-type) vs private (cell-type-specific)
5. Cross-pathway alignment via Adjusted Mutual Information

The figure should mirror the slide-deck schematic the user already sketched
(see screenshots referenced in `Fig2_7/ACTION_PLAN.md`), redrawn at thesis
sizing (target: ~16 cm wide × 6 cm tall).

## Data source

This panel is a conceptual schematic (no plot from data).
References:
- Granados et al., *Cell Genomics* (2024) — original framework
- Pseudobulk universe: identical to Fig 2.2 (524 pseudobulks, 70 cell
  types × 70 regions, 10.5M cells; CellxGene Census v2025-01-30).

## Output

```
Fig2_7/figures/Fig2_7a_pipeline_schematic.{svg,png}
```

## Notes

- Hand-drawn vector schematic; live in Affinity Designer.
- Cite Granados et al. 2024 in caption.
