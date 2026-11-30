# Figure 6 — CellxGene extraction pipeline

Notebooks 01 to 05 build the per-cell table from the CellxGene Census.

## Run it

```bash
cd Figure_6/coexpression_enrichment/cellxgene_pipeline
jupyter lab 01_discover_datasets.ipynb
```

Queries the CellxGene Census over the network. Needs `cellxgene-census` installed and will not run offline.

Writes: manifest parquet chunks and the merged per-cell table

Typical run time: 30 to 90 min, and 12 GB of RAM for 01

> **Note.** Run in order 01 03 04 05. Needs network access and the CellxGene Census release 2025-01-30, now pinned in 01 and 03. Notebook 01 pulls about 29 million metadata rows and needs roughly 12 GB of RAM; 05 loads the 280 MB parquet. The finished per-cell table ships in the CaltechDATA record, so you can skip to 05.
