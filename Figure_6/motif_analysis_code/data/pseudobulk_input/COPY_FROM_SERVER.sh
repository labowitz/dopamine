#!/bin/bash
# ============================================================================
# Copy the two missing input files from the Caltech server
# Run this from any machine with SSH access to resnick.
# ============================================================================

SERVER="resnick"
REMOTE_DIR="/resnick/groups/Clustowitz/JanGregrowicz/final_motif_pipeline_20260309"
LOCAL_DIR="$(cd "$(dirname "$0")" && pwd)"

echo "Copying to: $LOCAL_DIR"

scp "${SERVER}:${REMOTE_DIR}/pseudobulk_seurat_neuron.rds" "$LOCAL_DIR/"
scp "${SERVER}:${REMOTE_DIR}/features.tsv.gz"              "$LOCAL_DIR/"

echo ""
echo "Checking files..."
for f in pseudobulk_seurat_neuron.rds features.tsv.gz gpcr_patterns_pseudobulk_FULL.csv; do
    if [ -f "$LOCAL_DIR/$f" ]; then
        echo "  ✓ $f ($(du -h "$LOCAL_DIR/$f" | cut -f1))"
    else
        echo "  ✗ $f  MISSING"
    fi
done
echo ""
echo "Once both files are present, open code/motif_analysis_pipeline.Rmd in RStudio and knit."
