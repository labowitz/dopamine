#!/bin/bash
# SLURM job array — one task per dataset.
#
# Use this instead of the chunked-notebook approach if you'd rather
# fire-and-forget all extractions as separate SLURM tasks. Each array
# task pulls one dataset's worth of cells. Same output directory, same
# downstream merge.
#
# Usage from the pipeline folder (after running notebook 01 to create
# manifest_datasets.csv):
#
#     # 1. Build the dataset list array tasks read from
#     tail -n +2 manifest_datasets.csv | cut -d, -f1 > dataset_ids.txt
#     N=$(wc -l < dataset_ids.txt)
#
#     # 2. Submit the array (range = number of datasets, %6 = max concurrent)
#     sbatch --array=1-${N}%6 submit_array.sh
#
# Each array task runs `python 02_extract_one_dataset.py --dataset-id ...`.
# `%6` caps simultaneous tasks to 6 to avoid hammering S3.
#
# Adjust the SBATCH directives below for your Caltech HPC partition,
# account, and time limits.

#SBATCH --job-name=cxg_extract
#SBATCH --partition=YOUR_PARTITION       # TODO: set
#SBATCH --account=YOUR_ACCOUNT           # TODO: set
#SBATCH --time=02:00:00                  # per task (a single dataset)
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/array_%A_%a.log
#SBATCH --error=logs/array_%A_%a.log

set -euo pipefail

mkdir -p logs extracted

# Pick the dataset_id for this array task index (1-based line number).
DATASET_ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" dataset_ids.txt)

echo "Array task ${SLURM_ARRAY_TASK_ID}: dataset ${DATASET_ID}"
echo "Started at $(date)"

# TODO: source your conda/venv setup here so python + cellxgene_census
# are on PATH. Examples:
#   source ~/miniconda3/etc/profile.d/conda.sh && conda activate cellxgene
#   source /path/to/venv/bin/activate

python 02_extract_one_dataset.py \
    --dataset-id "${DATASET_ID}" \
    --output-dir extracted \
    --census-version 2025-01-30

echo "Finished at $(date)"
