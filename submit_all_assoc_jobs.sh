#!/bin/bash

# Ensure the logs directory exists (for SLURM stdout/stderr)
mkdir -p logs

# Types and dataset indices to run over
TYPES=("aux" "trp")
DATASETS=$(seq 1 8)

for TYPE in "${TYPES[@]}"; do
  for DATASET_INDEX in $DATASETS; do
    JOB_NAME="assoc_${TYPE}_${DATASET_INDEX}"
    echo "Submitting job: ${JOB_NAME}"
    sbatch --job-name="${JOB_NAME}" \
      run_association_job.slurm "${DATASET_INDEX}" "${TYPE}"
  done
done
