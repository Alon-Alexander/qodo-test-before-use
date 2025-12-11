#!/bin/bash
#SBATCH --job-name=assoc               # Will be overridden by sbatch --job-name
#SBATCH --output=logs/%x_%j.out        # %x = job name, %j = job id
#SBATCH --error=logs/%x_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G

# Usage (from submit script or manually):
#   sbatch --job-name="assoc_<type>_<dataset_index>" \
#          run_association_job.slurm <DATASET_INDEX> <TYPE>
#
# Example:
#   sbatch --job-name="assoc_aux_3" run_association_job.slurm 3 aux

# Positional arguments
DATASET_INDEX="$1"
TYPE="$2"

if [[ -z "$DATASET_INDEX" || -z "$TYPE" ]]; then
  echo "Usage: sbatch [--job-name=...] run_association_job.slurm <DATASET_INDEX> <TYPE>"
  echo "  DATASET_INDEX: integer 1–8"
  echo "  TYPE: aux or trp"
  exit 1
fi

# Hardcoded paths and parameters (EDIT THESE TO MATCH YOUR SETUP)
INPUT_DIR="/scratch/p323048/ME_CFS/data/functional_germany/dataset/"
OUTPUT_DIR="/scratch/p323048/ME_CFS/data/functional_germany/associations_output/"
N_PERMUTATIONS=1000
SEED=100

echo "Starting association job"
echo "  Dataset index : ${DATASET_INDEX}"
echo "  Type          : ${TYPE}"
echo "  Input dir     : ${INPUT_DIR}"
echo "  Output dir    : ${OUTPUT_DIR}"
echo "  Permutations  : ${N_PERMUTATIONS}"
echo "  Seed          : ${SEED}"
echo

module load R

Rscript run_linear_associations.R \
  --input_dir      "${INPUT_DIR}" \
  --output_dir     "${OUTPUT_DIR}" \
  --type           "${TYPE}" \
  --dataset_index  "${DATASET_INDEX}" \
  --n_permutations "${N_PERMUTATIONS}" \
  --seed           "${SEED}"
