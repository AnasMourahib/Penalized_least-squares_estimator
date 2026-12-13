#!/bin/bash
# Bootstrap refits, after examples/submit_fit.sh has finished.
#   Lambda and number of columns fixed from the training fit (10 samples per job):
#                                         sbatch --array=1-10 examples/submit_boot.sh fixed
#   With CV in every sample (one sample per job):
#                                         sbatch --array=1-100 examples/submit_boot.sh cv
#SBATCH --job-name=pls_boot
#SBATCH --cpus-per-task=6
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=pls_boot_%a.out
##SBATCH --partition=public-cpu

MODE=${1:-fixed}
if [ "$MODE" = "fixed" ]; then
  B_START=$(( (SLURM_ARRAY_TASK_ID - 1) * 10 + 1 )); B_END=$(( SLURM_ARRAY_TASK_ID * 10 ))
else
  B_START=${SLURM_ARRAY_TASK_ID}; B_END=${SLURM_ARRAY_TASK_ID}
fi

module load GCC R
Rscript examples/equity_study_fit.R boot ${B_START} ${B_END} ${MODE}
