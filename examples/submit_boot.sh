#!/bin/bash
# Bootstrap refits, after "Rscript examples/equity_study_fit.R select".
#   Timing test, one sample with CV:     sbatch --array=1 examples/submit_boot.sh cv
#   All samples with CV (one per job):   sbatch --array=1-100 examples/submit_boot.sh cv
#   All samples, lambda and number of columns fixed (10 samples per job):
#                                         sbatch --array=1-10 examples/submit_boot.sh fixed
#SBATCH --job-name=pls_boot
#SBATCH --cpus-per-task=6
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=pls_boot_%a.out
##SBATCH --partition=public-cpu

MODE=${1:-cv}
if [ "$MODE" = "fixed" ]; then
  B_START=$(( (SLURM_ARRAY_TASK_ID - 1) * 10 + 1 )); B_END=$(( SLURM_ARRAY_TASK_ID * 10 ))
else
  B_START=${SLURM_ARRAY_TASK_ID}; B_END=${SLURM_ARRAY_TASK_ID}
fi

module load GCC R
Rscript examples/equity_study_fit.R boot ${B_START} ${B_END} ${MODE}
