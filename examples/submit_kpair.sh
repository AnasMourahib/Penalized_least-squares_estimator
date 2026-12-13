#!/bin/bash
# One job per candidate k_pair/n (10 candidates), run in parallel:   sbatch examples/submit_kpair.sh
#SBATCH --job-name=pls_kpair
#SBATCH --array=1-10
#SBATCH --cpus-per-task=6          # 5 fold workers + the main R process
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=pls_kpair_%a.out
##SBATCH --partition=public-cpu    # uncomment and set your partition

module load GCC R                  # adapt to the module names on your cluster
Rscript examples/equity_study_fit.R kpair ${SLURM_ARRAY_TASK_ID}
