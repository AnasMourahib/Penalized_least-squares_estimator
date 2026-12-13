#!/bin/bash
# Fit on the training residuals (CV over lambda and the number of columns):   sbatch examples/submit_fit.sh
#SBATCH --job-name=pls_fit
#SBATCH --cpus-per-task=6          # 5 fold workers + the main R process
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=pls_fit.out
##SBATCH --partition=public-cpu    # uncomment and set your partition

module load GCC R                  # adapt to the module names on your cluster
Rscript examples/equity_study_fit.R fit
