#!/bin/bash
#SBATCH --job-name=BioII_A07c_Volcano
#SBATCH --partition=ngen-ko
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/A_Analisis_SingleCell/07c_volcano_plots/slurm_%j.out
#SBATCH --error=logs/A_Analisis_SingleCell/07c_volcano_plots/slurm_%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
unset R_HOME
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
echo "[A07c] Job ${SLURM_JOB_ID:-manual} nodo $(hostname), inicio $(date)"
/mnt/beegfs/apps/r-4.5.1/bin/Rscript --vanilla scripts/A_Analisis_SingleCell/07c_volcano_clusters.R
echo "[A07c] Fin $(date)"
