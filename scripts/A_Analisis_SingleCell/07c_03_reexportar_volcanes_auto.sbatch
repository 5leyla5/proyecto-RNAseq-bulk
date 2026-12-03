#!/bin/bash
#SBATCH --job-name=BioII_A07c_AUTO
#SBATCH --partition=ngen-ko
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/A_Analisis_SingleCell/07c_volcano_plots_auto/slurm_%j.out
#SBATCH --error=logs/A_Analisis_SingleCell/07c_volcano_plots_auto/slurm_%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
unset R_HOME
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
echo "[A07c-auto] Job ${SLURM_JOB_ID:-manual}; host $(hostname); inicio $(date)"
/mnt/beegfs/apps/r-4.5.1/bin/Rscript --vanilla scripts/A_Analisis_SingleCell/07c_03_reexportar_volcanes_auto.R
echo "[A07c-auto] Termino $(date)"
