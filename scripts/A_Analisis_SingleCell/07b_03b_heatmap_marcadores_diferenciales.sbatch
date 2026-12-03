#!/bin/bash
#SBATCH --job-name=BioII_A07HM2
#SBATCH --partition=ngen-ko
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/A_Analisis_SingleCell/07b_marcadores/slurm_%j.out
#SBATCH --error=logs/A_Analisis_SingleCell/07b_marcadores/slurm_%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
unset R_HOME
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=1
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
echo "[A07b03b] Job ${SLURM_JOB_ID} nodo $(hostname), inicio $(date)"
/mnt/beegfs/apps/r-4.5.1/bin/Rscript --vanilla scripts/A_Analisis_SingleCell/07b_03b_heatmap_marcadores_diferenciales.R
echo "[A07b03b] Fin $(date)"
