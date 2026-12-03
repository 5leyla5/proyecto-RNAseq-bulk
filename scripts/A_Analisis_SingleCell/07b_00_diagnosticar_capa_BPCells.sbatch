#!/bin/bash
#SBATCH --job-name=BioII_A07b00
#SBATCH --partition=ngen-ko
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/A_Analisis_SingleCell/07b_preflight_BPCells/slurm_%j.out
#SBATCH --error=logs/A_Analisis_SingleCell/07b_preflight_BPCells/slurm_%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
unset R_HOME
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
echo "[A07b00] Job ${SLURM_JOB_ID} nodo $(hostname) inicio $(date)"
/mnt/beegfs/apps/r-4.5.1/bin/Rscript --vanilla scripts/A_Analisis_SingleCell/07b_00_diagnosticar_capa_BPCells.R
echo "[A07b00] Fin $(date)"
