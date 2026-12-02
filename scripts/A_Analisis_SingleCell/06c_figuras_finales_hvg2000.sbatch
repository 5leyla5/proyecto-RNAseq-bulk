#!/bin/bash
#SBATCH --job-name=BioII_A06c_2000
#SBATCH --partition=ngen-ko
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=logs/A_Analisis_SingleCell/06c_figuras_finales_hvg2000/slurm_%j.out
#SBATCH --error=logs/A_Analisis_SingleCell/06c_figuras_finales_hvg2000/slurm_%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
unset R_HOME
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"
export OPENBLAS_NUM_THREADS=1
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
echo "[A06c] Inicio $(date), nodo $(hostname), trabajo $SLURM_JOB_ID"
/mnt/beegfs/apps/r-4.5.1/bin/Rscript --vanilla scripts/A_Analisis_SingleCell/06c_figuras_finales_hvg2000.R
echo "[A06c] Fin $(date)"
