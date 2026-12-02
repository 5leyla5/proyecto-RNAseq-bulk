#!/bin/bash
#SBATCH --job-name=bioII_E12
#SBATCH --partition=ngen-ko
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --output=logs/E_Analisis_Bulk/12_auditoria_preservacion/slurm_%j.out
#SBATCH --error=logs/E_Analisis_Bulk/12_auditoria_preservacion/slurm_%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
unset R_HOME
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
echo "=== Bioinformatica II E/12 ==="
echo "Nodo: $(hostname)"
echo "Job: $SLURM_JOB_ID"
echo "Inicio: $(date)"
/mnt/beegfs/apps/r-4.5.1/bin/Rscript --vanilla \
  scripts/E_Analisis_Bulk/12_auditar_flags_preservacion_HPC.R
echo "Finalizacion: $(date)"
