#!/bin/bash
#SBATCH --job-name=bioII_E10
#SBATCH --partition=ngen-ko
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=logs/E_Analisis_Bulk/10_qc_completo/slurm_%j.out
#SBATCH --error=logs/E_Analisis_Bulk/10_qc_completo/slurm_%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
unset R_HOME
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

R_BIN="/mnt/beegfs/apps/r-4.5.1/bin/Rscript"
echo "=== E/10 QC TCGA-BRCA: 1093 muestras ==="
echo "Nodo: $(hostname)"
echo "Job: ${SLURM_JOB_ID}"
echo "Inicio: $(date)"
"$R_BIN" --vanilla scripts/E_Analisis_Bulk/10_qc_expresion_1093_HPC.R
echo "Finalizacion: $(date)"
