#!/bin/bash
#SBATCH --job-name=bioII_E09
#SBATCH --partition=ngen-ko
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=logs/E_Analisis_Bulk/09_integridad_hpc/slurm_%j.out
#SBATCH --error=logs/E_Analisis_Bulk/09_integridad_hpc/slurm_%j.err

set -euo pipefail

cd "$SLURM_SUBMIT_DIR"
unset R_HOME

export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

echo "Nodo: $(hostname)"
echo "Inicio: $(date)"

/mnt/beegfs/apps/r-4.5.1/bin/Rscript --vanilla \
  scripts/E_Analisis_Bulk/09_verificar_integridad_1093_HPC.R

echo "Finalizacion: $(date)"
