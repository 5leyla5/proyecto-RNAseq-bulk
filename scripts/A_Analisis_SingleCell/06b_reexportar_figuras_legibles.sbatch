#!/bin/bash
#SBATCH --job-name=BioII_A06b_fig
#SBATCH --partition=ngen-ko
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --array=1-3%2
#SBATCH --output=logs/A_Analisis_SingleCell/06b_figuras_legibles/slurm_%A_%a.out
#SBATCH --error=logs/A_Analisis_SingleCell/06b_figuras_legibles/slurm_%A_%a.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
unset R_HOME
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"
export OPENBLAS_NUM_THREADS=1
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
case "$SLURM_ARRAY_TASK_ID" in
  1) MODO=A05 ;;
  2) MODO=2000 ;;
  3) MODO=3000 ;;
  *) echo "Indice de array inesperado" >&2; exit 2 ;;
esac
echo "Job ${SLURM_JOB_ID}, indice ${SLURM_ARRAY_TASK_ID}, modo ${MODO}, nodo $(hostname), inicio $(date)"
/mnt/beegfs/apps/r-4.5.1/bin/Rscript --vanilla scripts/A_Analisis_SingleCell/06b_reexportar_figuras_legibles.R "$MODO"
echo "FIN $(date)"
