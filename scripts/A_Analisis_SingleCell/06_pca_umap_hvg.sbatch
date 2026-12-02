#!/bin/bash
#SBATCH --job-name=BioII_A06_HVG
#SBATCH --partition=ngen-ko
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=14:00:00
#SBATCH --array=1-2%1
#SBATCH --output=logs/A_Analisis_SingleCell/06_pca_umap_comparacion/slurm_%A_%a.out
#SBATCH --error=logs/A_Analisis_SingleCell/06_pca_umap_comparacion/slurm_%A_%a.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
unset R_HOME
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=1
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
if [[ "$SLURM_ARRAY_TASK_ID" == '1' ]]; then HVG=2000; else HVG=3000; fi
echo "Job ${SLURM_JOB_ID} HVG=${HVG} en $(hostname), inicio $(date)"
/mnt/beegfs/apps/r-4.5.1/bin/Rscript --vanilla scripts/A_Analisis_SingleCell/06_pca_umap_hvg.R "$HVG"
echo "Fin $(date)"
