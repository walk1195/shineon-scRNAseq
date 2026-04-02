#!/bin/bash
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --partition=msismall
#SBATCH --mem=70000mb
#SBATCH --time=2:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=walk1195@umn.edu
#SBATCH --job-name=shineon_seurat_pipeline
#SBATCH -o seurat_%A_%a.out
#SBATCH -e seurat_%A_%a.err
#SBATCH --account=modianoj
#SBATCH --array=2,3,8

module load R/4.4.0-openblas-rocky8

SAMPLE_LIST="sample_metadata.csv"
LINE="$(sed "${SLURM_ARRAY_TASK_ID}q;d" ${SAMPLE_LIST})"
# Sample ID
SAMPLE="$(echo $LINE | cut -f 1 -d ',' )"
# Project ID
PROJECT="$(echo $LINE | cut -f 2 -d ',' )"
# TYPE
TYPE="$(echo $LINE | cut -f 3 -d ',' )"
# DX
DX="$(echo $LINE | cut -f 4 -d ',' )"

echo $SAMPLE
echo $PROJECT
echo $TYPE
echo $DX

Rscript Shineon_process_scRNAseq.R -s ${SAMPLE} -p ${PROJECT} -t ${TYPE} -d ${DX}