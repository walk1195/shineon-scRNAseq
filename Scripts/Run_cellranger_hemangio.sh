#!/bin/bash
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH --partition=agsmall
#SBATCH --mem=70000mb
#SBATCH --time=24:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=walk1195@umn.edu
#SBATCH --job-name=cellranger_hemangio
#SBATCH --account=modianoj
#SBATCH --array=1-4 # 4 samples


module load umgc/1.0
module load cellranger

# Change wkdir to output folder
OUT_DIR="/projects/standard/modianoj/shared/walk1195/shineone/Cellranger_Out/"
cd ${OUT_DIR}

# Get current sample
SAMP_LIST="/projects/standard/modianoj/shared/walk1195/shineon/project_051_samples.txt"
SAMPLE_NAME="$(sed "${SLURM_ARRAY_TASK_ID}q;d" ${SAMP_LIST})"

REF_DIR="/projects/standard/modianoj/shared/walk1195/canfam4_Y_genome/canFam4_Y_cellranger"
FASTQ_DIR="/scratch.global/walk1195/shineon/"


echo ${SAMPLE_NAME}
cellranger count --id="cellranger_"${SAMPLE_NAME} \
--transcriptome=${REF_DIR} \
--fastqs=${FASTQ_DIR} \
--sample=${SAMPLE_NAME} \
--create-bam true --localcores=32 \
--localmem=72 \
--output-dir=${OUT_DIR}











