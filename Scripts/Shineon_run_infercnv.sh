#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH --partition=msibigmem
#SBATCH --mem=200GB # 160gb
#SBATCH --tmp=200GB # 160gb
#SBATCH --time=12:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=walk1195@umn.edu
#SBATCH --job-name=infercnv
#SBATCH -o shineon_infercnv_%x.out
#SBATCH -e shineon_infercnv_%x.err
#SBATCH --account=modianoj


module load R/4.4.0-openblas-rocky8
module load JAGS/4.3.0-gcc7.2.0


Rscript Shineon_run_infercnv_batch.R