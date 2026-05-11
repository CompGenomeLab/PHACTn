#!/bin/bash
#SBATCH --job-name=workflow
#SBATCH --nodes=1
#SBATCH --account=adelab
#SBATCH --partition=genomics
#SBATCH --qos=adelab
#SBATCH --mem=16GB
#SBATCH --cpus-per-task=4
#SBATCH -o ./logs/workflow/%x-%j-slurm.out
#SBATCH -e ./logs/workflow/%x-%j-slurm.err
#SBATCH --time=2-00:00:00
##BATCH --nodelist=cn20


snakemake --profile ../config/hpc --use-conda --jobs 50 --keep-going
