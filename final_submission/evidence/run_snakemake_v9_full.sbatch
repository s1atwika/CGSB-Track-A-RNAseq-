#!/bin/bash
#SBATCH --job-name=cgsb_v9_full
#SBATCH --partition=cpu_student
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=slurm-v9-full-%j.out

set -eo pipefail

cd "$SLURM_SUBMIT_DIR"

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate cgsb

echo "Snakemake version:"
snakemake --version

snakemake \
    --cores "$SLURM_CPUS_PER_TASK" \
    --software-deployment-method conda \
    --rerun-incomplete \
    --forceall \
    --latency-wait 60 \
    --config \
    samples=/dgxb_home/mulsf2982/genomics/assignments/transcriptome/samples.tsv \
    reads_dir=/dgxb_home/mulsf2982/genomics/assignments/transcriptome/rnaseq \
    transcriptome=/dgxb_home/mulsf2982/genomics/assignments/transcriptome/ref/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz
