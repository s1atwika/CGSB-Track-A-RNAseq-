#!/bin/bash
#SBATCH --job-name=cgsb_smk
#SBATCH --partition=cpu_student
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=slurm-%j.out

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate snakemake

PARAM_FILE="${1:-}"
EXTRA_ARGS=()

if [[ -n "$PARAM_FILE" ]]; then
    EXTRA_ARGS+=(--configfile "$PARAM_FILE")
fi

snakemake \
    --cores "$SLURM_CPUS_PER_TASK" \
    --use-conda \
    --conda-frontend conda \
    --rerun-incomplete \
    "${EXTRA_ARGS[@]}" \
    --config \
    samples=/dgxb_home/mulsf2982/genomics/assignments/transcriptome/samples.tsv \
    reads_dir=/dgxb_home/mulsf2982/genomics/assignments/transcriptome/rnaseq \
    transcriptome=/dgxb_home/mulsf2982/genomics/assignments/transcriptome/ref/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz
