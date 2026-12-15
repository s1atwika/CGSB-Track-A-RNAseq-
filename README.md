# RNA-seq Differential Expression Analysis: WT vs snf2

## Project overview

This project investigates transcriptional differences between wild-type
(WT) and snf2 mutant strains of Saccharomyces cerevisiae using single-end
RNA-seq data. The Snakemake workflow performs quality control, transcript
quantification, differential-expression analysis and MultiQC reporting.

## Dataset

- Organism: Saccharomyces cerevisiae
- Reference: Ensembl R64-1-1 cDNA transcriptome
- Samples: 12 (6 WT and 6 snf2)
- Read type: single-end
- Comparison: snf2 relative to WT

Raw FASTQ and reference files are provided on the university HPC
filesystem and are not stored in this repository.

## Workflow

1. fastp quality control and trimming.
2. Salmon transcriptome indexing and quantification.
3. Transcript-to-gene mapping.
4. tximport and DESeq2 differential-expression analysis.
5. PCA and volcano plot generation.
6. MultiQC quality-report aggregation.
7. Gene annotation, GO enrichment, heatmap and sample clustering.

## Default differential-expression results

The default configuration uses padj = 0.05 and lfc_threshold = 0.

- Genes analysed: 6,571
- Significant genes: 2,253
- Upregulated in snf2: 1,027
- Downregulated in snf2: 1,226
- SNF2 (YOR290C) log2 fold change: -10.14
- SNF2 adjusted p-value: 1.53 × 10^-31

The default PCA explains 72% of variance on PC1 and 11% on PC2.
WT and snf2 samples separate along PC1.

## Quality control

- Fastp retained 20,624,190 of 20,713,191 reads (99.57%).
- Salmon mapped 17,130,182 of 20,624,190 retained fragments (83.06%).
- Salmon sample-level mapping rates ranged from 78.51% to 85.79%.

Potential Salmon strand-bias warnings were reported in all samples.
See REPORT.md for the QC limitation and interpretation.

## Parameter experiments

| Analysis | LFC threshold | padj setting | Significant genes |
|---|---:|---:|---:|
| Default | 0 | 0.05 | 2,253 |
| LFC experiment | 1 | 0.05 | 136 |
| Adjusted-p-value experiment | 1 | 0.01 | 102 |

The propagated GO analysis applies to the stricter LFC-threshold
gene set, not the full default set. It reported 28 significant
downregulated GO terms and zero significant upregulated GO terms.
The categories overlap hierarchically.

See REPORT.md for parameter settings, dry-run evidence, figures,
QC metrics and interpretation.

## Main outputs

- final_submission/figures/: analysis figures.
- final_submission/tables/: differential-expression and expression tables.
- final_submission/reports/multiqc/: MultiQC report and supporting data.
- final_submission/results/multiqc/: MultiQC HTML at the requested output path.
- final_submission/parameter_experiments/: preserved default and parameter runs.
- final_submission/evidence/: SLURM output, dry-run evidence and execution logs.
- final_submission/diagrams/: DAG and rulegraph in PDF and DOT formats.

The requested workflow MultiQC output is also included at
results/multiqc/multiqc_report.html.

## Running on the university HPC

The shared raw data, reference and sample sheet must be accessible
at the paths configured for the university cluster. From the project root:

The original full pipeline run used the snakemake environment:

    conda activate snakemake
    sbatch run_snakemake.sbatch

For the definitive, full version-compliant Snakemake 9.24.0 run
(rebuilds all 29 workflow steps from the configured inputs):

    sbatch run_snakemake_v9_full.sbatch

The successful final execution is documented by SLURM job 47208;
its batch script, SLURM output and per-rule logs are preserved in
final_submission/evidence/.

For an incremental Snakemake 9.24.0 rerun that updates only missing
or outdated targets:

    sbatch run_snakemake_v9.sbatch

To run the original batch script with a parameter override:

    sbatch run_snakemake.sbatch path/to/my_params.yaml

Rule-specific Conda environment specifications are in envs/.

## Software-version note

The initial full HPC run (SLURM job 47174) used Snakemake 7.32.4.
The definitive full HPC run (SLURM job 47208) used Snakemake 9.24.0
and completed all 29 workflow steps successfully. Earlier v9 jobs
47206 and 47207 document MultiQC troubleshooting and recovery.
See REPORT.md for the execution history and
final_submission/evidence/ for the successful run script and logs.

## AI-use disclosure

See AI_USE.md.
