# RNA-seq Differential Expression Analysis: WT vs snf2

## Project Overview

This project investigates transcriptional differences between wild-type (WT) and snf2 mutant strains of Saccharomyces cerevisiae using RNA-seq data.

The objective is to identify differentially expressed genes and explore biological processes associated with the observed expression changes.

## Dataset

- Organism: Saccharomyces cerevisiae
- Reference: R64-1-1 cDNA transcriptome
- Total samples: 12
- WT samples: 6
- snf2 samples: 6
- Data type: Single-end RNA-seq

## Bioinformatics Workflow

1. Quality control and trimming using fastp.
2. Transcriptome indexing using Salmon.
3. Transcript quantification using Salmon.
4. Transcript-to-gene mapping using tximport.
5. Differential expression analysis using DESeq2.
6. PCA and volcano plot visualisation.
7. Gene annotation using Saccharomyces Genome Database (SGD) resources.
8. Gene Ontology (GO) enrichment analysis.
9. Variance-stabilised expression heatmap and hierarchical sample clustering.

## Differential Expression Results

- Genes analysed: 6,571
- Significant genes: 136
- Upregulated genes: 30
- Downregulated genes: 106
- Adjusted p-value cutoff: 0.05

Log2 fold changes represent snf2 relative to WT. Positive values indicate higher expression in snf2, while negative values indicate lower expression.

**Parameter note:** The original SLURM log does not establish which LFC-threshold configuration was used for the original DESeq2 run. Therefore, the LFC threshold is not asserted here.

## Gene Ontology Enrichment

The propagated GO enrichment analysis reported:

- Annotated background genes: 5,618
- Upregulated genes analysed: 24
- Downregulated genes analysed: 99
- Eligible GO terms tested per direction: 3,785
- Significantly enriched upregulated GO terms: 0
- Significantly enriched downregulated GO terms: 28

Benjamini-Hochberg correction was used for multiple testing. GO annotations were propagated through is_a and part_of relationships.

Downregulated genes were enriched for annotations associated with fungal-type cell wall, cell-wall organisation, extracellular region, phosphate and polyphosphate metabolism, phosphate transport, and related functions.

These are overlapping hierarchical GO categories, not necessarily 28 independent biological pathways.

## Figures

| Figure | File |
|---|---|
| Volcano plot | final_submission/figures/01_volcano.pdf |
| PCA | final_submission/figures/02_pca.pdf |
| Top 40 DEG heatmap | final_submission/figures/03_DEG_heatmap_top40.pdf |
| Sample dendrogram | final_submission/figures/04_sample_dendrogram.pdf |
| GO enrichment dot plot | final_submission/figures/05_GO_downregulated_dotplot.pdf |

## Results and Tables

The final_submission/tables/ directory contains:

- de_results.tsv — differential expression results.
- annotated_significant_genes.tsv — annotated significant genes.
- upregulated_genes.tsv — upregulated genes.
- downregulated_genes.tsv — downregulated genes.
- GO_up_propagated_significant.tsv — significant upregulated GO terms.
- GO_down_propagated_significant.tsv — significant downregulated GO terms.
- significant_genes_VST.tsv — variance-stabilised expression matrix.
- significant_genes_Zscores.tsv — row-wise standardised expression matrix.

## Reproducibility and Project Structure

- final_submission/workflow/ — Snakemake workflow, SLURM submission script, configuration files, and Conda environment specifications.
- final_submission/scripts/ — main analysis scripts.
- final_submission/analysis/ — downstream GO and heatmap analysis scripts, gene lists, and annotation resources.
- final_submission/tables/ — result tables.
- final_submission/figures/ — final figures.
- final_submission/PROJECT_RESULTS_SUMMARY.txt — consolidated results summary.

The primary RNA-seq workflow was executed on the university HPC cluster using Snakemake. The heatmap and sample dendrogram were reconstructed from existing Salmon quantification files and sample metadata.

## Tools and Software

- Snakemake
- fastp
- Salmon
- tximport
- DESeq2
- R
- Python
- SGD Gene Ontology annotations

## Interpretation

The analysis identified transcriptional differences associated with the snf2 mutant condition. Downregulated genes showed enrichment for cell-wall-related, extracellular, and phosphate-related GO annotations.

These findings indicate associations in gene-expression patterns and do not independently establish direct molecular mechanisms or causality.
