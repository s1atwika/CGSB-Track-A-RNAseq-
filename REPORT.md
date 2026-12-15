# Track A: RNA-seq Differential Expression and Parameter Exploration

## 1. Objective and dataset

This project investigates transcriptional differences between WT and snf2
mutant strains of Saccharomyces cerevisiae. It uses 12 single-end RNA-seq
samples (six WT and six snf2) and the R64-1-1 cDNA transcriptome.

The workflow uses fastp, Salmon, tximport, DESeq2 and MultiQC, followed
by gene annotation, GO enrichment and expression visualisation.

## 2. Default analysis

The default configuration uses DESeq2 padj = 0.05 and lfc_threshold = 0.

Of 6,571 analysed genes, 2,253 were significant at padj < 0.05:
1,027 were upregulated and 1,226 were downregulated in snf2 relative to WT.

SNF2 (YOR290C) had a log2 fold change of -10.14 and adjusted p-value
1.53 × 10^-31. This strong downregulation is consistent with the expected
SNF2 deletion and supports the direction of the sample comparison.

The default PCA explains 72% of variance on PC1 and 11% on PC2 (83%
combined). WT and snf2 samples separate clearly along PC1. WT samples
show greater spread along PC2. Because the PCA plot has no sample labels,
an individual outlier cannot be identified from the figure alone.

## 3. Quality control

Fastp retained 20,624,190 of 20,713,191 reads across the 12 samples
(99.57% overall). Sample-level retention ranged from 99.52% to 99.61%.

Salmon mapped 17,130,182 of 20,624,190 retained fragments (83.06%
overall). Sample-level mapping rates ranged from 78.51% (snf2_5) to
85.79% (snf2_3).

Salmon reported a potential strand-bias warning in all 12 samples for
an unstranded protocol. The reported values were approximately 0.516–0.524.
This is a QC limitation to investigate; it does not by itself prove that
quantification failed. Library orientation and Salmon library-type
settings should be reviewed in a follow-up analysis.

## 4. Reproducibility probe (Task 5)

The parameter file my_params.yaml changes lfc_threshold from 0 to 1,
leaving other settings at their defaults.

The command used was:
snakemake -n --configfile my_params.yaml

The university HPC input paths were supplied through command-line
configuration. The dry-run job summary was:

| Rule | Jobs |
|---|---:|
| all | 1 |
| deseq2 | 1 |
| Total | 2 |

DESeq2 was predicted to rerun because its parameters had changed.
The all rule was revisited because its required DESeq2 outputs would
be updated. Fastp, Salmon indexing, Salmon quantification and tx2gene
were not predicted to rerun because their inputs, parameters and
outputs were unchanged. The -n option made this a dry run; it did
not execute jobs.

The captured output is in final_submission/evidence/reproducibility_probe.txt.

## 5. Parameter experiments (Task 6)

Default results are preserved in final_submission/parameter_experiments/default/.

### Experiment 1: LFC threshold

The lfc_threshold was changed from 0 to 1 while keeping padj = 0.05.
The output contained 136 genes at padj < 0.05 and 102 at padj < 0.01.
This stricter effect-size threshold reduced the number of significant
genes compared with the default analysis.

Parameter file:
final_submission/parameter_experiments/before_padj/my_params.yaml

### Experiment 2: Adjusted p-value threshold

The padj setting was changed from 0.05 to 0.01 while keeping
lfc_threshold = 1. At the configured cutoff padj < 0.01, 102 genes
were significant. The output table contains 135 genes at the
descriptive cutoff padj < 0.05; these are different cutoffs.

Parameter file:
final_submission/parameter_experiments/padj001_corrected/my_params_padj001.yaml

SLURM job 47196 completed successfully and records that DESeq2 was
rerun because its parameters had changed.

| Analysis | lfc_threshold | padj setting | Genes at configured cutoff |
|---|---:|---:|---:|
| Default | 0 | 0.05 | 2,253 |
| Experiment 1 | 1 | 0.05 | 136 |
| Experiment 2 | 1 | 0.01 | 102 |

SNF2 remained strongly downregulated in all three analyses, with a
log2 fold change of approximately -10.14. The number of significant
genes depended on the parameter settings. A genome-wide overlap
analysis was not performed, so identical gene sets are not claimed.

### Gene Ontology analysis

The propagated GO analysis in this repository applies to the stricter
LFC-threshold gene set, not the full default set. It used 5,618
annotated background genes, with 24 upregulated and 99 downregulated
genes analysed. It reported zero significantly enriched upregulated
terms and 28 significantly enriched downregulated terms.

Downregulated annotations included fungal-type cell wall, cell-wall
organisation, extracellular region, phosphate/polyphosphate metabolism
and phosphate transport. These are overlapping hierarchical GO
categories, not 28 independent pathways.

## 6. HPC execution and workflow evidence

SLURM job 47174 completed all 29 of 29 workflow steps, including
fastp, Salmon indexing, Salmon quantification, DESeq2 and MultiQC.
Its output is preserved in final_submission/evidence/slurm-47174.out.

SLURM job 47198 was submitted without a parameter override and
successfully updated the default DESeq2 outputs and all target.
It ran two jobs because upstream processing outputs were already
available. Its log and default DESeq2 results are preserved in
final_submission/parameter_experiments/default/.

A subsequent version-compliant execution used Snakemake 9.24.0
through the cgsb environment and run_snakemake_v9.sbatch.

SLURM job 47206 executed 27 of 29 workflow steps, including the
upstream processing and DESeq2 jobs. MultiQC completed, but generated
multiqc_report_1.html because previous report files already existed.
Snakemake expected results/multiqc/multiqc_report.html, so this
filename collision caused job 47206 to exit unsuccessfully.

The MultiQC rule was corrected to include the --force option.
A Snakemake 9 dry-run then showed only two required jobs: multiqc
and all. SLURM job 47207 executed these two jobs, generated the
expected MultiQC HTML report, completed 2 of 2 steps, and exited
successfully with exit code 0:0.

Thus, the v9 workflow targets were completed across the two-job
recovery sequence, rather than in one uninterrupted 29-step batch
job. The v9 batch script and both SLURM logs are preserved in
final_submission/evidence/.

The repository also includes the original batch script, per-rule
logs, MultiQC report, DAG and rulegraph in PDF and DOT formats.

## 7. Software version and limitations

The initial full pipeline execution (SLURM job 47174) used
Snakemake 7.32.4. The assignment handout specifies Snakemake 8 or
later. A subsequent HPC execution used Snakemake 9.24.0, satisfying
this version requirement. The v9 execution is documented above,
including the MultiQC filename collision and successful recovery
through SLURM job 47207.

Other limitations include potential Salmon strand-bias warnings in
all samples and the absence of sample labels on the PCA plot.

## 8. Figures

- Default PCA: final_submission/parameter_experiments/default/pca.pdf
- Default volcano: final_submission/parameter_experiments/default/volcano.pdf
- LFC PCA: final_submission/parameter_experiments/before_padj/pca.pdf
- LFC volcano: final_submission/parameter_experiments/before_padj/volcano.pdf
- Adjusted-p-value PCA: final_submission/parameter_experiments/padj001_corrected/pca.pdf
- Adjusted-p-value volcano: final_submission/parameter_experiments/padj001_corrected/volcano.pdf
- DEG heatmap: final_submission/figures/03_DEG_heatmap_top40.pdf
- Sample dendrogram: final_submission/figures/04_sample_dendrogram.pdf
- GO dot plot: final_submission/figures/05_GO_downregulated_dotplot.pdf
- MultiQC: final_submission/results/multiqc/multiqc_report.html
