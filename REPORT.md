# Track A — RNA-seq Parameter Exploration Report

## 1. Objective

The objective was to evaluate how changing DESeq2 parameters affects the number of genes identified as differentially expressed in the yeast RNA-seq dataset. The dataset contains 12 samples: six WT and six snf2 samples.

## 2. Default analysis

The default configuration used:

- DESeq2 adjusted p-value threshold: 0.05
- DESeq2 log2 fold-change threshold: 0

The default output contained 2,253 genes with adjusted p-value below 0.05 and 1,657 genes below 0.01.

## 3. Parameter experiments

### Experiment 1 — Change the log2 fold-change threshold

The DESeq2 `lfc_threshold` was changed from 0 to 1, while the adjusted p-value threshold remained 0.05.

The result contained 136 genes with adjusted p-value below 0.05 and 102 below 0.01.

This stricter effect-size threshold substantially reduced the number of genes identified as significant compared with the default analysis.

Parameter file: `final_submission/parameter_experiments/before_padj/my_params.yaml`

### Experiment 2 — Change the adjusted p-value threshold

The adjusted p-value threshold was changed from 0.05 to 0.01 while keeping `lfc_threshold` at 1.

The result contained 135 genes with adjusted p-value below 0.05 and 102 below 0.01.

Compared with Experiment 1, the number of genes below the 0.05 reporting cutoff changed slightly. The experiment used a stricter significance setting, and the DESeq2 output was regenerated.

Parameter file: `final_submission/parameter_experiments/padj001_corrected/my_params_padj001.yaml`

## 4. Results comparison

| Analysis | lfc_threshold | padj setting | Genes with output padj < 0.05 | Genes with output padj < 0.01 |
|---|---:|---:|---:|---:|
| Default | 0 | 0.05 | 2,253 | 1,657 |
| Experiment 1 | 1 | 0.05 | 136 | 102 |
| Experiment 2 | 1 | 0.01 | 135 | 102 |

The large reduction between the default analysis and Experiment 1 is associated with increasing the fold-change threshold from 0 to 1. Experiment 2 then changes the adjusted p-value setting while retaining the fold-change threshold of 1.

## 5. Reproducibility

The experiments were executed using the Snakemake workflow on the HPC cluster. The corrected adjusted-p-value experiment completed successfully as SLURM job 47196. Its log records that the DESeq2 rule was rerun because its parameters had changed.

The default run completed successfully as SLURM job 47198. Its configuration and job log are preserved in the default experiment folder.

## 6. Conclusion

The analysis demonstrates that DESeq2 parameter choices can substantially affect differential-expression results. Increasing the fold-change threshold from 0 to 1 produced a much smaller set of significant genes. Changing the adjusted p-value setting from 0.05 to 0.01 while retaining the fold-change threshold of 1 produced a small difference in the reported result counts.

The parameter files, output tables, plots and SLURM logs are retained in `final_submission/parameter_experiments/` for inspection and reproducibility.

## 7. Figures and supporting outputs

- Default PCA and volcano plots: `final_submission/parameter_experiments/default/`
- LFC-threshold experiment outputs: `final_submission/parameter_experiments/before_padj/`
- Adjusted-p-value experiment outputs: `final_submission/parameter_experiments/padj001_corrected/`

## 8. Parameter experiment plots

### Default analysis
- [Default PCA plot](final_submission/parameter_experiments/default/pca.pdf)
- [Default volcano plot](final_submission/parameter_experiments/default/volcano.pdf)

### LFC threshold = 1
- [LFC experiment PCA plot](final_submission/parameter_experiments/before_padj/pca.pdf)
- [LFC experiment volcano plot](final_submission/parameter_experiments/before_padj/volcano.pdf)

### padj = 0.01, lfc_threshold = 1
- [Adjusted p-value experiment PCA plot](final_submission/parameter_experiments/padj001_corrected/pca.pdf)
- [Adjusted p-value experiment volcano plot](final_submission/parameter_experiments/padj001_corrected/volcano.pdf)
