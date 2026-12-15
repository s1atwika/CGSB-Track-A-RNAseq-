suppressPackageStartupMessages({
    library(tximport)
    library(DESeq2)
    library(ggplot2)
})

cat("Starting heatmap generation...\n")

# 1. Define the 12 samples
sample_names <- c(
    "WT_1", "WT_2", "WT_3", "WT_4", "WT_5", "WT_6",
    "snf2_1", "snf2_2", "snf2_3", "snf2_4", "snf2_5", "snf2_7"
)

files <- file.path("results/salmon", sample_names, "quant.sf")
names(files) <- sample_names

stopifnot(all(file.exists(files)))

# 2. Load sample metadata
meta <- read.delim(
    "/dgxb_home/mulsf2982/genomics/assignments/transcriptome/samples.tsv"
)

meta <- meta[match(sample_names, meta$sample), ]
rownames(meta) <- meta$sample
meta$condition <- factor(meta$condition, levels = c("WT", "snf2"))

stopifnot(identical(rownames(meta), sample_names))
stopifnot(!any(is.na(meta$condition)))

# 3. Import transcript-to-gene mapping
tx2gene <- read.delim(
    "results/tx2gene.tsv",
    header = FALSE,
    stringsAsFactors = FALSE
)

# 4. Import existing Salmon quantifications
txi <- tximport(
    files,
    type = "salmon",
    tx2gene = tx2gene,
    dropInfReps = TRUE
)

# 5. Reconstruct DESeq2 dataset and calculate VST
dds <- DESeqDataSetFromTximport(
    txi,
    colData = meta,
    design = ~condition
)

dds <- DESeq(dds)

vsd <- vst(dds, blind = TRUE)
vst_matrix <- assay(vsd)

cat("VST matrix dimensions:", dim(vst_matrix), "\n")

# 6. Load significant genes from the original DESeq2 results
de <- read.delim("results/deseq2/de_results.tsv")

sig <- de[!is.na(de$padj) & de$padj < 0.05, ]
sig <- sig[order(sig$padj), ]

genes <- intersect(sig$gene, rownames(vst_matrix))

cat("Significant genes in original results:", nrow(sig), "\n")
cat("Significant genes found in VST matrix:", length(genes), "\n")

if (length(genes) == 0) {
    stop("No significant genes matched the VST matrix.")
}

# 7. Extract VST values for significant genes
mat <- vst_matrix[genes, sample_names, drop = FALSE]

# Save all significant genes' VST expression values
write.table(
    data.frame(gene = rownames(mat), mat, check.names = FALSE),
    "analysis/heatmap/significant_genes_VST.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# 8. Calculate row-wise Z-scores
zmat <- t(scale(t(mat)))
zmat[!is.finite(zmat)] <- 0

write.table(
    data.frame(gene = rownames(zmat), zmat, check.names = FALSE),
    "analysis/heatmap/significant_genes_Zscores.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# 9. Select top 40 genes by adjusted p-value for the main figure
top_genes <- head(sig$gene[sig$gene %in% rownames(zmat)], 40)
plot_mat <- zmat[top_genes, , drop = FALSE]

# 10. Hierarchical clustering of genes and samples
row_order <- rownames(plot_mat)[
    hclust(dist(plot_mat))$order
]

col_order <- colnames(plot_mat)[
    hclust(dist(t(plot_mat)))$order
]

plot_mat <- plot_mat[row_order, col_order, drop = FALSE]

# 11. Prepare sample labels and plotting data
sample_info <- data.frame(
    sample = col_order,
    condition = as.character(meta[col_order, "condition"])
)

plot_data <- expand.grid(
    gene = rownames(plot_mat),
    sample = colnames(plot_mat),
    stringsAsFactors = FALSE
)

plot_data$zscore <- mapply(
    function(g, s) plot_mat[g, s],
    plot_data$gene,
    plot_data$sample
)

plot_data$gene <- factor(
    plot_data$gene,
    levels = rev(rownames(plot_mat))
)

plot_data$sample <- factor(
    plot_data$sample,
    levels = col_order
)

sample_labels <- setNames(
    paste0(sample_info$sample, "\n", sample_info$condition),
    sample_info$sample
)

# 12. Generate heatmap
p <- ggplot(plot_data, aes(x = sample, y = gene, fill = zscore)) +
    geom_tile(color = "white", linewidth = 0.15) +
    scale_fill_gradient2(
        low = "blue",
        mid = "white",
        high = "red",
        midpoint = 0,
        name = "Row Z-score"
    ) +
    scale_x_discrete(labels = sample_labels) +
    labs(
        title = "Differential Gene Expression: WT vs snf2",
        subtitle = paste("Top", nrow(plot_mat),
                         "significant genes across 12 samples"),
        x = "Samples",
        y = "Genes"
    ) +
    theme_minimal(base_size = 10) +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 5),
        panel.grid = element_blank(),
        plot.title = element_text(face = "bold")
    )

ggsave(
    "analysis/heatmap/DEG_heatmap_top40.png",
    p,
    width = 11,
    height = 12,
    dpi = 300
)

ggsave(
    "analysis/heatmap/DEG_heatmap_top40.pdf",
    p,
    width = 11,
    height = 12
)

cat("\nHEATMAP GENERATION COMPLETED\n")
cat("Significant genes:", length(genes), "\n")
cat("Genes displayed:", nrow(plot_mat), "\n")
cat("Samples:", ncol(plot_mat), "\n")
