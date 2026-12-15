suppressPackageStartupMessages({
    library(tximport)
    library(DESeq2)
})

samples <- c(
    "WT_1", "WT_2", "WT_3", "WT_4", "WT_5", "WT_6",
    "snf2_1", "snf2_2", "snf2_3", "snf2_4", "snf2_5", "snf2_7"
)

files <- file.path("results/salmon", samples, "quant.sf")
names(files) <- samples

meta <- read.delim(
    "/dgxb_home/mulsf2982/genomics/assignments/transcriptome/samples.tsv"
)
meta <- meta[match(samples, meta$sample), ]
rownames(meta) <- meta$sample
meta$condition <- factor(meta$condition, levels = c("WT", "snf2"))

tx2gene <- read.delim("results/tx2gene.tsv", header = FALSE)

txi <- tximport(
    files,
    type = "salmon",
    tx2gene = tx2gene,
    dropInfReps = TRUE
)

dds <- DESeqDataSetFromTximport(
    txi,
    colData = meta,
    design = ~condition
)

dds <- DESeq(dds)
vsd <- vst(dds, blind = TRUE)

hc <- hclust(dist(t(assay(vsd))), method = "complete")

pdf("analysis/heatmap/sample_dendrogram.pdf", width = 9, height = 6)

plot(
    hc,
    main = "Hierarchical Clustering of WT and snf2 Samples",
    xlab = "Samples",
    sub = "Variance-stabilized expression across all genes",
    ylab = "Euclidean distance",
    cex = 0.9
)

dev.off()

cat("Dendrogram saved successfully.\n")
