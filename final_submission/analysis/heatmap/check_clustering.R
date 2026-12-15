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

txi <- tximport(files, type = "salmon", tx2gene = tx2gene, dropInfReps = TRUE)
dds <- DESeqDataSetFromTximport(txi, colData = meta, design = ~condition)
dds <- DESeq(dds)

vsd <- vst(dds, blind = TRUE)
mat <- assay(vsd)

# Sample-to-sample distances
d <- dist(t(mat))
hc <- hclust(d)

cat("Sample clustering order:\n")
print(hc$labels[hc$order])

cat("\nSample distance matrix:\n")
print(round(as.matrix(d), 2))
