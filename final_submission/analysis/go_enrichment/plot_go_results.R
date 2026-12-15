
library(ggplot2)

go_dir <- "analysis/go_enrichment"

results <- read.delim(
    file.path(go_dir, "GO_down_propagated_significant.tsv"),
    stringsAsFactors = FALSE
)

# Select the 15 strongest terms by adjusted p-value
results <- results[
    order(results$Adjusted_P_Value),
]

top <- head(results, 15)

# Prepare readable labels
top$Term <- paste0(
    top$Description,
    " (", top$GO_ID, ")"
)

top$Term <- vapply(
    top$Term,
    function(x) paste(strwrap(x, width = 38), collapse = "\n"),
    character(1)
)

top$Term <- factor(
    top$Term,
    levels = rev(top$Term)
)

top$Significance <- -log10(top$Adjusted_P_Value)

# Dot plot
p <- ggplot(
    top,
    aes(
        x = Fold_Enrichment,
        y = Term,
        size = Overlap,
        colour = Significance
    )
) +
    geom_point(alpha = 0.9) +
    scale_size_continuous(name = "Overlapping genes") +
    scale_colour_gradient(
        low = "skyblue",
        high = "darkred",
        name = expression(-log[10](" adjusted p-value"))
    ) +
    labs(
        title = "GO Enrichment: Downregulated Genes",
        subtitle = "Saccharomyces cerevisiae snf2 mutant vs WT",
        x = "Fold enrichment",
        y = "Gene Ontology term"
    ) +
    theme_bw(base_size = 11) +
    theme(
        plot.title = element_text(face = "bold", size = 14),
        axis.text.y = element_text(size = 9),
        legend.position = "right"
    )

ggsave(
    file.path(go_dir, "GO_downregulated_dotplot.pdf"),
    plot = p,
    width = 12,
    height = 9
)

ggsave(
    file.path(go_dir, "GO_downregulated_dotplot.png"),
    plot = p,
    width = 12,
    height = 9,
    dpi = 300
)

cat("GO enrichment plots generated successfully.\n")
cat("PDF:", file.path(go_dir, "GO_downregulated_dotplot.pdf"), "\n")
cat("PNG:", file.path(go_dir, "GO_downregulated_dotplot.png"), "\n")

