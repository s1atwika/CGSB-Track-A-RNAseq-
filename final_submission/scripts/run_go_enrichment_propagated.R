
go_dir <- "analysis/go_enrichment"

# Read tested background and DE gene lists
background <- unique(scan(
    "analysis/background_genes.txt",
    what = character(),
    quiet = TRUE
))

up <- read.delim(
    "analysis/upregulated_genes.tsv",
    stringsAsFactors = FALSE
)

down <- read.delim(
    "analysis/downregulated_genes.tsv",
    stringsAsFactors = FALSE
)

# Read ontology-propagated mapping
mapping <- read.delim(
    file.path(go_dir, "gene2go_propagated.tsv"),
    stringsAsFactors = FALSE
)

# Restrict background to genes with propagated GO annotations
annotated_background <- intersect(
    background,
    unique(mapping$gene)
)

# Foreground genes must belong to the annotated background
up_genes <- intersect(
    unique(up$Systematic_ID),
    annotated_background
)

down_genes <- intersect(
    unique(down$Systematic_ID),
    annotated_background
)

# Remove generic ontology roots
root_terms <- c(
    "GO:0008150",
    "GO:0003674",
    "GO:0005575"
)

mapping <- unique(mapping[
    mapping$gene %in% annotated_background &
    mapping$GO %in% names(which(table(mapping$GO) > 0)) &
    !mapping$GO %in% root_terms &
    mapping$aspect %in% c("P", "F", "C"),
])

cat("Tested background:", length(background), "\n")
cat("Annotated background:", length(annotated_background), "\n")
cat("Annotated upregulated genes:", length(up_genes), "\n")
cat("Annotated downregulated genes:", length(down_genes), "\n")

run_enrichment <- function(selected_genes, direction) {

    N <- length(annotated_background)
    n <- length(selected_genes)

    if (n == 0) {
        stop(paste("No annotated genes for", direction))
    }

    output <- list()
    idx <- 1

    for (aspect in c("P", "F", "C")) {

        aspect_map <- mapping[
            mapping$aspect == aspect,
        ]

        terms <- sort(unique(aspect_map$GO))

        for (term in terms) {

            term_rows <- aspect_map[
                aspect_map$GO == term,
            ]

            term_genes <- unique(term_rows$gene)

            K <- length(intersect(
                term_genes,
                annotated_background
            ))

            # Keep the same eligibility limits for every tested term
            if (K < 5 || K > 500) next

            overlap_genes <- intersect(
                selected_genes,
                term_genes
            )

            k <- length(overlap_genes)

            # Include zero-overlap terms in multiple-testing correction
            p_value <- if (k == 0) {
                1
            } else {
                phyper(
                    k - 1,
                    K,
                    N - K,
                    n,
                    lower.tail = FALSE
                )
            }

            output[[idx]] <- data.frame(
                Direction = direction,
                Aspect = aspect,
                GO_ID = term,
                Description = term_rows$GO_name[1],
                Selected_Genes = n,
                Background_Genes = N,
                GO_Genes_In_Background = K,
                Overlap = k,
                Fold_Enrichment = (k / n) / (K / N),
                P_Value = p_value,
                Genes = paste(
                    sort(overlap_genes),
                    collapse = ";"
                ),
                stringsAsFactors = FALSE
            )

            idx <- idx + 1
        }
    }

    if (length(output) == 0) {
        stop("No eligible GO terms found.")
    }

    result <- do.call(rbind, output)

    # BH correction across all eligible terms in this direction
    result$Adjusted_P_Value <- p.adjust(
        result$P_Value,
        method = "BH"
    )

    result <- result[
        order(result$Adjusted_P_Value, result$P_Value),
    ]

    result
}

# Run both directions
up_results <- run_enrichment(up_genes, "Upregulated")
down_results <- run_enrichment(down_genes, "Downregulated")

# Significant terms
up_sig <- up_results[
    up_results$Adjusted_P_Value < 0.05,
]

down_sig <- down_results[
    down_results$Adjusted_P_Value < 0.05,
]

# Save complete and significant results
write.table(
    up_results,
    file.path(go_dir, "GO_up_propagated_all.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    down_results,
    file.path(go_dir, "GO_down_propagated_all.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    up_sig,
    file.path(go_dir, "GO_up_propagated_significant.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    down_sig,
    file.path(go_dir, "GO_down_propagated_significant.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Save summary
summary_lines <- c(
    "ONTOLOGY-PROPAGATED GO ENRICHMENT",
    "=================================",
    paste("Tested background:", length(background)),
    paste("Annotated background:", length(annotated_background)),
    paste("Upregulated genes:", length(up_genes)),
    paste("Downregulated genes:", length(down_genes)),
    paste("Upregulated GO terms tested:", nrow(up_results)),
    paste("Downregulated GO terms tested:", nrow(down_results)),
    paste("Significant upregulated terms:", nrow(up_sig)),
    paste("Significant downregulated terms:", nrow(down_sig)),
    "Multiple-testing correction: Benjamini-Hochberg",
    "Correction performed across all eligible GO terms per direction."
)

writeLines(
    summary_lines,
    file.path(go_dir, "GO_propagated_summary.txt")
)

cat(paste(summary_lines, collapse = "\n"), "\n")

