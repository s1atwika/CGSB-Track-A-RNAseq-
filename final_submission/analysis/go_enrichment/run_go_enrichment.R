
# GO over-representation analysis for S. cerevisiae
# Hypergeometric test + Benjamini-Hochberg correction

go_dir <- "analysis/go_enrichment"

# Read input files
background <- scan("analysis/background_genes.txt",
                   what = character(), quiet = TRUE)

up <- read.delim("analysis/upregulated_genes.tsv",
                 stringsAsFactors = FALSE)

down <- read.delim("analysis/downregulated_genes.tsv",
                   stringsAsFactors = FALSE)

mapping <- read.delim(file.path(go_dir, "gene2go.tsv"),
                      header = FALSE,
                      sep = "\t",
                      quote = "",
                      fill = TRUE,
                      stringsAsFactors = FALSE)

colnames(mapping) <- c("gene", "GO", "aspect", "description")

# Remove duplicate and invalid mappings
mapping <- unique(mapping[
    !is.na(mapping$gene) &
    !is.na(mapping$GO) &
    mapping$GO != "" &
    mapping$aspect %in% c("P", "F", "C"),
])

# Restrict background to genes with GO annotations
annotated_background <- intersect(
    unique(background),
    unique(mapping$gene)
)

# Restrict foreground lists to annotated background genes
up_genes <- intersect(unique(up$Systematic_ID), annotated_background)
down_genes <- intersect(unique(down$Systematic_ID), annotated_background)

cat("Total tested genes:", length(background), "\n")
cat("Annotated background genes:", length(annotated_background), "\n")
cat("Annotated upregulated genes:", length(up_genes), "\n")
cat("Annotated downregulated genes:", length(down_genes), "\n")

# Keep only GO annotations belonging to the tested background
mapping <- mapping[mapping$gene %in% annotated_background, ]

# Hypergeometric enrichment function
run_enrichment <- function(selected_genes, direction) {

    N <- length(annotated_background)
    n <- length(selected_genes)

    if (n == 0) {
        stop(paste("No annotated genes for", direction))
    }

    results <- list()
    idx <- 1

    for (aspect in c("P", "F", "C")) {

        aspect_map <- mapping[mapping$aspect == aspect, ]

        terms <- unique(aspect_map$GO)

        for (term in terms) {

            term_genes <- unique(aspect_map$gene[
                aspect_map$GO == term
            ])

            term_genes <- intersect(term_genes, annotated_background)

            K <- length(term_genes)
            overlap <- intersect(selected_genes, term_genes)
            k <- length(overlap)

            # Avoid very broad or very small GO categories
            if (K < 5 || K > 500 || k == 0) next

            p_value <- phyper(
                k - 1,
                K,
                N - K,
                n,
                lower.tail = FALSE
            )

            descriptions <- unique(aspect_map$description[
                aspect_map$GO == term &
                aspect_map$description != ""
            ])

            description <- if (length(descriptions) > 0) {
                descriptions[1]
            } else {
                NA_character_
            }

            results[[idx]] <- data.frame(
                Direction = direction,
                Aspect = aspect,
                GO_ID = term,
                Description = description,
                Selected_Genes = n,
                Background_Genes = N,
                GO_Genes_In_Background = K,
                Overlap = k,
                Fold_Enrichment = (k / n) / (K / N),
                P_Value = p_value,
                Genes = paste(sort(overlap), collapse = ";"),
                stringsAsFactors = FALSE
            )

            idx <- idx + 1
        }
    }

    if (length(results) == 0) {
        return(data.frame())
    }

    output <- do.call(rbind, results)

    # Correct across all tested GO terms for this direction
    output$Adjusted_P_Value <- p.adjust(
        output$P_Value,
        method = "BH"
    )

    output <- output[order(output$Adjusted_P_Value,
                           output$P_Value), ]

    output
}

# Run upregulated and downregulated analyses separately
up_results <- run_enrichment(up_genes, "Upregulated")
down_results <- run_enrichment(down_genes, "Downregulated")

# Save complete results
write.table(
    up_results,
    file.path(go_dir, "GO_upregulated_all.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    down_results,
    file.path(go_dir, "GO_downregulated_all.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Save statistically significant results
up_sig <- up_results[up_results$Adjusted_P_Value < 0.05, ]
down_sig <- down_results[down_results$Adjusted_P_Value < 0.05, ]

write.table(
    up_sig,
    file.path(go_dir, "GO_upregulated_significant.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    down_sig,
    file.path(go_dir, "GO_downregulated_significant.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Summary
summary_lines <- c(
    "GO ENRICHMENT ANALYSIS SUMMARY",
    "==============================",
    paste("Tested background:", length(background)),
    paste("Annotated background:", length(annotated_background)),
    paste("Annotated upregulated genes:", length(up_genes)),
    paste("Annotated downregulated genes:", length(down_genes)),
    paste("Upregulated GO terms tested:", nrow(up_results)),
    paste("Downregulated GO terms tested:", nrow(down_results)),
    paste("Significant upregulated GO terms (BH < 0.05):", nrow(up_sig)),
    paste("Significant downregulated GO terms (BH < 0.05):", nrow(down_sig))
)

writeLines(summary_lines, file.path(go_dir, "GO_summary.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")

