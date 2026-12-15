
go_dir <- "analysis/go_enrichment"

# Read the GO ontology and extract GO ID -> official term name
obo <- readLines(file.path(go_dir, "go-basic.obo"), warn = FALSE)

go_names <- list()
current_id <- NA_character_
current_name <- NA_character_
obsolete <- FALSE

save_term <- function() {
    if (!is.na(current_id) && !is.na(current_name) && !obsolete) {
        go_names[[current_id]] <<- current_name
    }
}

for (line in obo) {

    if (line == "[Term]") {
        save_term()
        current_id <- NA_character_
        current_name <- NA_character_
        obsolete <- FALSE

    } else if (grepl("^id: GO:", line)) {
        current_id <- sub("^id: ", "", line)

    } else if (grepl("^name: ", line)) {
        current_name <- sub("^name: ", "", line)

    } else if (line == "is_obsolete: true") {
        obsolete <- TRUE
    }
}
save_term()

cat("GO ontology terms loaded:", length(go_names), "\n")

# Broad ontology root terms excluded from enrichment reporting
root_terms <- c(
    "GO:0008150", # biological_process
    "GO:0003674", # molecular_function
    "GO:0005575"  # cellular_component
)

correct_results <- function(input_file, output_all, output_sig) {

    results <- read.delim(
        file.path(go_dir, input_file),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )

    if (nrow(results) == 0) {
        warning("No results in ", input_file)
        return(invisible(NULL))
    }

    # Replace the incorrect GAF product-name labels with official GO names
    results$Description <- vapply(
        results$GO_ID,
        function(id) {
            name <- go_names[[id]]
            if (is.null(name)) NA_character_ else name
        },
        character(1)
    )

    # Remove root terms and terms missing from the ontology
    results <- results[
        !results$GO_ID %in% root_terms &
        !is.na(results$Description),
    ]

    # Recalculate BH correction after filtering
    results$Adjusted_P_Value <- p.adjust(
        results$P_Value,
        method = "BH"
    )

    results <- results[
        order(results$Adjusted_P_Value, results$P_Value),
    ]

    significant <- results[
        results$Adjusted_P_Value < 0.05,
    ]

    write.table(
        results,
        file.path(go_dir, output_all),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    write.table(
        significant,
        file.path(go_dir, output_sig),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    cat("\nInput:", input_file, "\n")
    cat("Terms after correction:", nrow(results), "\n")
    cat("Significant terms (BH < 0.05):", nrow(significant), "\n")
}

correct_results(
    "GO_upregulated_all.tsv",
    "GO_upregulated_corrected_all.tsv",
    "GO_upregulated_corrected_significant.tsv"
)

correct_results(
    "GO_downregulated_all.tsv",
    "GO_downregulated_corrected_all.tsv",
    "GO_downregulated_corrected_significant.tsv"
)

cat("\nCorrection complete.\n")
