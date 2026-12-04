# ============================================================
# RNA-seq analysis
# Phase 5.7 - Low-expression filtering
# ============================================================

# 1. Load validated raw data ---------------------------------

raw_data <- readRDS(
    "results/statistics/import/raw_data.rds"
)

count_matrix <- raw_data$count_matrix
sample_metadata <- raw_data$sample_metadata
gene_annotation <- raw_data$gene_annotation

# 2. Filtering parameters ------------------------------------

min_count <- 10L
min_samples <- 3L

cat("Minimum count:", min_count, "\n")
cat("Minimum samples:", min_samples, "\n")

# 3. Apply low-expression filtering --------------------------

samples_above_threshold <- rowSums(
    count_matrix >= min_count
)

keep <- samples_above_threshold >= min_samples

filtered_counts <- count_matrix[
    keep,
    ,
    drop = FALSE
]

filtered_annotation <- gene_annotation[
    keep,
    ,
    drop = FALSE
]

cat("\nDimensions before filtering:\n")
print(dim(count_matrix))

cat("\nDimensions after filtering:\n")
print(dim(filtered_counts))

cat("\nRetained genes:", sum(keep), "\n")
cat("Removed genes:", sum(!keep), "\n")

cat(
    "Retained percentage:",
    round(100 * mean(keep), 2),
    "%\n"
)


# 4. Document filtering decisions ----------------------------

filtering_report <- data.frame(
    gene_id = rownames(count_matrix),
    gene_type = gene_annotation$gene_type,
    gene_name = gene_annotation$gene_name,
    total_counts = rowSums(count_matrix),
    mean_count = rowMeans(count_matrix),
    detected_samples = rowSums(count_matrix > 0),
    samples_above_threshold = samples_above_threshold,
    retained = keep,
    filtering_status = ifelse(
        keep,
        "retained",
        ifelse(
            rowSums(count_matrix) == 0,
            "all_zero",
            "low_expression"
        )
    )
)

cat("\nFiltering status:\n")
print(table(filtering_report$filtering_status))

# 5. Evaluate count retention --------------------------------

sample_filtering_summary <- data.frame(
    sample = colnames(count_matrix),
    condition = sample_metadata$condition,
    counts_before = colSums(count_matrix),
    counts_after = colSums(filtered_counts)
)

sample_filtering_summary$counts_removed <-
    sample_filtering_summary$counts_before -
    sample_filtering_summary$counts_after

sample_filtering_summary$retained_pct <- round(
    100 * sample_filtering_summary$counts_after /
        sample_filtering_summary$counts_before,
    4
)

cat("\nCount retention per sample:\n")
print(sample_filtering_summary, row.names = FALSE)

cat(
    "\nGlobal count retention:",
    round(
        100 * sum(filtered_counts) / sum(count_matrix),
        4
    ),
    "%\n"
)

# 6. Filtering impact by gene type ---------------------------

gene_type_summary <- as.data.frame.matrix(
    table(
        gene_annotation$gene_type,
        factor(
            keep,
            levels = c(FALSE, TRUE),
            labels = c("removed", "retained")
        )
    )
)

gene_type_summary$gene_type <- rownames(gene_type_summary)

gene_type_summary$total <-
    gene_type_summary$removed +
    gene_type_summary$retained

gene_type_summary$retained_pct <- round(
    100 * gene_type_summary$retained /
        gene_type_summary$total,
    2
)

gene_type_summary <- gene_type_summary[, c(
    "gene_type",
    "total",
    "retained",
    "removed",
    "retained_pct"
)]

cat("\nFiltering impact by gene type:\n")
print(gene_type_summary, row.names = FALSE)

# 7. Validate filtered data ----------------------------------

stopifnot(
    nrow(filtered_counts) == sum(keep),

    ncol(filtered_counts) == ncol(count_matrix),

    identical(
        colnames(filtered_counts),
        colnames(count_matrix)
    ),

    identical(
        rownames(filtered_counts),
        rownames(filtered_annotation)
    ),

    identical(
        colnames(filtered_counts),
        rownames(sample_metadata)
    ),

    all(
        rowSums(filtered_counts >= min_count) >=
            min_samples
    ),

    all(
        rowSums(
            count_matrix[!keep, , drop = FALSE] >= min_count
        ) < min_samples
    ),

    !anyNA(filtered_counts),

    all(filtered_counts >= 0),

    all(filtered_counts == floor(filtered_counts)),

    identical(
        filtered_counts,
        count_matrix[keep, , drop = FALSE]
    ),

    all(
        colSums(count_matrix) ==
            colSums(filtered_counts) +
            colSums(count_matrix[!keep, , drop = FALSE])
    )
)

cat("\nFiltered data validation: PASS\n")


# 8. Export filtering results --------------------------------

output_dir <- "results/statistics/filtering"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

# Save filtered R objects

saveRDS(
    list(
        count_matrix = filtered_counts,
        sample_metadata = sample_metadata,
        gene_annotation = filtered_annotation,
        filtering_parameters = list(
            min_count = min_count,
            min_samples = min_samples
        )
    ),
    file.path(output_dir, "filtered_data.rds")
)

# Export gene-level filtering decisions

write.table(
    filtering_report,
    file.path(output_dir, "filtering_report.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# Export sample-level summary

write.table(
    sample_filtering_summary,
    file.path(output_dir, "sample_filtering_summary.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# Export gene type summary

write.table(
    gene_type_summary,
    file.path(output_dir, "gene_type_summary.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

cat("\nFiltering completed successfully.\n")