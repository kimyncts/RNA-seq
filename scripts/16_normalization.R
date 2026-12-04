# ============================================================
# RNA-seq analysis
# Phase 5.8 - Median of Ratios normalization
# ============================================================

library(DESeq2)
library(ggplot2)
library(tidyr)

# 1. Load filtered data --------------------------------------

filtered_data <- readRDS(
    "results/statistics/filtering/filtered_data.rds"
)

count_matrix <- filtered_data$count_matrix
sample_metadata <- filtered_data$sample_metadata
gene_annotation <- filtered_data$gene_annotation

output_dir <- "results/statistics/normalization"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

stopifnot(
    identical(
        colnames(count_matrix),
        rownames(sample_metadata)
    ),
    identical(
        rownames(count_matrix),
        rownames(gene_annotation)
    ),
    !anyNA(count_matrix),
    all(count_matrix >= 0),
    all(count_matrix == floor(count_matrix))
)

cat("Input dimensions:\n")
print(dim(count_matrix))


# 2. Construct DESeqDataSet -----------------------------------

sample_metadata$condition <- factor(
    sample_metadata$condition,
    levels = c("control", "high_co2", "low_ph")
)

dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = sample_metadata,
    design = ~ condition
)

rowData(dds) <- S4Vectors::DataFrame(
    gene_annotation
)

cat("\nDESeqDataSet:\n")
print(dds)

cat("\nExperimental design:\n")
print(design(dds))

cat("\nCondition levels:\n")
print(levels(dds$condition))

cat("\nSamples per condition:\n")
print(table(dds$condition))

# 3. Estimate size factors ------------------------------------

dds <- estimateSizeFactors(
    dds,
    type = "ratio"
)

size_factors <- sizeFactors(dds)

normalized_counts <- counts(
    dds,
    normalized = TRUE
)

cat("\nMedian of Ratios size factors:\n")
print(size_factors)

cat("\nSize factor distribution:\n")
print(summary(size_factors))

cat("\nNormalized count dimensions:\n")
print(dim(normalized_counts))

# 4. Independently validate size factors ---------------------

# Select genes with strictly positive counts

eligible_genes <- rowSums(
    count_matrix > 0
) == ncol(count_matrix)

eligible_counts <- count_matrix[
    eligible_genes,
    ,
    drop = FALSE
]
cat("\nGenes eligible for size factor estimation:",
    sum(eligible_genes), "\n")

# Compute log geometric means

log_geometric_means <- rowMeans(
    log(eligible_counts)
)

# Compute log ratios

log_ratios <- sweep(
    log(eligible_counts),
    MARGIN = 1,
    STATS = log_geometric_means,
    FUN = "-"
)

# Compute median log ratios and return to original scale

manual_size_factors <- exp(
    apply(log_ratios, 2, median)
)

factor_comparison <- data.frame(
    sample = colnames(count_matrix),
    deseq2_factor = as.numeric(size_factors),
    manual_factor = as.numeric(manual_size_factors),
    absolute_difference = abs(
        size_factors - manual_size_factors
    )
)

cat("\nManual size factor validation:\n")
print(factor_comparison, row.names = FALSE)

stopifnot(
    isTRUE(
        all.equal(
            size_factors,
            manual_size_factors,
            tolerance = 1e-10
        )
    )
)

cat("\nManual size factor validation: PASS\n")

# 5. Compare normalization factors ---------------------------

library_sizes <- colSums(count_matrix)

# Total Count Scaling factors

library_size_factors <- library_sizes /
    exp(mean(log(library_sizes)))

# Center DESeq2 factors for comparable scaling

centered_size_factors <- size_factors /
    exp(mean(log(size_factors)))

normalization_summary <- data.frame(
    sample = colnames(count_matrix),
    condition = sample_metadata$condition,
    library_size = library_sizes,
    library_size_factor = library_size_factors,
    median_ratio_factor = size_factors,
    centered_median_ratio_factor = centered_size_factors,
    relative_difference_pct = 100 * (
        centered_size_factors / library_size_factors - 1
    ),
    normalized_total = colSums(normalized_counts)
)

cat("\nNormalization summary:\n")
print(
    normalization_summary,
    row.names = FALSE,
    digits = 6
)

# 6. Visualization settings ---------------------------------

condition_colors <- c(
    control = "#64748B",
    high_co2 = "#3979BD",
    low_ph = "#0D9488"
)

# 6.1 Size factors by sample --------------------------------

p_factors <- ggplot(
    normalization_summary,
    aes(
        x = sample,
        y = median_ratio_factor,
        fill = condition
    )
) +
    geom_col(width = 0.7) +
    geom_hline(
        yintercept = 1,
        linetype = "dashed"
    ) +
    scale_fill_manual(values = condition_colors) +
    labs(
        title = "Median of Ratios normalization factors",
        x = "Sample",
        y = "Size factor",
        fill = "Condition"
    ) +
    theme_bw(base_size = 12) +
    theme(
        axis.text.x = element_text(
            angle = 45,
            hjust = 1
        )
    )

ggsave(
    file.path(output_dir, "size_factors.png"),
    plot = p_factors,
    width = 10,
    height = 5,
    dpi = 300
)

# 6.2 Compare scaling methods --------------------------------

factor_long <- normalization_summary[, c(
    "sample",
    "condition",
    "library_size_factor",
    "centered_median_ratio_factor"
)]

factor_long <- pivot_longer(
    factor_long,
    cols = c(
        library_size_factor,
        centered_median_ratio_factor
    ),
    names_to = "method",
    values_to = "factor"
)

factor_long$method <- factor(
    factor_long$method,
    levels = c(
        "library_size_factor",
        "centered_median_ratio_factor"
    ),
    labels = c(
        "Total Count Scaling",
        "Median of Ratios"
    )
)

p_comparison <- ggplot(
    factor_long,
    aes(
        x = sample,
        y = factor,
        color = method,
        group = method
    )
) +
    geom_hline(
        yintercept = 1,
        linetype = "dashed",
        color = "grey50"
    ) +
    geom_point(size = 3) +
    geom_line(linewidth = 0.7) +
    scale_color_manual(
        values = c(
            "Total Count Scaling" = "#64748B",
            "Median of Ratios" = "#3979BD"
        )
    ) +
    labs(
        title = "Comparison of normalization methods",
        x = "Sample",
        y = "Centered scaling factor",
        color = "Method"
    ) +
    theme_bw(base_size = 12) +
    theme(
        axis.text.x = element_text(
            angle = 45,
            hjust = 1
        ),
        legend.position = "bottom"
    )

ggsave(
    file.path(output_dir, "factor_comparison.png"),
    plot = p_comparison,
    width = 10,
    height = 5,
    dpi = 300
)

# 6.3 Count distributions before and after normalization -----

make_long_counts <- function(matrix, stage) {

    df <- as.data.frame(matrix)

    df$gene_id <- rownames(matrix)

    df <- pivot_longer(
        df,
        cols = -gene_id,
        names_to = "sample",
        values_to = "count"
    )

    df$condition <- sample_metadata[
        df$sample,
        "condition"
    ]

    df$stage <- stage

    return(df)
}

counts_long <- rbind(
    make_long_counts(
        count_matrix,
        "Before normalization"
    ),
    make_long_counts(
        normalized_counts,
        "After normalization"
    )
)

counts_long$stage <- factor(
    counts_long$stage,
    levels = c(
        "Before normalization",
        "After normalization"
    )
)

p_distributions <- ggplot(
    counts_long,
    aes(
        x = sample,
        y = log10(count + 1),
        fill = condition
    )
) +
    geom_boxplot(
        outlier.size = 0.3,
        width = 0.7
    ) +
    facet_wrap(
        ~ stage,
        ncol = 1
    ) +
    scale_fill_manual(values = condition_colors) +
    labs(
        title = "Count distributions before and after normalization",
        x = "Sample",
        y = "log10(count + 1)",
        fill = "Condition"
    ) +
    theme_bw(base_size = 12) +
    theme(
        axis.text.x = element_text(
            angle = 45,
            hjust = 1
        ),
        legend.position = "bottom"
    )

ggsave(
    file.path(output_dir, "count_distributions.png"),
    plot = p_distributions,
    width = 11,
    height = 8,
    dpi = 300
)

# 6.4 Density distributions before and after normalization ---

p_density <- ggplot(
    counts_long,
    aes(
        x = log10(count + 1),
        color = condition,
        group = sample
    )
) +
    geom_density(
        linewidth = 0.8,
        alpha = 0.8,
        adjust = 1
    ) +
    facet_wrap(
        ~ stage,
        ncol = 1
    ) +
    scale_color_manual(
        values = condition_colors
    ) +
    labs(
        title = "Density distributions before and after normalization",
        x = "log10(count + 1)",
        y = "Density",
        color = "Condition"
    ) +
    theme_bw(base_size = 12) +
    theme(
        legend.position = "bottom"
    )

ggsave(
    file.path(output_dir, "density_before_after.png"),
    plot = p_density,
    width = 11,
    height = 8,
    dpi = 300
)

# 7. Validate normalized data --------------------------------

expected_normalized_counts <- sweep(
    count_matrix,
    MARGIN = 2,
    STATS = size_factors,
    FUN = "/"
)

stopifnot(
    length(size_factors) == ncol(count_matrix),

    all(is.finite(size_factors)),

    all(size_factors > 0),

    identical(
        names(size_factors),
        colnames(count_matrix)
    ),

    identical(
        dim(normalized_counts),
        dim(count_matrix)
    ),

    identical(
        dimnames(normalized_counts),
        dimnames(count_matrix)
    ),

    all(is.finite(normalized_counts)),

    all(normalized_counts >= 0),

    all(counts(dds) == count_matrix),

    identical(
        counts(dds) == 0,
        normalized_counts == 0
    ),

    isTRUE(
        all.equal(
            normalized_counts,
            expected_normalized_counts,
            tolerance = 1e-10
        )
    ),

    identical(
        rownames(dds),
        rownames(gene_annotation)
    ),

    identical(
        colnames(dds),
        rownames(sample_metadata)
    )
)

cat("\nNormalized data validation: PASS\n")

# 8. Export normalization results ---------------------------

# Save DESeqDataSet

saveRDS(
    dds,
    file.path(output_dir, "normalized_dds.rds")
)

# Export normalization summary

write.table(
    normalization_summary,
    file.path(output_dir, "normalization_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Export manual validation

write.table(
    factor_comparison,
    file.path(output_dir, "size_factor_validation.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Export normalized count matrix

normalized_export <- data.frame(
    gene_id = rownames(normalized_counts),
    normalized_counts,
    check.names = FALSE
)

write.table(
    normalized_export,
    file.path(output_dir, "normalized_counts.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Record software versions

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "session_info.txt")
)

cat("\nNormalization completed successfully.\n")