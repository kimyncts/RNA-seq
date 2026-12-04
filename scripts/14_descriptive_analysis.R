# ============================================================
# RNA-seq analysis
# Phase 5.6 - Descriptive analysis of raw counts
# ============================================================

# 1. Load validated data -------------------------------------

raw_data <- readRDS(
    "results/statistics/import/raw_data.rds"
)

count_matrix <- raw_data$count_matrix
sample_metadata <- raw_data$sample_metadata
gene_annotation <- raw_data$gene_annotation

# 2. Global count distribution ------------------------------

cat("Global count distribution:\n")
print(summary(as.vector(count_matrix)))

cat("\nCount quantiles:\n")
print(
    quantile(
        count_matrix,
        probs = c(0, 0.25, 0.5, 0.75, 0.90, 0.95, 0.99, 1)
    )
)

# 3. Zero counts --------------------------------------------

total_values <- length(count_matrix)

zero_values <- sum(count_matrix == 0)

zero_percentage <- 100 * zero_values / total_values

all_zero_genes <- sum(rowSums(count_matrix) == 0)

cat("\nTotal matrix values:", total_values, "\n")
cat("Zero counts:", zero_values, "\n")
cat("Zero percentage:", zero_percentage, "%\n")
cat("Genes with zero counts in all samples:", all_zero_genes, "\n")

# 4. Sample-level descriptive statistics ---------------------

sample_summary <- data.frame(
    sample = colnames(count_matrix),
    condition = sample_metadata$condition,
    total_counts = colSums(count_matrix),
    detected_genes = colSums(count_matrix > 0),
    zero_genes = colSums(count_matrix == 0),
    zero_percentage = 100 * colMeans(count_matrix == 0),
    median_count = apply(count_matrix, 2, median),
    max_count = apply(count_matrix, 2, max)
)

cat("\nSample-level summary:\n")
print(sample_summary, row.names = FALSE)

# 5. Gene-level descriptive statistics -----------------------

gene_summary <- data.frame(
    gene_id = rownames(count_matrix),
    total_counts = rowSums(count_matrix),
    mean_count = rowMeans(count_matrix),
    variance = apply(count_matrix, 1, var),
    detected_samples = rowSums(count_matrix > 0)
)

cat("\nGene mean count distribution:\n")
print(summary(gene_summary$mean_count))

cat("\nGene variance distribution:\n")
print(summary(gene_summary$variance))

cat("\nNumber of samples in which genes are detected:\n")
print(
    table(
        factor(
            gene_summary$detected_samples,
            levels = 0:ncol(count_matrix)
        )
    )
)

# 6. Data visualization -------------------------------------

library(ggplot2)
library(tidyr)

output_dir <- "results/statistics/descriptive"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

condition_colors <- c(
    control = "#64748B",
    high_co2 = "#3979BD",
    low_ph = "#0D9488"
)

# Convert count matrix to long format

counts_long <- data.frame(
    gene_id = rownames(count_matrix),
    count_matrix,
    check.names = FALSE
)

counts_long <- pivot_longer(
    counts_long,
    cols = -gene_id,
    names_to = "sample",
    values_to = "count"
)

counts_long$condition <- sample_metadata[
    counts_long$sample,
    "condition"
]

counts_long$sample <- factor(
    counts_long$sample,
    levels = colnames(count_matrix)
)

theme_set(theme_bw(base_size = 12))

# 7. Global count distribution ------------------------------

p_distribution <- ggplot(
    counts_long,
    aes(x = log10(count + 1))
) +
    geom_histogram(
        bins = 60,
        fill = "#3979BD",
        color = "white"
    ) +
    labs(
        title = "Distribution of raw RNA-seq counts",
        x = "log10(count + 1)",
        y = "Frequency"
    )

ggsave(
    file.path(output_dir, "count_distribution.png"),
    p_distribution,
    width = 8,
    height = 5,
    dpi = 300
)

# 8. Count distribution per sample --------------------------

p_boxplot <- ggplot(
    counts_long,
    aes(
        x = sample,
        y = log10(count + 1),
        fill = condition
    )
) +
    geom_boxplot(outlier.alpha = 0.15) +
    scale_fill_manual(values = condition_colors) +
    labs(
        title = "Raw count distribution per sample",
        x = "Sample",
        y = "log10(count + 1)",
        fill = "Condition"
    ) +
    theme(
        axis.text.x = element_text(
            angle = 45,
            hjust = 1
        )
    )

ggsave(
    file.path(output_dir, "sample_boxplot.png"),
    p_boxplot,
    width = 10,
    height = 6,
    dpi = 300
)

# 9. Gene detection frequency ------------------------------

p_detection <- ggplot(
    gene_summary,
    aes(
        x = factor(
            detected_samples,
            levels = 0:ncol(count_matrix)
        )
    )
) +
    geom_bar(fill = "#3979BD") +
    geom_text(
        stat = "count",
        aes(label = after_stat(count)),
        vjust = -0.4,
        size = 3.5
    ) +
    scale_y_continuous(
        expand = expansion(mult = c(0, 0.1))
    ) +
    labs(
        title = "Gene detection frequency",
        x = "Number of samples with non-zero counts",
        y = "Number of genes"
    )

ggsave(
    file.path(output_dir, "gene_detection.png"),
    p_detection,
    width = 8,
    height = 5,
    dpi = 300
)

# 10. Mean-variance relationship ----------------------------

p_mean_variance <- ggplot(
    gene_summary,
    aes(
        x = log10(mean_count + 1),
        y = log10(variance + 1)
    )
) +
    geom_point(
        alpha = 0.25,
        size = 0.8,
        color = "#3979BD"
    ) +
    geom_abline(
        intercept = 0,
        slope = 1,
        linetype = "dashed",
        color = "red"
    ) +
    labs(
        title = "Mean-variance relationship",
        subtitle = "Raw counts across all nine samples",
        x = "log10(mean + 1)",
        y = "log10(variance + 1)"
    )

ggsave(
    file.path(output_dir, "mean_variance.png"),
    p_mean_variance,
    width = 7,
    height = 6,
    dpi = 300
)

# 11. Export descriptive statistics -------------------------

write.table(
    sample_summary,
    file.path(output_dir, "sample_summary.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    gene_summary,
    file.path(output_dir, "gene_summary.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

cat("\nDescriptive analysis completed successfully.\n")