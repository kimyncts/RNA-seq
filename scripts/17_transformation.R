# ============================================================
# RNA-seq analysis
# Phase 5.9 - Variance Stabilizing Transformation
# ============================================================

library(DESeq2)
library(ggplot2)

# 1. Load normalized data ------------------------------------

dds <- readRDS(
    "results/statistics/normalization/normalized_dds.rds"
)

output_dir <- "results/statistics/transformation"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

raw_counts <- counts(dds)

normalized_counts <- counts(
    dds,
    normalized = TRUE
)

stopifnot(
    inherits(dds, "DESeqDataSet"),
    all(is.finite(sizeFactors(dds))),
    all(sizeFactors(dds) > 0),
    all(is.finite(normalized_counts)),
    all(normalized_counts >= 0),
    sum(rowMeans(normalized_counts) > 5) >= 1000
)

cat("Input dimensions:\n")
print(dim(dds))

# 2. Log2 transformation -------------------------------------

log_counts <- log2(
    normalized_counts + 1
)

cat("\nLog2 transformed count distribution:\n")
print(summary(as.vector(log_counts)))

# 3. Variance Stabilizing Transformation ----------------------

vsd <- vst(
    dds,
    blind = TRUE,
    nsub = 1000,
    fitType = "parametric"
)

vst_counts <- assay(vsd)

cat("\nVST object:\n")
print(vsd)

cat("\nVST dimensions:\n")
print(dim(vst_counts))

cat("\nVST count distribution:\n")
print(summary(as.vector(vst_counts)))

# 4. Validate transformed data -------------------------------

stopifnot(
    identical(
        dim(vst_counts),
        dim(normalized_counts)
    ),

    identical(
        dimnames(vst_counts),
        dimnames(normalized_counts)
    ),

    all(is.finite(vst_counts)),

    all(is.finite(log_counts)),

    identical(
        counts(dds),
        raw_counts
    ),

    identical(
        colnames(vsd),
        rownames(colData(dds))
    ),

    identical(
        rownames(vsd),
        rownames(dds)
    )
)

cat("\nTransformation validation: PASS\n")

# 5. Mean-SD relationship ------------------------------------

compute_mean_sd <- function(matrix, method) {

    data.frame(
        gene_id = rownames(matrix),
        mean_expression = rowMeans(matrix),
        sd_expression = apply(matrix, 1, sd),
        method = method
    )
}

mean_sd_data <- rbind(

    compute_mean_sd(
        normalized_counts,
        "Normalized counts"
    ),

    compute_mean_sd(
        log_counts,
        "Log2 transformation"
    ),

    compute_mean_sd(
        vst_counts,
        "VST"
    )
)

mean_sd_data$method <- factor(
    mean_sd_data$method,
    levels = c(
        "Normalized counts",
        "Log2 transformation",
        "VST"
    )
)

cat("\nMean-SD data dimensions:\n")
print(dim(mean_sd_data))

# Spearman correlation between mean and SD

methods <- levels(mean_sd_data$method)

transformation_summary <- do.call(
    rbind,
    lapply(methods, function(m) {

        subset_data <- mean_sd_data[
            mean_sd_data$method == m,
        ]

        data.frame(
            method = m,
            n_genes = nrow(subset_data),
            median_sd = median(
                subset_data$sd_expression
            ),
            spearman_mean_sd = cor(
                subset_data$mean_expression,
                subset_data$sd_expression,
                method = "spearman"
            )
        )
    })
)

cat("\nTransformation summary:\n")
print(
    transformation_summary,
    row.names = FALSE
)

# 6. Visualizations ------------------------------------------

transformation_colors <- c(
    "Normalized counts" = "#64748B",
    "Log2 transformation" = "#D97706",
    "VST" = "#0D9488"
)

# 6.1 Mean-SD relationship ----------------------------------

mean_sd_plot_data <- mean_sd_data

idx <- mean_sd_plot_data$method == "Normalized counts"

mean_sd_plot_data$mean_expression[idx] <- log10(
    mean_sd_plot_data$mean_expression[idx] + 1
)

mean_sd_plot_data$sd_expression[idx] <- log10(
    mean_sd_plot_data$sd_expression[idx] + 1
)

mean_sd_plot_data$method <- factor(
    mean_sd_plot_data$method,
    levels = c(
        "Normalized counts",
        "Log2 transformation",
        "VST"
    ),
    labels = c(
        "Normalized counts (log10 axes)",
        "Log2 transformation",
        "VST"
    )
)

p_mean_sd <- ggplot(
    mean_sd_plot_data,
    aes(
        x = mean_expression,
        y = sd_expression,
        color = method
    )
) +
    geom_point(
        alpha = 0.25,
        size = 0.6
    ) +
    facet_wrap(
        ~ method,
        scales = "free",
        nrow = 1
    ) +
    scale_color_manual(
    values = c(
        "Normalized counts (log10 axes)" = "#64748B",
        "Log2 transformation" = "#D97706",
        "VST" = "#0D9488"
    )
    ) +
    labs(
    title = "Mean-SD relationship across transformations",
    x = "Mean expression",
    y = "Standard deviation",
    caption = "Normalized counts panel: log10(mean + 1) and log10(SD + 1)"
    ) +
    theme_bw(base_size = 12) +
    theme(
        legend.position = "none"
    )

ggsave(
    file.path(output_dir, "mean_sd_comparison.png"),
    plot = p_mean_sd,
    width = 13,
    height = 5,
    dpi = 300
)



# 6.2 Log2 versus VST ----------------------------------------

transformed_mean_sd <- subset(
    mean_sd_data,
    method %in% c(
        "Log2 transformation",
        "VST"
    )
)

p_log_vst <- ggplot(
    transformed_mean_sd,
    aes(
        x = mean_expression,
        y = sd_expression,
        color = method
    )
) +
    geom_point(
        alpha = 0.25,
        size = 0.6
    ) +
    geom_smooth(
        method = "loess",
        formula = y ~ x,
        se = FALSE,
        linewidth = 1
    ) +
    facet_wrap(
        ~ method,
        nrow = 1
    ) +
    scale_color_manual(
        values = transformation_colors
    ) +
    labs(
        title = "Variance stabilization: Log2 versus VST",
        x = "Mean transformed expression",
        y = "Standard deviation"
    ) +
    theme_bw(base_size = 12) +
    theme(
        legend.position = "none"
    )

ggsave(
    file.path(output_dir, "log2_vs_vst.png"),
    plot = p_log_vst,
    width = 11,
    height = 5,
    dpi = 300
)

# 7. Export transformation results ---------------------------

saveRDS(
    vsd,
    file.path(output_dir, "vst_data.rds")
)

vst_export <- data.frame(
    gene_id = rownames(vst_counts),
    vst_counts,
    check.names = FALSE
)

write.table(
    vst_export,
    file.path(output_dir, "vst_counts.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    mean_sd_data,
    file.path(output_dir, "mean_sd_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    transformation_summary,
    file.path(output_dir, "transformation_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "session_info.txt")
)

cat("\nTransformation completed successfully.\n")
