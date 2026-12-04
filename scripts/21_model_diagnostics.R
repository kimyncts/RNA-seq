# ============================================================
# RNA-seq analysis
# Phase 7.2 - DESeq2 model diagnostics
# ============================================================

library(DESeq2)
library(ggplot2)
library(tidyr)

# 1. Load fitted model ---------------------------------------

dds <- readRDS(
    "results/statistics/model/fitted_dds.rds"
)

output_dir <- "results/statistics/model_diagnostics"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

sample_metadata <- as.data.frame(
    colData(dds)
)

model_metadata <- as.data.frame(
    mcols(dds)
)

stopifnot(
    inherits(dds, "DESeqDataSet"),
    identical(dim(dds), c(5411L, 9L)),
    all(model_metadata$betaConv),
    "cooks" %in% assayNames(dds),
    identical(
        colnames(dds),
        rownames(sample_metadata)
    )
)

cat("Input dimensions:\n")
print(dim(dds))

cat("\nInput validation: PASS\n")

# 2. Dispersion diagnostics ----------------------------------

dispersion_data <- data.frame(
    gene_id = rownames(dds),
    gene_name = model_metadata$gene_name,
    gene_type = model_metadata$gene_type,
    base_mean = model_metadata$baseMean,
    gene_wise_dispersion = model_metadata$dispGeneEst,
    fitted_dispersion = model_metadata$dispFit,
    final_dispersion = dispersions(dds),
    dispersion_outlier = model_metadata$dispOutlier
)

cat("\nDispersion fit type:\n")

print(
    attr(
        dispersionFunction(dds),
        "fitType"
    )
)

cat("\nParametric dispersion coefficients:\n")

print(
    attr(
        dispersionFunction(dds),
        "coefficients"
    )
)

cat("\nGene-wise dispersion distribution:\n")
print(summary(dispersion_data$gene_wise_dispersion))

cat("\nFitted dispersion distribution:\n")
print(summary(dispersion_data$fitted_dispersion))

cat("\nFinal dispersion distribution:\n")
print(summary(dispersion_data$final_dispersion))

cat("\nDispersion outliers:\n")

print(
    table(
        dispersion_data$dispersion_outlier,
        useNA = "ifany"
    )
)

dispersion_outliers <- subset(
    dispersion_data,
    dispersion_outlier == TRUE
)

cat("\nNumber of dispersion outliers:\n")
print(nrow(dispersion_outliers))

cat("\nPercentage of dispersion outliers:\n")
print(
    100 * nrow(dispersion_outliers) / nrow(dds)
)

# 3. Cook's distance diagnostics -----------------------------

cooks_matrix <- assays(dds)[["cooks"]]

n_samples <- ncol(dds)

n_parameters <- length(
    resultsNames(dds)
)

residual_df <- n_samples - n_parameters

cooks_cutoff <- qf(
    0.99,
    df1 = n_parameters,
    df2 = residual_df
)

stopifnot(
    identical(dim(cooks_matrix), dim(dds)),
    identical(dimnames(cooks_matrix), dimnames(dds)),
    all(is.finite(cooks_matrix)),
    all(cooks_matrix >= 0)
)

cat("\nCook's distance matrix dimensions:\n")
print(dim(cooks_matrix))

cat("\nCook's distance cutoff:\n")
print(cooks_cutoff)

cat("\nCook's distance distribution:\n")
print(summary(as.numeric(cooks_matrix)))

cooks_flagged <- cooks_matrix > cooks_cutoff

cat("\nObservations above Cook's cutoff:\n")
print(sum(cooks_flagged))

cat("\nGenes with at least one observation above cutoff:\n")
print(sum(rowSums(cooks_flagged) > 0))

cat("\nPercentage of flagged observations:\n")

print(
    100 * mean(cooks_flagged)
)

# 4. Sample-level Cook's distance summary --------------------

sample_cooks_summary <- data.frame(
    sample = colnames(dds),
    condition = sample_metadata$condition,
    mean_cooks = colMeans(cooks_matrix),
    median_cooks = apply(
        cooks_matrix,
        2,
        median
    ),
    q95_cooks = apply(
        cooks_matrix,
        2,
        quantile,
        probs = 0.95
    ),
    q99_cooks = apply(
        cooks_matrix,
        2,
        quantile,
        probs = 0.99
    ),
    max_cooks = apply(
        cooks_matrix,
        2,
        max
    ),
    flagged_genes = colSums(cooks_flagged),
    flagged_percentage = 100 * colMeans(cooks_flagged)
)

cat("\nCook's distance summary by sample:\n")

print(
    sample_cooks_summary,
    row.names = FALSE
)

cat("\nSamples ranked by flagged genes:\n")

print(
    sample_cooks_summary[
        order(
            sample_cooks_summary$flagged_genes,
            decreasing = TRUE
        ),
    ],
    row.names = FALSE
)

# 5. Gene-level Cook's distance summary ----------------------

gene_cooks_summary <- data.frame(
    gene_id = rownames(dds),
    gene_name = model_metadata$gene_name,
    base_mean = model_metadata$baseMean,
    final_dispersion = dispersions(dds),
    max_cooks = apply(
        cooks_matrix,
        1,
        max
    ),
    deseq2_max_cooks = model_metadata$maxCooks,
    flagged_samples = rowSums(cooks_flagged)
)

gene_cooks_summary$cooks_outlier <-
    gene_cooks_summary$flagged_samples > 0

flagged_indices <- which(
    cooks_flagged,
    arr.ind = TRUE
)

raw_counts <- counts(
    dds,
    normalized = FALSE
)

normalized_counts <- counts(
    dds,
    normalized = TRUE
)

fitted_means <- assays(dds)[["mu"]]

flagged_observations <- data.frame(
    gene_id = rownames(dds)[flagged_indices[, 1]],
    gene_name = model_metadata$gene_name[
        flagged_indices[, 1]
    ],
    sample = colnames(dds)[flagged_indices[, 2]],
    condition = sample_metadata$condition[
        flagged_indices[, 2]
    ],
    raw_count = raw_counts[flagged_indices],
    normalized_count = normalized_counts[flagged_indices],
    fitted_mean = fitted_means[flagged_indices],
    cooks_distance = cooks_matrix[flagged_indices]
)

flagged_observations <- flagged_observations[
    order(
        flagged_observations$cooks_distance,
        decreasing = TRUE
    ),
]

cat("\nMost influential observations:\n")

print(
    head(flagged_observations, 20),
    row.names = FALSE
)

cat("\nOverlap between dispersion and Cook's outliers:\n")

print(
    table(
        dispersion_outlier =
            dispersion_data$dispersion_outlier,
        cooks_outlier =
            gene_cooks_summary$cooks_outlier
    )
)

# 6. Visualization settings ----------------------------------

condition_colors <- c(
    control = "#64748B",
    high_co2 = "#3979BD",
    low_ph = "#0D9488"
)

cooks_transform <- scales::transform_pseudo_log(
    sigma = 0.01,
    base = 10
)

cooks_breaks <- c(
    0, 0.01, 0.05, 0.1,
    0.5, 1, 5, 10
)

cooks_subtitle <- sprintf(
    "Dashed line: DESeq2 Cook's cutoff = %.2f",
    cooks_cutoff
)

diagnostic_theme <- theme_bw(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        legend.position = "bottom"
    )# 6. Visualization settings ----------------------------------

condition_colors <- c(
    control = "#64748B",
    high_co2 = "#3979BD",
    low_ph = "#0D9488"
)

cooks_transform <- scales::transform_pseudo_log(
    sigma = 0.01,
    base = 10
)

cooks_breaks <- c(
    0, 0.01, 0.05, 0.1,
    0.5, 1, 5, 10
)

cooks_subtitle <- sprintf(
    "Dashed line: DESeq2 Cook's cutoff = %.2f",
    cooks_cutoff
)

diagnostic_theme <- theme_bw(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        legend.position = "bottom"
    )

# 6.1 Dispersion plot ----------------------------------------

png(
    file.path(output_dir, "dispersion_plot.png"),
    width = 2700,
    height = 2100,
    res = 300
)

plotDispEsts(
    dds,
    main = "DESeq2 mean-dispersion relationship"
)

dev.off()

# 6.2 Cook's distance distributions --------------------------

cooks_long <- as.data.frame(cooks_matrix)

cooks_long$gene_id <- rownames(dds)

cooks_long <- pivot_longer(
    cooks_long,
    cols = -gene_id,
    names_to = "sample",
    values_to = "cooks_distance"
)

cooks_long$condition <- sample_metadata[
    cooks_long$sample,
    "condition"
]

cooks_long$sample <- factor(
    cooks_long$sample,
    levels = colnames(dds)
)

p_cooks <- ggplot(
    cooks_long,
    aes(
        x = sample,
        y = cooks_distance,
        fill = condition
    )
) +
    geom_boxplot(
        width = 0.65,
        alpha = 0.8,
        outlier.alpha = 0.2,
        outlier.size = 0.7
    ) +
    geom_hline(
        yintercept = cooks_cutoff,
        color = "#DC2626",
        linetype = "dashed",
        linewidth = 0.7
    ) +
    scale_fill_manual(
        values = condition_colors
    ) +
    scale_y_continuous(
        breaks = cooks_breaks,
        labels = scales::label_number(accuracy = 0.01),
        minor_breaks = NULL,
        expand = expansion(mult = c(0, 0.08))
    ) +
    coord_transform(
        y = cooks_transform
    ) +
    labs(
        title = "Cook's distance distribution by sample",
        subtitle = cooks_subtitle,
        x = NULL,
        y = "Cook's distance (pseudo-log scale)",
        fill = "Condition"
    ) +
    diagnostic_theme +
    theme(
        axis.text.x = element_text(
            angle = 45,
            hjust = 1
        )
    )

ggsave(
    file.path(output_dir, "cooks_boxplot.png"),
    plot = p_cooks,
    width = 10,
    height = 7,
    dpi = 300
)

# 6.3 Flagged genes by sample --------------------------------

flagged_plot_file <- file.path(
    output_dir,
    "cooks_flagged_samples.png"
)

if (any(sample_cooks_summary$flagged_genes > 0)) {

    flagged_plot_data <- sample_cooks_summary

    flagged_plot_data$sample <- factor(
        flagged_plot_data$sample,
        levels = colnames(dds)
    )

    p_flagged <- ggplot(
        flagged_plot_data,
        aes(
            x = sample,
            y = flagged_genes,
            fill = condition
        )
    ) +
        geom_col(
            width = 0.65
        ) +
        geom_text(
            aes(label = flagged_genes),
            vjust = -0.5,
            size = 3.5
        ) +
        scale_fill_manual(
            values = condition_colors
        ) +
        scale_y_continuous(
            breaks = function(x) {
                unique(round(pretty(x, n = 5)))
            },
            minor_breaks = NULL,
            expand = expansion(mult = c(0, 0.15))
        ) +
        labs(
            title = "Influential observations by sample",
            subtitle = cooks_subtitle,
            x = NULL,
            y = "Number of flagged genes",
            fill = "Condition"
        ) +
        diagnostic_theme +
        theme(
            axis.text.x = element_text(
                angle = 45,
                hjust = 1
            )
        )

    ggsave(
        flagged_plot_file,
        plot = p_flagged,
        width = 10,
        height = 5,
        dpi = 300
    )

} else {

    if (file.exists(flagged_plot_file)) {
        file.remove(flagged_plot_file)
    }

    cat(
        "\nFlagged genes plot skipped:",
        "no observations exceed Cook's cutoff.\n"
    )
}

# 6.4 Maximum Cook's distance per gene -----------------------

p_gene_cooks <- ggplot(
    gene_cooks_summary,
    aes(
        x = base_mean,
        y = max_cooks,
        color = cooks_outlier
    )
) +
    geom_point(
        alpha = 0.4,
        size = 1
    ) +
    geom_hline(
        yintercept = cooks_cutoff,
        color = "#DC2626",
        linetype = "dashed",
        linewidth = 0.7
    ) +
    scale_color_manual(
        values = c(
            "FALSE" = "#64748B",
            "TRUE" = "#DC2626"
        ),
        labels = c(
            "FALSE" = "Below or at cutoff",
            "TRUE" = "Above cutoff"
        )
    ) +
    scale_x_log10(
        breaks = c(
            5, 10, 50, 100,
            500, 1000, 5000, 10000
        ),
        labels = scales::label_number(),
        minor_breaks = NULL
    ) +
    scale_y_continuous(
        transform = cooks_transform,
        breaks = cooks_breaks,
        labels = scales::label_number(accuracy = 0.01),
        minor_breaks = NULL,
        expand = expansion(mult = c(0.02, 0.08))
    ) +
    labs(
        title = "Maximum Cook's distance per gene",
        subtitle = cooks_subtitle,
        x = "Mean normalized count (log scale)",
        y = "Maximum Cook's distance (pseudo-log scale)",
        color = "Status"
    ) +
    diagnostic_theme

if (!any(gene_cooks_summary$cooks_outlier)) {

    p_gene_cooks <- p_gene_cooks +
        theme(legend.position = "none")
}

ggsave(
    file.path(output_dir, "cooks_vs_mean.png"),
    plot = p_gene_cooks,
    width = 10,
    height = 7,
    dpi = 300
)

# 7. Validate diagnostics ------------------------------------

stopifnot(
    nrow(dispersion_data) == nrow(dds),

    nrow(gene_cooks_summary) == nrow(dds),

    nrow(sample_cooks_summary) == ncol(dds),

    nrow(flagged_observations) == sum(cooks_flagged),

    sum(sample_cooks_summary$flagged_genes) ==
        sum(cooks_flagged),

    sum(gene_cooks_summary$flagged_samples) ==
        sum(cooks_flagged),

    all(dispersion_data$final_dispersion > 0),

    all(is.finite(dispersion_data$final_dispersion)),

    all(
        flagged_observations$cooks_distance >
            cooks_cutoff
    )
)

cat("\nDiagnostics validation: PASS\n")

# 8. Export diagnostic results -------------------------------

diagnostic_tables <- list(
    dispersion_summary = dispersion_data,
    dispersion_outliers = dispersion_outliers,
    sample_cooks_summary = sample_cooks_summary,
    gene_cooks_summary = gene_cooks_summary,
    flagged_observations = flagged_observations
)

for (table_name in names(diagnostic_tables)) {

    write.table(
        diagnostic_tables[[table_name]],
        file.path(
            output_dir,
            paste0(table_name, ".tsv")
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

diagnostic_summary <- data.frame(
    parameter = c(
        "n_genes",
        "n_samples",
        "n_parameters",
        "residual_df",
        "dispersion_fit_type",
        "dispersion_outliers",
        "cooks_cutoff",
        "total_observations",
        "flagged_observations",
        "cooks_flagged_genes",
        "converged_genes"
    ),
    value = c(
        nrow(dds),
        ncol(dds),
        n_parameters,
        residual_df,
        attr(dispersionFunction(dds), "fitType"),
        nrow(dispersion_outliers),
        cooks_cutoff,
        length(cooks_matrix),
        sum(cooks_flagged),
        sum(rowSums(cooks_flagged) > 0),
        sum(model_metadata$betaConv)
    )
)

write.table(
    diagnostic_summary,
    file.path(output_dir, "diagnostic_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "session_info.txt")
)

cat("\nModel diagnostics completed successfully.\n")