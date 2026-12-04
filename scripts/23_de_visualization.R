#!/usr/bin/env Rscript

# ============================================================
# Differential expression visualization
# Saccharomyces cerevisiae RNA-seq project
#
# MA plots
# Volcano plots
# Expression heatmaps
# LFC shrinkage comparison
# ============================================================

suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
    library(dplyr)
    library(tidyr)
    library(ggrepel)
    library(pheatmap)
})

# 1. Configuration -------------------------------------------

de_file <- paste0(
    "results/statistics/differential_expression/",
    "de_results.rds"
)

vst_file <- "results/statistics/transformation/vst_data.rds"

output_dir <- "results/statistics/de_visualization"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

set.seed(42)

top_heatmap_genes <- 30
top_label_genes <- 5

condition_colors <- c(
    control = "#64748B",
    high_co2 = "#3979BD",
    low_ph = "#0D9488"
)

status_colors <- c(
    "upregulated_large_effect" = "#D97706",
    "downregulated_large_effect" = "#3979BD",
    "significant_small_effect" = "#8B5CF6",
    "not_significant" = "#B0B0B0",
    "independent_filtered" = "#D4D4D4",
    "not_tested" = "#525252",
    "significant" = "#8B5CF6"
)

status_labels <- c(
    "upregulated_large_effect" = "Upregulated - large effect",
    "downregulated_large_effect" = "Downregulated - large effect",
    "significant_small_effect" = "Significant - small effect",
    "not_significant" = "Not significant",
    "independent_filtered" = "Independent filtered",
    "not_tested" = "Not tested",
    "significant" = "Significant - unclassified effect"
)

comparison_labels <- c(
    high_co2_vs_control = "High CO2 vs Control",
    low_ph_vs_control = "Low pH vs Control"
)

plot_theme <- theme_bw(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(color = "grey35"),
        panel.grid.minor = element_blank(),
        legend.position = "bottom",
        legend.title = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.caption = element_text(
            color = "grey40",
            hjust = 0
        )
    )


# 2. Load input data -----------------------------------------

stopifnot(
    file.exists(de_file),
    file.exists(vst_file)
)

de_data <- readRDS(de_file)
vsd <- readRDS(vst_file)

vst_counts <- assay(vsd)

sample_metadata <- as.data.frame(
    colData(vsd)
)

alpha <- de_data$parameters$alpha
lfc_threshold <- de_data$parameters$lfc_threshold

comparisons <- names(de_data$comparisons)

cat("VST matrix dimensions:\n")
print(dim(vst_counts))

cat("\nComparisons:\n")
print(comparisons)

cat("\nStatistical thresholds:\n")
cat("Adjusted p-value:", alpha, "\n")
cat("Absolute shrunken LFC:", lfc_threshold, "\n")


# 3. Validate input data -------------------------------------

stopifnot(
    inherits(vsd, "DESeqTransform"),
    nrow(vst_counts) == 5411,
    ncol(vst_counts) == 9,
    all(is.finite(vst_counts)),
    !anyDuplicated(rownames(vst_counts)),
    !anyDuplicated(colnames(vst_counts)),
    identical(
        colnames(vst_counts),
        rownames(sample_metadata)
    ),
    setequal(
        comparisons,
        names(comparison_labels)
    ),
    all(table(sample_metadata$condition) == 3)
)

for (comparison in comparisons) {

    result_table <-
        de_data$comparisons[[comparison]]$result_table

    stopifnot(
        nrow(result_table) == nrow(vst_counts),
        !anyDuplicated(result_table$gene_id),
        setequal(
            result_table$gene_id,
            rownames(vst_counts)
        ),
        all(
            result_table$expression_status %in%
                names(status_colors)
        )
    )
}

cat("\nInput validation: PASS\n")


# 4. Prepare plotting data -----------------------------------

plot_data <- bind_rows(
    lapply(comparisons, function(comparison) {

        result_table <-
            de_data$comparisons[[comparison]]$result_table

        result_table$comparison <- comparison

        result_table
    })
)

plot_data$comparison <- factor(
    plot_data$comparison,
    levels = names(comparison_labels)
)

plot_data$comparison_label <- factor(
    comparison_labels[
        as.character(plot_data$comparison)
    ],
    levels = unname(comparison_labels)
)

# Use stable gene IDs when gene names are missing.

plot_data$gene_label <- ifelse(
    is.na(plot_data$gene_name) |
        trimws(plot_data$gene_name) == "",
    plot_data$gene_id,
    plot_data$gene_name
)

# Avoid infinite values if a p-value underflows to zero.

plot_data$neg_log10_padj <- -log10(
    pmax(
        plot_data$padj,
        .Machine$double.xmin
    )
)

# Draw significant genes above non-significant genes.

plot_data <- plot_data[
    order(plot_data$significant),
    ,
    drop = FALSE
]

cat("\nCombined plotting dimensions:\n")
print(dim(plot_data))


# 5. Harmonized axis limits ----------------------------------

lfc_values <- c(
    plot_data$log2fc_mle,
    plot_data$log2fc_shrunken
)

lfc_max <- ceiling(
    max(abs(lfc_values), na.rm = TRUE)
)

lfc_limits <- c(-lfc_max, lfc_max)

mean_limits <- range(
    plot_data$base_mean[
        is.finite(plot_data$base_mean) &
        plot_data$base_mean > 0
    ]
)

volcano_y_max <- ceiling(
    max(
        plot_data$neg_log10_padj,
        na.rm = TRUE
    )
)

cat("\nShared axis limits:\n")
cat("LFC:", lfc_limits, "\n")
cat("Mean expression:", mean_limits, "\n")
cat("Volcano Y maximum:", volcano_y_max, "\n")


# 6. MA plots ------------------------------------------------

cat("\nGenerating MA plots...\n")

ma_data <- plot_data %>%
    select(
        gene_id,
        comparison_label,
        base_mean,
        expression_status,
        log2fc_mle,
        log2fc_shrunken
    ) %>%
    pivot_longer(
        cols = c(
            log2fc_mle,
            log2fc_shrunken
        ),
        names_to = "estimation_method",
        values_to = "log2fc"
    )

ma_data$estimation_method <- factor(
    ma_data$estimation_method,
    levels = c(
        "log2fc_mle",
        "log2fc_shrunken"
    ),
    labels = c(
        "MLE",
        "apeglm"
    )
)

ma_plot <- ggplot(
    ma_data,
    aes(
        x = base_mean,
        y = log2fc,
        color = expression_status
    )
) +
    geom_hline(
        yintercept = 0,
        color = "grey35"
    ) +
    geom_hline(
        yintercept = c(
            -lfc_threshold,
            lfc_threshold
        ),
        linetype = "dashed",
        color = "grey50"
    ) +
    geom_point(
        size = 1.1,
        alpha = 0.65
    ) +
    scale_x_log10() +
    scale_color_manual(
        values = status_colors,
        labels = status_labels
    ) +
    coord_cartesian(
        xlim = mean_limits,
        ylim = lfc_limits
    ) +
    facet_grid(
        estimation_method ~ comparison_label
    ) +
    labs(
        title = "MA plots before and after LFC shrinkage",
        subtitle = "Comparison of MLE and apeglm estimates",
        x = "Mean normalized expression",
        y = "Log2 fold change",
        caption = paste(
            "Gene categories are defined using adjusted",
            "p-values and shrunken LFC in all panels."
        )
    ) +
    guides(
        color = guide_legend(
            nrow = 2,
            override.aes = list(
                size = 3,
                alpha = 1
            )
        )
    ) +
    plot_theme

ggsave(
    filename = file.path(
        output_dir,
        "ma_comparison.png"
    ),
    plot = ma_plot,
    width = 12,
    height = 9,
    dpi = 300,
    bg = "white"
)


# 7. Volcano plots -------------------------------------------

cat("\nGenerating volcano plots...\n")

volcano_data <- plot_data %>%
    filter(
        is.finite(log2fc_shrunken),
        is.finite(neg_log10_padj)
    )

# Label up to five significant large-effect genes
# in each direction and comparison.

volcano_labels <- volcano_data %>%
    filter(large_effect) %>%
    group_by(
        comparison_label,
        direction
    ) %>%
    arrange(
        padj,
        desc(abs(log2fc_shrunken)),
        gene_id,
        .by_group = TRUE
    ) %>%
    slice_head(n = top_label_genes) %>%
    ungroup()

volcano_plot <- ggplot(
    volcano_data,
    aes(
        x = log2fc_shrunken,
        y = neg_log10_padj,
        color = expression_status
    )
) +
    geom_vline(
        xintercept = c(
            -lfc_threshold,
            lfc_threshold
        ),
        linetype = "dashed",
        color = "grey50"
    ) +
    geom_hline(
        yintercept = -log10(alpha),
        linetype = "dashed",
        color = "grey50"
    ) +
    geom_point(
        size = 1.3,
        alpha = 0.7
    ) +
    geom_text_repel(
        data = volcano_labels,
        aes(label = gene_label),
        color = "grey15",
        size = 3,
        box.padding = 0.4,
        point.padding = 0.2,
        max.overlaps = Inf,
        seed = 42,
        show.legend = FALSE
    ) +
    scale_color_manual(
        values = status_colors,
        labels = status_labels
    ) +
    coord_cartesian(
        xlim = lfc_limits,
        ylim = c(0, volcano_y_max)
    ) +
    facet_wrap(
        ~ comparison_label,
        nrow = 1
    ) +
    labs(
        title = "Differential gene expression",
        subtitle = "Wald test with BH correction and apeglm shrinkage",
        x = "Shrunken log2 fold change",
        y = expression(-log[10]("adjusted p-value")),
        caption = paste(
            "FDR < 0.05; large effect:",
            "|shrunken log2FC| >= 1."
        )
    ) +
    guides(
        color = guide_legend(
            nrow = 2,
            override.aes = list(
                size = 3,
                alpha = 1
            )
        )
    ) +
    plot_theme

ggsave(
    filename = file.path(
        output_dir,
        "volcano_comparison.png"
    ),
    plot = volcano_plot,
    width = 13,
    height = 6.5,
    dpi = 300,
    bg = "white"
)

write.table(
    volcano_labels %>%
        select(
            comparison,
            gene_id,
            gene_name,
            direction,
            log2fc_mle,
            log2fc_shrunken,
            padj
        ),
    file = file.path(
        output_dir,
        "volcano_labelled_genes.tsv"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = TRUE
)


# 8. LFC shrinkage comparison --------------------------------

cat("\nGenerating shrinkage comparison...\n")

shrinkage_data <- plot_data %>%
    filter(
        is.finite(log2fc_mle),
        is.finite(log2fc_shrunken)
    ) %>%
    mutate(
        shrinkage_difference =
            log2fc_mle - log2fc_shrunken,

        absolute_lfc_change =
            abs(log2fc_mle - log2fc_shrunken),

        absolute_lfc_reduction =
            abs(log2fc_mle) -
            abs(log2fc_shrunken),

        mle_large_effect =
            significant &
            abs(log2fc_mle) >= lfc_threshold,

        shrunken_large_effect =
            significant &
            abs(log2fc_shrunken) >= lfc_threshold,

        sign_changed =
            sign(log2fc_mle) !=
            sign(log2fc_shrunken)
    )

shrinkage_plot <- ggplot(
    shrinkage_data,
    aes(
        x = log2fc_mle,
        y = log2fc_shrunken,
        color = expression_status
    )
) +
    geom_hline(
        yintercept = 0,
        color = "grey75"
    ) +
    geom_vline(
        xintercept = 0,
        color = "grey75"
    ) +
    geom_abline(
        slope = 1,
        intercept = 0,
        linetype = "dashed",
        color = "grey30"
    ) +
    geom_point(
        size = 1.2,
        alpha = 0.65
    ) +
    scale_color_manual(
        values = status_colors,
        labels = status_labels
    ) +
    coord_fixed(
        ratio = 1,
        xlim = lfc_limits,
        ylim = lfc_limits
    ) +
    facet_wrap(
        ~ comparison_label,
        nrow = 1
    ) +
    labs(
        title = "Impact of apeglm on log2 fold changes",
        subtitle = "Maximum likelihood versus posterior estimates",
        x = "MLE log2 fold change",
        y = "Shrunken log2 fold change",
        caption = "Dashed diagonal: identical estimates."
    ) +
    guides(
        color = guide_legend(
            nrow = 2,
            override.aes = list(
                size = 3,
                alpha = 1
            )
        )
    ) +
    plot_theme

ggsave(
    filename = file.path(
        output_dir,
        "lfc_shrinkage_comparison.png"
    ),
    plot = shrinkage_plot,
    width = 12,
    height = 7,
    dpi = 300,
    bg = "white"
)


# 9. Quantify shrinkage impact -------------------------------

shrinkage_summary <- shrinkage_data %>%
    group_by(comparison) %>%
    summarise(

        total_genes = n(),

        significant_genes = sum(significant),

        mean_absolute_lfc_mle =
            mean(abs(log2fc_mle)),

        mean_absolute_lfc_shrunken =
            mean(abs(log2fc_shrunken)),

        median_absolute_lfc_change =
            median(absolute_lfc_change),

        mean_absolute_lfc_change =
            mean(absolute_lfc_change),

        max_absolute_lfc_change =
            max(absolute_lfc_change),

        genes_reduced_toward_zero = sum(
            absolute_lfc_reduction > 1e-8
        ),

        genes_increased_in_magnitude = sum(
            absolute_lfc_reduction < -1e-8
        ),

        sign_changes = sum(sign_changed),

        significant_sign_changes = sum(
            significant & sign_changed
        ),

        significant_large_effect_mle = sum(
            mle_large_effect
        ),

        significant_large_effect_shrunken = sum(
            shrunken_large_effect
        ),

        lost_large_effect_status = sum(
            mle_large_effect &
            !shrunken_large_effect
        ),

        gained_large_effect_status = sum(
            !mle_large_effect &
            shrunken_large_effect
        ),

        .groups = "drop"
    )

cat("\nShrinkage impact summary:\n")
print(
    shrinkage_summary,
    width = Inf
)

write.table(
    shrinkage_summary,
    file = file.path(
        output_dir,
        "shrinkage_summary.tsv"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    shrinkage_data %>%
        select(
            comparison,
            gene_id,
            gene_name,
            base_mean,
            padj,
            significant,
            log2fc_mle,
            log2fc_shrunken,
            lfc_se_mle,
            lfc_posterior_sd,
            absolute_lfc_change,
            absolute_lfc_reduction,
            mle_large_effect,
            shrunken_large_effect,
            sign_changed
        ),
    file = file.path(
        output_dir,
        "shrinkage_gene_summary.tsv"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = TRUE
)


# 10. Expression heatmaps ------------------------------------

cat("\nGenerating expression heatmaps...\n")

sample_metadata$condition <- factor(
    sample_metadata$condition,
    levels = c(
        "control",
        "high_co2",
        "low_ph"
    )
)

sample_order <- order(
    sample_metadata$condition,
    rownames(sample_metadata)
)

ordered_samples <- rownames(
    sample_metadata
)[sample_order]

annotation_col <- data.frame(
    Condition = sample_metadata[
        ordered_samples,
        "condition"
    ],
    row.names = ordered_samples
)

annotation_colors <- list(
    Condition = condition_colors,
    Direction = c(
        upregulated = "#D97706",
        downregulated = "#3979BD"
    )
)

heatmap_colors <- colorRampPalette(
    c(
        "#2166AC",
        "#F7F7F7",
        "#B2182B"
    )
)(100)

heatmap_gene_lists <- list()
heatmap_matrices <- list()

for (comparison in comparisons) {

    cat("\nHeatmap:", comparison, "\n")

    result_table <-
        de_data$comparisons[[comparison]]$result_table

    # 10.1 Select top significant large-effect genes.

    selected_genes <- result_table %>%
        filter(
            significant,
            large_effect
        ) %>%
        arrange(
            padj,
            desc(abs(log2fc_shrunken)),
            gene_id
        ) %>%
        slice_head(n = top_heatmap_genes)

    if (nrow(selected_genes) < 2) {

        stop(
            "Insufficient genes for heatmap: ",
            comparison
        )
    }

    # 10.2 Extract VST expression values.

    heatmap_matrix <- vst_counts[
        selected_genes$gene_id,
        ordered_samples,
        drop = FALSE
    ]

    # 10.3 Calculate Z-scores by gene.

    gene_sd <- apply(
        heatmap_matrix,
        1,
        sd
    )

    stopifnot(
        all(is.finite(gene_sd)),
        all(gene_sd > 0)
    )

    z_matrix <- t(
        scale(
            t(heatmap_matrix),
            center = TRUE,
            scale = TRUE
        )
    )

    # 10.4 Prepare gene labels.

    gene_labels <- ifelse(
        is.na(selected_genes$gene_name) |
            trimws(selected_genes$gene_name) == "",
        selected_genes$gene_id,
        paste0(
            selected_genes$gene_name,
            " (",
            selected_genes$gene_id,
            ")"
        )
    )

    annotation_row <- data.frame(
        Direction = selected_genes$direction,
        row.names = selected_genes$gene_id
    )

    # 10.5 Validate matrix and annotations.

    stopifnot(
        identical(
            rownames(z_matrix),
            selected_genes$gene_id
        ),
        identical(
            colnames(z_matrix),
            rownames(annotation_col)
        ),
        identical(
            rownames(z_matrix),
            rownames(annotation_row)
        ),
        all(is.finite(z_matrix)),
        max(abs(rowMeans(z_matrix))) < 1e-10,
        max(abs(
            apply(z_matrix, 1, sd) - 1
        )) < 1e-10
    )

    heatmap_gene_lists[[comparison]] <-
        selected_genes

    heatmap_matrices[[comparison]] <-
        z_matrix

    cat(
        "Selected genes:",
        nrow(selected_genes),
        "\n"
    )

    print(
        table(selected_genes$direction)
    )
}

# 10.6 Shared heatmap color scale.

z_limit <- ceiling(
    max(
        vapply(
            heatmap_matrices,
            function(x) max(abs(x)),
            numeric(1)
        )
    )
)

heatmap_breaks <- seq(
    -z_limit,
    z_limit,
    length.out = length(heatmap_colors) + 1
)

cat("\nShared heatmap Z-score limits:\n")
print(c(-z_limit, z_limit))


# 10.7 Generate heatmaps.

for (comparison in comparisons) {

    selected_genes <-
        heatmap_gene_lists[[comparison]]

    z_matrix <-
        heatmap_matrices[[comparison]]

    gene_labels <- ifelse(
        is.na(selected_genes$gene_name) |
            trimws(selected_genes$gene_name) == "",
        selected_genes$gene_id,
        paste0(
            selected_genes$gene_name,
            " (",
            selected_genes$gene_id,
            ")"
        )
    )

    annotation_row <- data.frame(
        Direction = selected_genes$direction,
        row.names = selected_genes$gene_id
    )

    pheatmap(
        z_matrix,

        color = heatmap_colors,
        breaks = heatmap_breaks,

        scale = "none",

        cluster_rows = TRUE,
        cluster_cols = FALSE,

        clustering_distance_rows = "euclidean",
        clustering_method = "ward.D2",

        annotation_col = annotation_col,
        annotation_row = annotation_row,
        annotation_colors = annotation_colors,

        labels_row = gene_labels,

        gaps_col = c(3, 6),

        border_color = NA,

        show_rownames = TRUE,
        show_colnames = TRUE,

        fontsize = 10,
        fontsize_row = 8,
        fontsize_col = 9,

        angle_col = "45",

        main = paste0(
            "Top ",
            nrow(selected_genes),
            " DEGs - ",
            comparison_labels[[comparison]]
        ),

        filename = file.path(
            output_dir,
            paste0(
                "heatmap_",
                comparison,
                ".png"
            )
        ),

        width = 10,
        height = 10
    )

    write.table(
        selected_genes,
        file = file.path(
            output_dir,
            paste0(
                "heatmap_genes_",
                comparison,
                ".tsv"
            )
        ),
        sep = "\t",
        row.names = FALSE,
        quote = TRUE
    )

    write.table(
        z_matrix,
        file = file.path(
            output_dir,
            paste0(
                "heatmap_zscores_",
                comparison,
                ".tsv"
            )
        ),
        sep = "\t",
        row.names = TRUE,
        col.names = NA,
        quote = FALSE
    )
}


# 11. Final validation ---------------------------------------

stopifnot(

    nrow(plot_data) ==
        nrow(vst_counts) * length(comparisons),

    nrow(shrinkage_data) ==
        nrow(plot_data),

    all(
        shrinkage_summary$
            significant_large_effect_mle -
        shrinkage_summary$
            lost_large_effect_status +
        shrinkage_summary$
            gained_large_effect_status ==
        shrinkage_summary$
            significant_large_effect_shrunken
    )
)

for (comparison in comparisons) {

    observed <- shrinkage_summary[
        shrinkage_summary$comparison == comparison,
        ,
        drop = FALSE
    ]

    expected <- de_data$summary[
        de_data$summary$comparison == comparison,
        ,
        drop = FALSE
    ]

    stopifnot(
        observed$significant_genes ==
            expected$significant,

        observed$significant_large_effect_shrunken ==
            expected$large_effect,

        all(
            heatmap_gene_lists[[comparison]]$
                significant
        ),

        all(
            heatmap_gene_lists[[comparison]]$
                large_effect
        ),

        nrow(heatmap_matrices[[comparison]]) ==
            min(
                top_heatmap_genes,
                expected$large_effect
            )
    )
}

expected_files <- c(
    "ma_comparison.png",
    "volcano_comparison.png",
    "volcano_labelled_genes.tsv",
    "lfc_shrinkage_comparison.png",
    "shrinkage_summary.tsv",
    "shrinkage_gene_summary.tsv"
)

for (comparison in comparisons) {

    expected_files <- c(
        expected_files,
        paste0("heatmap_", comparison, ".png"),
        paste0("heatmap_genes_", comparison, ".tsv"),
        paste0("heatmap_zscores_", comparison, ".tsv")
    )
}

expected_paths <- file.path(
    output_dir,
    expected_files
)

stopifnot(
    all(file.exists(expected_paths)),
    all(file.info(expected_paths)$size > 0)
)

cat("\nVisualization validation: PASS\n")


# 12. Save results and session information -------------------

saveRDS(
    list(
        shrinkage_summary = shrinkage_summary,
        shrinkage_data = shrinkage_data,
        volcano_labels = volcano_labels,
        heatmap_genes = heatmap_gene_lists,
        heatmap_matrices = heatmap_matrices,
        parameters = list(
            alpha = alpha,
            lfc_threshold = lfc_threshold,
            top_heatmap_genes = top_heatmap_genes,
            top_label_genes = top_label_genes,
            lfc_limits = lfc_limits,
            mean_limits = mean_limits,
            volcano_y_max = volcano_y_max,
            heatmap_z_limit = z_limit,
            seed = 42
        )
    ),
    file.path(
        output_dir,
        "de_visualization.rds"
    )
)

writeLines(
    capture.output(sessionInfo()),
    file.path(
        output_dir,
        "session_info.txt"
    )
)

cat("\nDifferential expression visualization completed.\n")