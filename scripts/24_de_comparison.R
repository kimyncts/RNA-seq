#!/usr/bin/env Rscript

# ============================================================
# Comparative analysis of stress responses
# Saccharomyces cerevisiae RNA-seq project
#
# DEG overlap
# Direction concordance
# Jaccard similarity
# LFC correlation
# Comparative visualization
# ============================================================

suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(ggplot2)
    library(ggrepel)
})


# 1. Configuration -------------------------------------------

input_file <- paste0(
    "results/statistics/differential_expression/",
    "de_results.rds"
)

output_dir <- "results/statistics/de_comparison"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

set.seed(42)

overlap_colors <- c(
    shared = "#8B5CF6",
    high_co2_only = "#3979BD",
    low_ph_only = "#0D9488",
    neither = "#B0B0B0"
)

overlap_labels <- c(
    shared = "Shared",
    high_co2_only = "High CO2 only",
    low_ph_only = "Low pH only",
    neither = "Neither"
)

direction_colors <- c(
    concordant_up = "#D97706",
    concordant_down = "#3979BD",
    co2_up_ph_down = "#8B5CF6",
    co2_down_ph_up = "#0D9488"
)

direction_labels <- c(
    concordant_up = "Both upregulated",
    concordant_down = "Both downregulated",
    co2_up_ph_down = "CO2 up / pH down",
    co2_down_ph_up = "CO2 down / pH up"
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


# 2. Load differential expression results -------------------

stopifnot(file.exists(input_file))

de_data <- readRDS(input_file)

co2 <- de_data$comparisons$
    high_co2_vs_control$result_table

ph <- de_data$comparisons$
    low_ph_vs_control$result_table

alpha <- de_data$parameters$alpha
lfc_threshold <- de_data$parameters$lfc_threshold

cat("High CO2 dimensions:\n")
print(dim(co2))

cat("\nLow pH dimensions:\n")
print(dim(ph))

cat("\nStatistical thresholds:\n")
cat("Alpha:", alpha, "\n")
cat("Absolute shrunken LFC:", lfc_threshold, "\n")


# 3. Validate input data -------------------------------------

required_columns <- c(
    "gene_id",
    "gene_name",
    "base_mean",
    "log2fc_mle",
    "log2fc_shrunken",
    "padj",
    "significant",
    "large_effect",
    "direction"
)

stopifnot(
    all(required_columns %in% names(co2)),
    all(required_columns %in% names(ph)),
    nrow(co2) == 5411,
    nrow(ph) == 5411,
    !anyDuplicated(co2$gene_id),
    !anyDuplicated(ph$gene_id),
    setequal(co2$gene_id, ph$gene_id),
    all(is.finite(co2$padj)),
    all(is.finite(ph$padj)),
    all(is.finite(co2$log2fc_mle)),
    all(is.finite(ph$log2fc_mle)),
    all(is.finite(co2$log2fc_shrunken)),
    all(is.finite(ph$log2fc_shrunken)),
    all(co2$significant == (co2$padj < alpha)),
    all(ph$significant == (ph$padj < alpha)),
    all(
        co2$large_effect ==
            (
                co2$significant &
                abs(co2$log2fc_shrunken) >= lfc_threshold
            )
    ),
    all(
        ph$large_effect ==
            (
                ph$significant &
                abs(ph$log2fc_shrunken) >= lfc_threshold
            )
    )
)

cat("\nInput validation: PASS\n")


# 4. Merge results by stable gene ID -------------------------

comparison_data <- inner_join(
    co2 %>%
        select(
            gene_id,
            gene_name,
            base_mean,
            log2fc_mle,
            log2fc_shrunken,
            padj,
            significant,
            large_effect,
            direction
        ),

    ph %>%
        select(
            gene_id,
            log2fc_mle,
            log2fc_shrunken,
            padj,
            significant,
            large_effect,
            direction
        ),

    by = "gene_id",
    suffix = c("_co2", "_ph"),
    relationship = "one-to-one"
)

stopifnot(
    nrow(comparison_data) == 5411,
    !anyDuplicated(comparison_data$gene_id)
)

cat("\nMerged dimensions:\n")
print(dim(comparison_data))


# 5. Classify overlap and direction --------------------------

classify_overlap <- function(a, b) {

    case_when(
        a & b ~ "shared",
        a & !b ~ "high_co2_only",
        !a & b ~ "low_ph_only",
        TRUE ~ "neither"
    )
}

comparison_data <- comparison_data %>%
    mutate(

        significant_overlap = classify_overlap(
            significant_co2,
            significant_ph
        ),

        large_effect_overlap = classify_overlap(
            large_effect_co2,
            large_effect_ph
        ),

        shared_direction = case_when(

            significant_overlap != "shared" ~
                NA_character_,

            log2fc_shrunken_co2 > 0 &
                log2fc_shrunken_ph > 0 ~
                "concordant_up",

            log2fc_shrunken_co2 < 0 &
                log2fc_shrunken_ph < 0 ~
                "concordant_down",

            log2fc_shrunken_co2 > 0 &
                log2fc_shrunken_ph < 0 ~
                "co2_up_ph_down",

            log2fc_shrunken_co2 < 0 &
                log2fc_shrunken_ph > 0 ~
                "co2_down_ph_up",

            TRUE ~ "undetermined"
        ),

        gene_label = ifelse(
            is.na(gene_name) |
                trimws(gene_name) == "",
            gene_id,
            gene_name
        )
    )

cat("\nSignificant DEG overlap:\n")
print(table(comparison_data$significant_overlap))

cat("\nLarge-effect DEG overlap:\n")
print(table(comparison_data$large_effect_overlap))


# 6. Overlap summary and Jaccard similarity ------------------

summarize_overlap <- function(a, b, selection) {

    intersection <- sum(a & b)
    union_size <- sum(a | b)

    data.frame(
        selection = selection,
        total_genes = length(a),
        high_co2 = sum(a),
        low_ph = sum(b),
        shared = intersection,
        high_co2_only = sum(a & !b),
        low_ph_only = sum(!a & b),
        neither = sum(!a & !b),
        union = union_size,

        jaccard = ifelse(
            union_size > 0,
            intersection / union_size,
            NA_real_
        ),

        shared_percent_co2 = ifelse(
            sum(a) > 0,
            100 * intersection / sum(a),
            NA_real_
        ),

        shared_percent_ph = ifelse(
            sum(b) > 0,
            100 * intersection / sum(b),
            NA_real_
        )
    )
}

overlap_summary <- bind_rows(

    summarize_overlap(
        comparison_data$significant_co2,
        comparison_data$significant_ph,
        "significant"
    ),

    summarize_overlap(
        comparison_data$large_effect_co2,
        comparison_data$large_effect_ph,
        "large_effect"
    )
)

cat("\nOverlap summary:\n")
print(overlap_summary)


# 7. Direction concordance -----------------------------------

summarize_direction <- function(data, selection) {

    counts <- table(
        factor(
            data$shared_direction,
            levels = c(
                names(direction_colors),
                "undetermined"
            )
        )
    )

    summary <- data.frame(
        selection = selection,
        direction = names(counts),
        genes = as.integer(counts)
    )

    total <- sum(summary$genes)

    summary$percentage <- if (total > 0) {
        100 * summary$genes / total
    } else {
        rep(0, nrow(summary))
    }

    # Validate percentages.

    stopifnot(
        all(is.finite(summary$percentage)),
        all(summary$percentage >= 0),
        all(summary$percentage <= 100),
        all(
            summary$percentage[summary$genes == 0] == 0
        )
    )

    if (total > 0) {

        stopifnot(
            abs(sum(summary$percentage) - 100) < 1e-8
        )

    } else {

        stopifnot(
            all(summary$percentage == 0)
        )
    }

    return(summary)
}

direction_summary <- bind_rows(

    summarize_direction(
        comparison_data %>%
            filter(significant_overlap == "shared"),
        "significant"
    ),

    summarize_direction(
        comparison_data %>%
            filter(large_effect_overlap == "shared"),
        "large_effect"
    )
)

cat("\nDirection concordance:\n")
print(direction_summary)

cat("\nDirection percentage validation: PASS\n")


# 8. LFC correlation -----------------------------------------

correlation_summary <- data.frame(

    estimation_method = c(
        "MLE",
        "apeglm"
    ),

    total_genes = nrow(comparison_data),

    pearson = c(
        cor(
            comparison_data$log2fc_mle_co2,
            comparison_data$log2fc_mle_ph,
            method = "pearson"
        ),
        cor(
            comparison_data$log2fc_shrunken_co2,
            comparison_data$log2fc_shrunken_ph,
            method = "pearson"
        )
    ),

    spearman = c(
        cor(
            comparison_data$log2fc_mle_co2,
            comparison_data$log2fc_mle_ph,
            method = "spearman"
        ),
        cor(
            comparison_data$log2fc_shrunken_co2,
            comparison_data$log2fc_shrunken_ph,
            method = "spearman"
        )
    )
)

cat("\nLFC correlation summary:\n")
print(correlation_summary)


# 9. Venn diagrams -------------------------------------------

cat("\nGenerating Venn diagrams...\n")

# Draw schematic circles using base R.
# Circle areas are not proportional to set sizes.

draw_venn <- function(summary_row, title) {

    plot(
        NA,
        xlim = c(-2, 2),
        ylim = c(-1.5, 1.6),
        asp = 1,
        axes = FALSE,
        xlab = "",
        ylab = "",
        main = title
    )

    symbols(
        x = c(-0.65, 0.65),
        y = c(0, 0),
        circles = c(1.15, 1.15),
        inches = FALSE,
        add = TRUE,
        bg = adjustcolor(
            c("#3979BD", "#0D9488"),
            alpha.f = 0.25
        ),
        fg = c("#3979BD", "#0D9488"),
        lwd = 2
    )

    text(
        c(-0.9, 0.9),
        c(1.35, 1.35),
        labels = c("High CO2", "Low pH"),
        font = 2,
        col = c("#3979BD", "#0D9488")
    )

    text(
        x = c(-1.05, 0, 1.05),
        y = c(0, 0, 0),
        labels = c(
            summary_row$high_co2_only,
            summary_row$shared,
            summary_row$low_ph_only
        ),
        cex = 1.8,
        font = 2
    )

    text(
        0,
        -1.35,
        labels = sprintf(
            "Jaccard index: %.3f",
            summary_row$jaccard
        ),
        cex = 0.9
    )
}

png(
    file.path(output_dir, "deg_overlap_venn.png"),
    width = 3000,
    height = 1700,
    res = 300,
    bg = "white"
)

par(
    mfrow = c(1, 2),
    mar = c(2, 1, 3, 1),
    oma = c(2, 0, 0, 0)
)

draw_venn(
    overlap_summary[1, ],
    "Significant DEGs"
)

draw_venn(
    overlap_summary[2, ],
    "Significant large-effect DEGs"
)

mtext(
    "Schematic diagrams - circle areas are not proportional",
    side = 1,
    outer = TRUE,
    line = 0.5,
    cex = 0.8
)

dev.off()


# 10. Direction concordance plot ------------------------------

cat("\nGenerating direction concordance plot...\n")

direction_plot_data <- direction_summary %>%
    filter(direction != "undetermined") %>%
    mutate(
        selection = factor(
            selection,
            levels = c(
                "significant",
                "large_effect"
            ),
            labels = c(
                "Significant DEGs",
                "Large-effect DEGs"
            )
        ),

        direction = factor(
            direction,
            levels = names(direction_colors)
        )
    )

direction_plot <- ggplot(
    direction_plot_data,
    aes(
        x = direction,
        y = genes,
        fill = direction
    )
) +
    geom_col(width = 0.65) +
    geom_text(
        aes(label = genes),
        vjust = -0.5,
        size = 4
    ) +
    facet_wrap(~ selection) +
    scale_fill_manual(
        values = direction_colors,
        labels = direction_labels,
        drop = FALSE
    ) +
    scale_y_continuous(
        expand = expansion(mult = c(0, 0.15))
    ) +
    labs(
        title = "Direction of shared stress responses",
        subtitle = "Concordance and opposition of differential expression",
        x = NULL,
        y = "Number of shared genes"
    ) +
    plot_theme +
    theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()
    )

ggsave(
    file.path(output_dir, "direction_concordance.png"),
    plot = direction_plot,
    width = 11,
    height = 6,
    dpi = 300,
    bg = "white"
)


# 11. Comparative LFC scatter plot ---------------------------

cat("\nGenerating LFC comparison...\n")

scatter_data <- bind_rows(

    comparison_data %>%
        transmute(
            gene_id,
            gene_label,
            significant_overlap,
            lfc_co2 = log2fc_mle_co2,
            lfc_ph = log2fc_mle_ph,
            estimation_method = "MLE"
        ),

    comparison_data %>%
        transmute(
            gene_id,
            gene_label,
            significant_overlap,
            lfc_co2 = log2fc_shrunken_co2,
            lfc_ph = log2fc_shrunken_ph,
            estimation_method = "apeglm"
        )
)

scatter_data$estimation_method <- factor(
    scatter_data$estimation_method,
    levels = c("MLE", "apeglm")
)

# Draw non-significant genes first.

scatter_data <- scatter_data %>%
    arrange(significant_overlap != "neither")

axis_limit <- ceiling(
    max(
        abs(scatter_data$lfc_co2),
        abs(scatter_data$lfc_ph)
    )
)

# Label up to eight shared DEGs with the largest
# combined shrunken effect.

label_ids <- comparison_data %>%
    filter(significant_overlap == "shared") %>%
    mutate(
        combined_effect = sqrt(
            log2fc_shrunken_co2^2 +
            log2fc_shrunken_ph^2
        )
    ) %>%
    arrange(
        desc(combined_effect),
        gene_id
    ) %>%
    slice_head(n = 8) %>%
    pull(gene_id)

scatter_labels <- scatter_data %>%
    filter(
        gene_id %in% label_ids,
        estimation_method == "apeglm"
    )

correlation_labels <- correlation_summary %>%
    mutate(
        estimation_method = factor(
            estimation_method,
            levels = c("MLE", "apeglm")
        ),

        label = sprintf(
            "Pearson r = %.3f\nSpearman rho = %.3f",
            pearson,
            spearman
        )
    )

scatter_plot <- ggplot(
    scatter_data,
    aes(
        x = lfc_co2,
        y = lfc_ph,
        color = significant_overlap
    )
) +
    geom_hline(
        yintercept = 0,
        color = "grey50"
    ) +
    geom_vline(
        xintercept = 0,
        color = "grey50"
    ) +
    geom_abline(
        slope = 1,
        intercept = 0,
        linetype = "dashed",
        color = "grey45"
    ) +
    geom_point(
        size = 1.3,
        alpha = 0.65
    ) +
    geom_text_repel(
        data = scatter_labels,
        aes(label = gene_label),
        color = "grey15",
        size = 3,
        max.overlaps = Inf,
        seed = 42,
        show.legend = FALSE
    ) +
    geom_text(
        data = correlation_labels,
        aes(
            x = -axis_limit + 0.4,
            y = axis_limit - 0.4,
            label = label
        ),
        inherit.aes = FALSE,
        hjust = 0,
        vjust = 1,
        size = 3.5
    ) +
    scale_color_manual(
        values = overlap_colors,
        labels = overlap_labels
    ) +
    coord_fixed(
        ratio = 1,
        xlim = c(-axis_limit, axis_limit),
        ylim = c(-axis_limit, axis_limit)
    ) +
    facet_wrap(
        ~ estimation_method,
        nrow = 1
    ) +
    labs(
        title = "Comparison of transcriptional stress responses",
        subtitle = "Gene-level fold changes across both contrasts",
        x = "High CO2 vs Control - log2 fold change",
        y = "Low pH vs Control - log2 fold change",
        caption = paste(
            "Dashed diagonal: identical estimated effects.",
            "Correlations are descriptive."
        )
    ) +
    guides(
        color = guide_legend(
            override.aes = list(
                size = 3,
                alpha = 1
            )
        )
    ) +
    plot_theme

ggsave(
    file.path(output_dir, "lfc_comparison.png"),
    plot = scatter_plot,
    width = 12,
    height = 7,
    dpi = 300,
    bg = "white"
)


# 12. Export comparison tables -------------------------------

export_table <- function(data, filename) {

    write.table(
        data,
        file = file.path(output_dir, filename),
        sep = "\t",
        row.names = FALSE,
        quote = TRUE,
        na = "NA"
    )
}

export_table(
    comparison_data,
    "all_genes_comparison.tsv"
)

export_table(
    overlap_summary,
    "overlap_summary.tsv"
)

export_table(
    direction_summary,
    "direction_summary.tsv"
)

export_table(
    correlation_summary,
    "correlation_summary.tsv"
)

# Export gene lists for both selection levels.

for (selection in c("significant", "large_effect")) {

    overlap_column <- paste0(
        selection,
        "_overlap"
    )

    for (category in c(
        "shared",
        "high_co2_only",
        "low_ph_only"
    )) {

        selected <- comparison_data[
            comparison_data[[overlap_column]] == category,
            ,
            drop = FALSE
        ]

        export_table(
            selected,
            paste0(
                selection,
                "_",
                category,
                ".tsv"
            )
        )
    }
}


# 13. Final validation ---------------------------------------

stopifnot(

    nrow(comparison_data) == 5411,

    all(
        overlap_summary$shared +
        overlap_summary$high_co2_only +
        overlap_summary$low_ph_only +
        overlap_summary$neither ==
        overlap_summary$total_genes
    ),

    all(
        overlap_summary$shared +
        overlap_summary$high_co2_only ==
        overlap_summary$high_co2
    ),

    all(
        overlap_summary$shared +
        overlap_summary$low_ph_only ==
        overlap_summary$low_ph
    ),

    all(
        overlap_summary$shared +
        overlap_summary$high_co2_only +
        overlap_summary$low_ph_only ==
        overlap_summary$union
    ),

    all(
        comparison_data$large_effect_overlap != "shared" |
        comparison_data$significant_overlap == "shared"
    ),

    all(abs(correlation_summary$pearson) <= 1),
    all(abs(correlation_summary$spearman) <= 1),

    nrow(scatter_data) ==
        2 * nrow(comparison_data),

    !any(
        comparison_data$shared_direction == "undetermined",
        na.rm = TRUE
    )
)

# Validate consistency with previous DE results.

stopifnot(
    overlap_summary$high_co2[1] == sum(co2$significant),
    overlap_summary$low_ph[1] == sum(ph$significant),
    overlap_summary$high_co2[2] == sum(co2$large_effect),
    overlap_summary$low_ph[2] == sum(ph$large_effect)
)

for (selection in overlap_summary$selection) {

    expected <- overlap_summary$shared[
        overlap_summary$selection == selection
    ]

    observed <- sum(
        direction_summary$genes[
            direction_summary$selection == selection
        ]
    )

    stopifnot(observed == expected)
}

cat("\nComparison validation: PASS\n")


# 14. Save results and session information -------------------

saveRDS(
    list(
        comparison_data = comparison_data,
        overlap_summary = overlap_summary,
        direction_summary = direction_summary,
        correlation_summary = correlation_summary,
        parameters = list(
            alpha = alpha,
            lfc_threshold = lfc_threshold,
            seed = 42
        )
    ),
    file.path(output_dir, "de_comparison.rds")
)

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "session_info.txt")
)

expected_files <- c(
    "deg_overlap_venn.png",
    "direction_concordance.png",
    "lfc_comparison.png",
    "all_genes_comparison.tsv",
    "overlap_summary.tsv",
    "direction_summary.tsv",
    "correlation_summary.tsv",
    "significant_shared.tsv",
    "significant_high_co2_only.tsv",
    "significant_low_ph_only.tsv",
    "large_effect_shared.tsv",
    "large_effect_high_co2_only.tsv",
    "large_effect_low_ph_only.tsv",
    "de_comparison.rds",
    "session_info.txt"
)

expected_paths <- file.path(
    output_dir,
    expected_files
)

stopifnot(
    all(file.exists(expected_paths)),
    all(file.info(expected_paths)$size > 0)
)

cat("\nOutput validation: PASS\n")

cat("\nComparative analysis completed successfully.\n")