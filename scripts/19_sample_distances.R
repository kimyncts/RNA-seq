# ============================================================
# RNA-seq analysis
# Phase 6.2 - Sample distances and hierarchical clustering
# ============================================================

library(DESeq2)
library(ggplot2)
library(pheatmap)

# 1. Load VST data -------------------------------------------

vsd <- readRDS(
    "results/statistics/transformation/vst_data.rds"
)

vst_counts <- assay(vsd)

sample_metadata <- as.data.frame(
    colData(vsd)
)

output_dir <- "results/statistics/sample_distances"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

stopifnot(
    identical(
        colnames(vst_counts),
        rownames(sample_metadata)
    ),
    all(is.finite(vst_counts)),
    !anyNA(vst_counts),
    ncol(vst_counts) == 9,
    nrow(vst_counts) == 5411
)

cat("Input dimensions:\n")
print(dim(vst_counts))

cat("\nSamples per condition:\n")
print(table(sample_metadata$condition))

# 2. Compute Euclidean distances -----------------------------

sample_distances <- dist(
    t(vst_counts),
    method = "euclidean"
)

distance_matrix <- as.matrix(
    sample_distances
)

cat("\nEuclidean distance matrix:\n")
print(round(distance_matrix, 3))

cat("\nDistance distribution:\n")
print(summary(as.numeric(sample_distances)))

stopifnot(
    identical(
        rownames(distance_matrix),
        colnames(distance_matrix)
    ),
    isSymmetric(distance_matrix),
    all(diag(distance_matrix) == 0),
    all(distance_matrix >= 0),
    all(is.finite(distance_matrix)),
    length(sample_distances) == 36
)

cat("\nDistance matrix validation: PASS\n")


# 3. Hierarchical clustering ---------------------------------

sample_clustering <- hclust(
    sample_distances,
    method = "ward.D2"
)

cat("\nHierarchical clustering:\n")
print(sample_clustering)

cat("\nClustering sample order:\n")
print(
    sample_clustering$labels[
        sample_clustering$order
    ]
)

png(
    file.path(output_dir, "sample_dendrogram.png"),
    width = 3000,
    height = 1800,
    res = 300
)

plot(
    sample_clustering,
    main = "Hierarchical clustering of RNA-seq samples",
    sub = "Euclidean distance - Ward.D2",
    xlab = "",
    ylab = "Height",
    hang = -1,
    cex = 0.8
)

dev.off()

# 4. Pearson correlation -------------------------------------

correlation_matrix <- cor(
    vst_counts,
    method = "pearson"
)

cat("\nPearson correlation matrix:\n")
print(round(correlation_matrix, 4))

stopifnot(
    isSymmetric(correlation_matrix),
    all(is.finite(correlation_matrix)),
    all(abs(diag(correlation_matrix) - 1) < 1e-10),
    all(abs(correlation_matrix) <= 1 + 1e-10)
)

cat("\nCorrelation matrix validation: PASS\n")

# 5. Pairwise distance analysis ------------------------------

pair_indices <- which(
    upper.tri(distance_matrix),
    arr.ind = TRUE
)

pairwise_summary <- data.frame(
    sample_1 = rownames(distance_matrix)[
        pair_indices[, 1]
    ],
    sample_2 = colnames(distance_matrix)[
        pair_indices[, 2]
    ],
    euclidean_distance = distance_matrix[pair_indices],
    pearson_correlation = correlation_matrix[pair_indices]
)

pairwise_summary$condition_1 <- as.character(
    sample_metadata[
        pairwise_summary$sample_1,
        "condition"
    ]
)

pairwise_summary$condition_2 <- as.character(
    sample_metadata[
        pairwise_summary$sample_2,
        "condition"
    ]
)

pairwise_summary$comparison_type <- ifelse(
    pairwise_summary$condition_1 ==
        pairwise_summary$condition_2,
    "Within condition",
    "Between conditions"
)

pairwise_summary$condition_pair <- vapply(
    seq_len(nrow(pairwise_summary)),
    function(i) {
        paste(
            sort(c(
                pairwise_summary$condition_1[i],
                pairwise_summary$condition_2[i]
            )),
            collapse = " vs "
        )
    },
    character(1)
)

stopifnot(
    nrow(pairwise_summary) == 36,
    sum(
        pairwise_summary$comparison_type ==
            "Within condition"
    ) == 9,
    sum(
        pairwise_summary$comparison_type ==
            "Between conditions"
    ) == 27
)

cat("\nPairwise comparisons:\n")
print(table(pairwise_summary$comparison_type))

cat("\nMean distance by comparison type:\n")

print(
    aggregate(
        euclidean_distance ~ comparison_type,
        data = pairwise_summary,
        FUN = mean
    )
)

cat("\nMean distance by condition pair:\n")

print(
    aggregate(
        euclidean_distance ~ condition_pair,
        data = pairwise_summary,
        FUN = mean
    )
)

cat("\nMean Pearson correlation by condition pair:\n")

print(
    aggregate(
        pearson_correlation ~ condition_pair,
        data = pairwise_summary,
        FUN = mean
    )
)

cat("\nWithin-condition distances:\n")

print(
    subset(
        pairwise_summary,
        comparison_type == "Within condition"
    ),
    row.names = FALSE
)

# 6. Visualization settings ----------------------------------

condition_colors <- c(
    control = "#64748B",
    high_co2 = "#3979BD",
    low_ph = "#0D9488"
)

annotation <- data.frame(
    Condition = sample_metadata$condition,
    row.names = rownames(sample_metadata)
)

annotation_colors <- list(
    Condition = condition_colors
)

# 6.1 Euclidean distance heatmap -----------------------------

pheatmap(
    distance_matrix,
    cluster_rows = sample_clustering,
    cluster_cols = sample_clustering,
    annotation_row = annotation,
    annotation_col = annotation,
    annotation_colors = annotation_colors,
    color = colorRampPalette(
        c("#F7FBFF", "#6BAED6", "#08306B")
    )(100),
    scale = "none",
    display_numbers = TRUE,
    number_format = "%.1f",
    fontsize_number = 8,
    fontsize_row = 9,
    fontsize_col = 9,
    border_color = NA,
    main = "Euclidean distances between samples",
    filename = file.path(
        output_dir,
        "sample_distance_heatmap.png"
    ),
    width = 9,
    height = 8
)

# 6.2 Pearson correlation heatmap ----------------------------

correlation_min <- min(correlation_matrix)

pheatmap(
    correlation_matrix,
    cluster_rows = sample_clustering,
    cluster_cols = sample_clustering,
    annotation_row = annotation,
    annotation_col = annotation,
    annotation_colors = annotation_colors,
    color = colorRampPalette(
        c("#F7FBFF", "#6BAED6", "#08306B")
    )(100),
    breaks = seq(
        correlation_min,
        1,
        length.out = 101
    ),
    scale = "none",
    display_numbers = TRUE,
    number_format = "%.3f",
    fontsize_number = 8,
    fontsize_row = 9,
    fontsize_col = 9,
    border_color = NA,
    main = "Pearson correlation between samples",
    filename = file.path(
        output_dir,
        "sample_correlation_heatmap.png"
    ),
    width = 9,
    height = 8
)

# 6.3 Within versus between condition distances -------------

pairwise_summary$comparison_type <- factor(
    pairwise_summary$comparison_type,
    levels = c(
        "Within condition",
        "Between conditions"
    )
)

p_comparison <- ggplot(
    pairwise_summary,
    aes(
        x = comparison_type,
        y = euclidean_distance,
        fill = comparison_type
    )
) +
    geom_boxplot(
        width = 0.5,
        alpha = 0.6,
        outlier.shape = NA
    ) +
    geom_jitter(
        position = position_jitter(
            width = 0.12,
            height = 0,
            seed = 42
        ),
        size = 2,
        alpha = 0.8
    ) +
    scale_fill_manual(
        values = c(
            "Within condition" = "#64748B",
            "Between conditions" = "#3979BD"
        )
    ) +
    labs(
        title = "Within- and between-condition distances",
        x = NULL,
        y = "Euclidean distance"
    ) +
    theme_bw(base_size = 12) +
    theme(
        legend.position = "none"
    )

ggsave(
    file.path(
        output_dir,
        "within_between_distances.png"
    ),
    plot = p_comparison,
    width = 7,
    height = 5,
    dpi = 300
)

# 6.4 Distances by condition pair ----------------------------

p_condition_pairs <- ggplot(
    pairwise_summary,
    aes(
        x = condition_pair,
        y = euclidean_distance,
        fill = comparison_type
    )
) +
    geom_boxplot(
        alpha = 0.6,
        outlier.shape = NA
    ) +
    geom_jitter(
        position = position_jitter(
            width = 0.1,
            height = 0,
            seed = 42
        ),
        size = 2,
        alpha = 0.8
    ) +
    scale_fill_manual(
        values = c(
            "Within condition" = "#64748B",
            "Between conditions" = "#3979BD"
        )
    ) +
    labs(
        title = "Transcriptomic distances by condition pair",
        x = NULL,
        y = "Euclidean distance",
        fill = "Comparison"
    ) +
    theme_bw(base_size = 12) +
    theme(
        axis.text.x = element_text(
            angle = 35,
            hjust = 1
        ),
        legend.position = "bottom"
    )

ggsave(
    file.path(
        output_dir,
        "condition_pair_distances.png"
    ),
    plot = p_condition_pairs,
    width = 10,
    height = 6,
    dpi = 300
)

# 7. Export results ------------------------------------------

write.table(
    distance_matrix,
    file.path(output_dir, "euclidean_distances.tsv"),
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

write.table(
    correlation_matrix,
    file.path(output_dir, "pearson_correlations.tsv"),
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

write.table(
    pairwise_summary,
    file.path(output_dir, "pairwise_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

saveRDS(
    list(
        sample_distances = sample_distances,
        distance_matrix = distance_matrix,
        correlation_matrix = correlation_matrix,
        sample_clustering = sample_clustering,
        pairwise_summary = pairwise_summary
    ),
    file.path(output_dir, "sample_distances.rds")
)

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "session_info.txt")
)

cat("\nSample distance analysis completed successfully.\n")