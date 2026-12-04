# ============================================================
# RNA-seq analysis
# Phase 6.1 - Principal Component Analysis
# ============================================================

library(DESeq2)
library(ggplot2)

# 1. Load VST data -------------------------------------------

vsd <- readRDS(
    "results/statistics/transformation/vst_data.rds"
)

vst_counts <- assay(vsd)

sample_metadata <- as.data.frame(
    colData(vsd)
)

output_dir <- "results/statistics/pca"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

stopifnot(
    inherits(vsd, "DESeqTransform"),
    all(is.finite(vst_counts)),
    !anyDuplicated(rownames(vst_counts)),
    !anyDuplicated(colnames(vst_counts)),
    identical(
        colnames(vst_counts),
        rownames(sample_metadata)
    ),
    !anyNA(sample_metadata$condition),
    nrow(vst_counts) >= 1000
)

cat("Input dimensions:\n")
print(dim(vst_counts))

cat("\nExperimental conditions:\n")
print(table(sample_metadata$condition))

# 2. Rank genes by variance ----------------------------------

gene_variances <- apply(
    vst_counts,
    1,
    var
)

gene_ranking <- order(
    gene_variances,
    decreasing = TRUE
)

gene_variance_summary <- data.frame(
    gene_id = rownames(vst_counts)[gene_ranking],
    variance = gene_variances[gene_ranking],
    rank = seq_along(gene_ranking)
)

rownames(gene_variance_summary) <- NULL

cat("\nGene variance distribution:\n")
print(summary(gene_variances))

cat("\nTop 10 most variable genes:\n")
print(head(gene_variance_summary, 10))

gene_sets <- list(

    "Top 500" = gene_ranking[seq_len(500)],

    "Top 1000" = gene_ranking[seq_len(1000)],

    "All genes" = seq_len(nrow(vst_counts))
)

cat("\nGene sets:\n")
print(sapply(gene_sets, length))

# 3. Perform PCA ---------------------------------------------

pca_results <- lapply(
    gene_sets,
    function(indices) {

        selected_counts <- vst_counts[
            indices,
            ,
            drop = FALSE
        ]

        prcomp(
            t(selected_counts),
            center = TRUE,
            scale. = FALSE,
            rank. = ncol(vst_counts) - 1
        )
    }
)

cat("\nPCA score dimensions:\n")

for (name in names(pca_results)) {

    cat("\n", name, ":\n", sep = "")

    print(dim(pca_results[[name]]$x))
}

# 4. Explained variance -------------------------------------

variance_explained <- do.call(
    rbind,
    lapply(names(pca_results), function(name) {

        pca <- pca_results[[name]]

        eigenvalues <- pca$sdev^2

        percentages <- 100 * eigenvalues /
            sum(eigenvalues)

        n_components <- ncol(pca$x)

        data.frame(
            gene_set = name,
            component = seq_len(n_components),
            eigenvalue = eigenvalues[
                seq_len(n_components)
            ],
            explained_variance = percentages[
                seq_len(n_components)
            ],
            cumulative_variance = cumsum(
                percentages[seq_len(n_components)]
            )
        )
    })
)

rownames(variance_explained) <- NULL

variance_explained$gene_set <- factor(
    variance_explained$gene_set,
    levels = names(gene_sets)
)

cat("\nExplained variance:\n")
print(variance_explained, row.names = FALSE)

# 5. Extract PCA scores --------------------------------------

pca_scores <- do.call(
    rbind,
    lapply(names(pca_results), function(name) {

        scores <- as.data.frame(
            pca_results[[name]]$x
        )

        scores$sample <- rownames(scores)

        scores$condition <- sample_metadata[
            scores$sample,
            "condition"
        ]

        scores$gene_set <- name

        scores
    })
)

rownames(pca_scores) <- NULL

pca_scores$gene_set <- factor(
    pca_scores$gene_set,
    levels = names(gene_sets)
)

cat("\nPCA scores:\n")
print(pca_scores, row.names = FALSE)

# 5.1 Extract gene loadings ----------------------------------

pca_loadings <- do.call(
    rbind,
    lapply(names(pca_results), function(name) {

        loadings <- as.data.frame(
            pca_results[[name]]$rotation
        )

        loadings$gene_id <- rownames(loadings)

        loadings$gene_set <- name

        loadings
    })
)

rownames(pca_loadings) <- NULL

# 6. Visualizations ------------------------------------------

condition_colors <- c(
    "control" = "#64748B",
    "high_co2" = "#3979BD",
    "low_ph" = "#0D9488"
)

gene_set_colors <- c(
    "Top 500" = "#64748B",
    "Top 1000" = "#3979BD",
    "All genes" = "#0D9488"
)

# 6.1 Scree plot ---------------------------------------------

p_scree <- ggplot(
    variance_explained,
    aes(
        x = component,
        y = explained_variance,
        color = gene_set,
        group = gene_set
    )
) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    scale_x_continuous(breaks = 1:8) +
    scale_color_manual(values = gene_set_colors) +
    labs(
        title = "PCA scree plot",
        x = "Principal component",
        y = "Explained variance (%)",
        color = "Gene set"
    ) +
    theme_bw(base_size = 12) +
    theme(
        legend.position = "bottom"
    )

ggsave(
    file.path(output_dir, "scree_plot.png"),
    plot = p_scree,
    width = 9,
    height = 5,
    dpi = 300
)

# 6.2 Cumulative explained variance --------------------------

p_cumulative <- ggplot(
    variance_explained,
    aes(
        x = component,
        y = cumulative_variance,
        color = gene_set,
        group = gene_set
    )
) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    scale_x_continuous(breaks = 1:8) +
    scale_y_continuous(limits = c(0, 100)) +
    scale_color_manual(values = gene_set_colors) +
    labs(
        title = "Cumulative explained variance",
        x = "Number of principal components",
        y = "Cumulative explained variance (%)",
        color = "Gene set"
    ) +
    theme_bw(base_size = 12) +
    theme(
        legend.position = "bottom"
    )

ggsave(
    file.path(output_dir, "cumulative_variance.png"),
    plot = p_cumulative,
    width = 9,
    height = 5,
    dpi = 300
)# 6.2 Cumulative explained variance --------------------------

p_cumulative <- ggplot(
    variance_explained,
    aes(
        x = component,
        y = cumulative_variance,
        color = gene_set,
        group = gene_set
    )
) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    scale_x_continuous(breaks = 1:8) +
    scale_y_continuous(limits = c(0, 100)) +
    scale_color_manual(values = gene_set_colors) +
    labs(
        title = "Cumulative explained variance",
        x = "Number of principal components",
        y = "Cumulative explained variance (%)",
        color = "Gene set"
    ) +
    theme_bw(base_size = 12) +
    theme(
        legend.position = "bottom"
    )

ggsave(
    file.path(output_dir, "cumulative_variance.png"),
    plot = p_cumulative,
    width = 9,
    height = 5,
    dpi = 300
)

# 6.3 PCA score plots ----------------------------------------

library(ggrepel)

make_pca_plot <- function(gene_set, pc_x, pc_y) {

    plot_data <- pca_scores[
        pca_scores$gene_set == gene_set,
    ]

    variance_data <- variance_explained[
        variance_explained$gene_set == gene_set,
    ]

    x_name <- paste0("PC", pc_x)
    y_name <- paste0("PC", pc_y)

    x_label <- sprintf(
        "%s (%.1f%%)",
        x_name,
        variance_data$explained_variance[
            variance_data$component == pc_x
        ]
    )

    y_label <- sprintf(
        "%s (%.1f%%)",
        y_name,
        variance_data$explained_variance[
            variance_data$component == pc_y
        ]
    )

    ggplot(
        plot_data,
        aes(
            x = .data[[x_name]],
            y = .data[[y_name]],
            color = condition
        )
    ) +
        geom_hline(
            yintercept = 0,
            linetype = "dashed",
            color = "grey80"
        ) +
        geom_vline(
            xintercept = 0,
            linetype = "dashed",
            color = "grey80"
        ) +
        geom_point(size = 3.5) +
        geom_text_repel(
            aes(label = sample),
            size = 3,
            seed = 42,
            max.overlaps = Inf,
            show.legend = FALSE
        ) +
        scale_color_manual(
            values = condition_colors
        ) +
        coord_equal() +
        labs(
            title = paste("PCA -", gene_set),
            x = x_label,
            y = y_label,
            color = "Condition"
        ) +
        theme_bw(base_size = 12) +
        theme(
            legend.position = "bottom"
        )
}

for (name in names(gene_sets)) {

    file_label <- tolower(
        gsub(" ", "_", name)
    )

    p_pc12 <- make_pca_plot(
        name,
        1,
        2
    )

    p_pc13 <- make_pca_plot(
        name,
        1,
        3
    )

    ggsave(
        file.path(
            output_dir,
            paste0("pca_", file_label, "_pc1_pc2.png")
        ),
        plot = p_pc12,
        width = 8,
        height = 7,
        dpi = 300
    )

    ggsave(
        file.path(
            output_dir,
            paste0("pca_", file_label, "_pc1_pc3.png")
        ),
        plot = p_pc13,
        width = 8,
        height = 7,
        dpi = 300
    )
}

# 6.4 PCA sensitivity comparison -----------------------------

panel_labels <- sapply(
    names(gene_sets),
    function(name) {

        v <- variance_explained[
            variance_explained$gene_set == name,
        ]

        sprintf(
            "%s\nPC1: %.1f%% | PC2: %.1f%%",
            name,
            v$explained_variance[1],
            v$explained_variance[2]
        )
    }
)

p_comparison <- ggplot(
    pca_scores,
    aes(
        x = PC1,
        y = PC2,
        color = condition
    )
) +
    geom_point(size = 3) +
    geom_text_repel(
        aes(label = sample),
        size = 2.5,
        seed = 42,
        max.overlaps = Inf,
        show.legend = FALSE
    ) +
    facet_wrap(
        ~ gene_set,
        nrow = 1,
        labeller = as_labeller(panel_labels)
    ) +
    scale_color_manual(
        values = condition_colors
    ) +
    coord_equal() +
    labs(
        title = "PCA sensitivity to gene selection",
        x = "PC1",
        y = "PC2",
        color = "Condition",
        caption = paste(
            "PC orientations and score magnitudes",
            "may differ between gene sets."
        )
    ) +
    theme_bw(base_size = 12) +
    theme(
        legend.position = "bottom"
    )

ggsave(
    file.path(output_dir, "pca_comparison.png"),
    plot = p_comparison,
    width = 15,
    height = 6,
    dpi = 300
)

# 7. Validate PCA results ------------------------------------

for (name in names(pca_results)) {

    pca <- pca_results[[name]]

    v <- variance_explained[
        variance_explained$gene_set == name,
    ]

    stopifnot(
        nrow(pca$x) == ncol(vst_counts),

        ncol(pca$x) == ncol(vst_counts) - 1,

        nrow(pca$rotation) ==
            length(gene_sets[[name]]),

        identical(
            rownames(pca$x),
            colnames(vst_counts)
        ),

        all(is.finite(pca$x)),

        all(is.finite(pca$rotation)),

        all(v$explained_variance >= 0),

        abs(sum(v$explained_variance) - 100) < 1e-8,

        max(abs(colMeans(pca$x))) < 1e-8,

        isTRUE(
            all.equal(
                unname(crossprod(pca$rotation)),
                diag(ncol(pca$rotation)),
                tolerance = 1e-8
            )
        )
    )

    cat(
        "\nPCA validation - ",
        name,
        ": PASS\n",
        sep = ""
    )
}

# 8. Export PCA results --------------------------------------

saveRDS(
    list(
        pca_results = pca_results,
        gene_sets = lapply(
            gene_sets,
            function(indices) {
                rownames(vst_counts)[indices]
            }
        ),
        sample_metadata = sample_metadata,
        variance_explained = variance_explained
    ),
    file.path(output_dir, "pca_results.rds")
)

write.table(
    gene_variance_summary,
    file.path(output_dir, "gene_variance_ranking.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    variance_explained,
    file.path(output_dir, "explained_variance.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    pca_scores,
    file.path(output_dir, "pca_scores.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    pca_loadings,
    file.path(output_dir, "pca_loadings.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "session_info.txt")
)

cat("\nPCA completed successfully.\n")