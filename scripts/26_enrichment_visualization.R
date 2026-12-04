
#!/usr/bin/env Rscript

# ============================================================
# 26. Functional enrichment visualization
# GO dot plots and functional comparison
# ============================================================

suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(tidyr)
})


# 1. Configuration --------------------------------------------

input_file <- file.path(
    "results", "statistics",
    "functional_enrichment",
    "enrichment_results.rds"
)

output_dir <- file.path(
    "results", "statistics",
    "enrichment_visualization"
)

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

top_n <- 15L

group_order <- c(
    "high_co2_up",
    "high_co2_down",
    "low_ph_up",
    "low_ph_down"
)

group_labels <- c(
    high_co2_up = "High CO2 - Up",
    high_co2_down = "High CO2 - Down",
    low_ph_up = "Low pH - Up",
    low_ph_down = "Low pH - Down"
)

ontology_labels <- c(
    BP = "Biological Process",
    MF = "Molecular Function",
    CC = "Cellular Component"
)

ontology_colors <- c(
    BP = "#3979BD",
    MF = "#0D9488",
    CC = "#94A3B8"
)

write_tsv <- function(data, filename) {

    write.table(
        data,
        file = filename,
        sep = "\t",
        row.names = FALSE,
        quote = TRUE,
        na = "NA"
    )
}

plot_theme <- theme_bw(base_size = 12) +
    theme(
        plot.title = element_text(
            face = "bold",
            size = 15
        ),
        plot.subtitle = element_text(
            color = "grey35",
            size = 10
        ),
        strip.background = element_rect(
            fill = "#F1F5F9",
            color = "#CBD5E1"
        ),
        strip.text = element_text(
            face = "bold"
        ),
        panel.grid.minor = element_blank(),
        legend.position = "right"
    )


# 2. Import and validate results -------------------------------

stopifnot(file.exists(input_file))

enrichment <- readRDS(input_file)

terms <- enrichment$significant_terms
all_terms <- enrichment$all_terms
summary_data <- enrichment$enrichment_summary

alpha_go <- enrichment$parameters$alpha_go

required_columns <- c(
    "ID",
    "Description",
    "gene_list",
    "ontology",
    "Count",
    "p.adjust",
    "effective_degs",
    "fold_enrichment"
)

stopifnot(
    all(required_columns %in% names(terms)),
    all(terms$p.adjust < alpha_go),
    all(terms$p.adjust >= 0),
    all(terms$Count > 0),
    all(terms$effective_degs >= terms$Count),
    all(terms$gene_list %in% group_order),
    all(terms$ontology %in% names(ontology_labels)),
    !anyDuplicated(
        terms[, c("gene_list", "ontology", "ID")]
    ),
    sum(summary_data$significant_terms) ==
        nrow(terms),
    sum(summary_data$tested_terms) ==
        nrow(all_terms)
)

cat("Significant GO results:", nrow(terms), "\n")
cat("Total GO tests:", nrow(all_terms), "\n")
cat("Input validation: PASS\n")


# 3. Prepare dot plot data -------------------------------------

plot_data <- terms %>%
    mutate(
        gene_ratio = Count / effective_degs,

        neg_log10_padj = -log10(
            pmax(p.adjust, .Machine$double.xmin)
        ),

        gene_list = factor(
            gene_list,
            levels = group_order
        ),

        ontology = factor(
            ontology,
            levels = c("BP", "MF", "CC")
        )
    ) %>%
    group_by(gene_list, ontology) %>%
    arrange(
        p.adjust,
        desc(fold_enrichment),
        ID,
        .by_group = TRUE
    ) %>%
    slice_head(n = top_n) %>%
    ungroup()

stopifnot(
    all(plot_data$gene_ratio > 0),
    all(plot_data$gene_ratio <= 1),
    all(is.finite(plot_data$neg_log10_padj))
)

selection_summary <- plot_data %>%
    count(
        gene_list,
        ontology,
        name = "displayed_terms"
    )

stopifnot(
    all(selection_summary$displayed_terms <= top_n)
)

cat("\nSelected terms for visualization:\n")
print(selection_summary, n = Inf)

write_tsv(
    plot_data,
    file.path(output_dir, "dotplot_data.tsv")
)


# 4. GO dot plots ---------------------------------------------

# Common scales allow comparisons across figures.

ratio_max <- max(plot_data$gene_ratio)

count_max <- max(plot_data$Count)

color_limits <- range(
    plot_data$neg_log10_padj
)

for (ont in names(ontology_labels)) {

    ont_data <- plot_data %>%
        filter(ontology == ont)

    if (nrow(ont_data) == 0) {

        cat("\nNo significant terms for", ont, "\n")
        next
    }

    # Unique labels allow independent ordering
    # within each group.

    ont_data <- ont_data %>%
        arrange(
            gene_list,
            desc(p.adjust),
            fold_enrichment,
            ID
        ) %>%
        mutate(
            term_label = paste(
                Description,
                ID,
                sep = " | "
            ),

            term_key = paste(
                gene_list,
                term_label,
                sep = "___"
            ),

            term_key = factor(
                term_key,
                levels = unique(term_key)
            )
        )

    # Include groups without significant terms.

    empty_groups <- setdiff(
        group_order,
        as.character(unique(ont_data$gene_list))
    )

    empty_data <- data.frame(
        gene_list = factor(
            empty_groups,
            levels = group_order
        ),
        gene_ratio = rep(
            ratio_max / 2,
            length(empty_groups)
        ),
        term_key = rep(
            "No significant terms",
            length(empty_groups)
        )
    )

    p <- ggplot(
        ont_data,
        aes(
            x = gene_ratio,
            y = term_key
        )
    ) +
        geom_point(
            aes(
                size = Count,
                color = neg_log10_padj
            ),
            alpha = 0.9
        ) +
        facet_wrap(
            ~ gene_list,
            ncol = 2,
            scales = "free_y",
            drop = FALSE,
            labeller = as_labeller(group_labels)
        ) +
        scale_y_discrete(
            labels = function(x) {

                labels <- sub(
                    "^.*?___",
                    "",
                    x
                )

                labels <- sub(
                    " \\| GO:[0-9]+$",
                    "",
                    labels
                )

                vapply(
                    labels,
                    function(label) {
                        paste(
                            strwrap(label, width = 42),
                            collapse = "\n"
                        )
                    },
                    character(1)
                )
            }
        ) +
        scale_x_continuous(
            limits = c(0, ratio_max * 1.05),
            labels = scales::label_percent(
                accuracy = 1
            )
        ) +
        scale_size_area(
            max_size = 10,
            limits = c(0, count_max)
        ) +
        scale_color_gradient(
            low = "#3979BD",
            high = "#B91C1C",
            limits = color_limits
        ) +
        labs(
            title = paste(
                "GO enrichment -",
                ontology_labels[[ont]]
            ),
            subtitle = paste0(
                "Top ", top_n,
                " significant terms per DEG list",
                " | BH-adjusted p < ", alpha_go
            ),
            x = "Gene ratio",
            y = NULL,
            size = "Gene count",
            color = expression(
                -log[10]("adjusted p")
            )
        ) +
        plot_theme +
        theme(
            axis.text.y = element_text(size = 9),
            panel.spacing = grid::unit(1.2, "lines")
        )

    if (nrow(empty_data) > 0) {

        p <- p +
            geom_text(
                data = empty_data,
                aes(
                    x = gene_ratio,
                    y = term_key,
                    label = "No significant terms"
                ),
                inherit.aes = FALSE,
                color = "grey40",
                size = 3.5
            )
    }

    filename <- file.path(
        output_dir,
        paste0("go_dotplot_", ont, ".png")
    )

    ggsave(
        filename,
        plot = p,
        width = 18,
        height = 13,
        dpi = 300,
        bg = "white"
    )

    cat("\nSaved:", filename, "\n")
}


# 5. Enrichment summary ---------------------------------------

summary_plot_data <- summary_data %>%
    mutate(
        gene_list = factor(
            gene_list,
            levels = group_order
        ),
        ontology = factor(
            ontology,
            levels = c("BP", "MF", "CC")
        )
    )

p_summary <- ggplot(
    summary_plot_data,
    aes(
        x = gene_list,
        y = significant_terms,
        fill = ontology
    )
) +
    geom_col(
        position = position_dodge(width = 0.8),
        width = 0.7
    ) +
    geom_text(
        aes(label = significant_terms),
        position = position_dodge(width = 0.8),
        vjust = -0.5,
        size = 3.5
    ) +
    scale_fill_manual(
        values = ontology_colors
    ) +
    scale_x_discrete(
        labels = group_labels
    ) +
    scale_y_continuous(
        expand = expansion(mult = c(0, 0.12))
    ) +
    labs(
        title = "Significant GO enrichment results",
        subtitle = paste0(
            "BH-adjusted p < ", alpha_go,
            " | Separate correction per analysis"
        ),
        x = NULL,
        y = "Number of significant GO terms",
        fill = "Ontology"
    ) +
    plot_theme

ggsave(
    file.path(
        output_dir,
        "go_enrichment_summary.png"
    ),
    plot = p_summary,
    width = 11,
    height = 6,
    dpi = 300,
    bg = "white"
)


# 6. Compare GO terms between conditions ----------------------

overlap_rows <- list()
overlap_term_tables <- list()

for (direction in c("up", "down")) {

    for (ont in names(ontology_labels)) {

        co2_group <- paste0(
            "high_co2_", direction
        )

        ph_group <- paste0(
            "low_ph_", direction
        )

        co2_terms <- unique(
            terms$ID[
                terms$gene_list == co2_group &
                terms$ontology == ont
            ]
        )

        ph_terms <- unique(
            terms$ID[
                terms$gene_list == ph_group &
                terms$ontology == ont
            ]
        )

        shared <- intersect(co2_terms, ph_terms)

        co2_only <- setdiff(co2_terms, ph_terms)

        ph_only <- setdiff(ph_terms, co2_terms)

        union_terms <- union(co2_terms, ph_terms)

        stopifnot(
            length(co2_only) + length(shared) ==
                length(co2_terms),

            length(ph_only) + length(shared) ==
                length(ph_terms),

            length(co2_only) +
                length(ph_only) +
                length(shared) ==
                length(union_terms)
        )

        analysis_name <- paste(
            direction, ont, sep = "_"
        )

        overlap_rows[[analysis_name]] <- data.frame(
            direction = direction,
            ontology = ont,
            high_co2_total = length(co2_terms),
            low_ph_total = length(ph_terms),
            high_co2_only = length(co2_only),
            shared = length(shared),
            low_ph_only = length(ph_only),
            union = length(union_terms),
            jaccard = if (length(union_terms) > 0) {
                length(shared) / length(union_terms)
            } else {
                NA_real_
            }
        )

        term_comparison <- data.frame(
            direction = rep(
                direction,
                length(union_terms)
            ),
            ontology = rep(
                ont,
                length(union_terms)
            ),
            go_id = union_terms,
            category = ifelse(
                union_terms %in% shared,
                "Shared",
                ifelse(
                    union_terms %in% co2_only,
                    "High CO2 only",
                    "Low pH only"
                )
            )
        )

        overlap_term_tables[[analysis_name]] <-
            term_comparison
    }
}

overlap_summary <- bind_rows(overlap_rows)

overlap_terms <- bind_rows(overlap_term_tables)

go_descriptions <- terms %>%
    select(
        go_id = ID,
        go_description = Description
    ) %>%
    distinct()

stopifnot(
    !anyDuplicated(go_descriptions$go_id)
)

overlap_terms <- overlap_terms %>%
    left_join(
        go_descriptions,
        by = "go_id"
    )

cat("\nFunctional overlap summary:\n")
print(overlap_summary, row.names = FALSE)

write_tsv(
    overlap_summary,
    file.path(output_dir, "go_overlap_summary.tsv")
)

write_tsv(
    overlap_terms,
    file.path(output_dir, "go_overlap_terms.tsv")
)


# 7. Functional overlap visualization ------------------------

overlap_plot_data <- overlap_summary %>%
    select(
        direction,
        ontology,
        high_co2_only,
        shared,
        low_ph_only
    ) %>%
    pivot_longer(
        cols = c(
            high_co2_only,
            shared,
            low_ph_only
        ),
        names_to = "category",
        values_to = "term_count"
    ) %>%
    mutate(
        category = factor(
            category,
            levels = c(
                "high_co2_only",
                "shared",
                "low_ph_only"
            )
        ),
        ontology = factor(
            ontology,
            levels = c("BP", "MF", "CC")
        ),
        direction = factor(
            direction,
            levels = c("up", "down"),
            labels = c(
                "Upregulated",
                "Downregulated"
            )
        )
    )

p_overlap <- ggplot(
    overlap_plot_data,
    aes(
        x = ontology,
        y = term_count,
        fill = category
    )
) +
    geom_col(
        width = 0.65,
        position = position_stack(reverse = TRUE)
    ) +
    geom_text(
        aes(
            label = ifelse(
                term_count > 0,
                term_count,
                ""
            )
        ),
        position = position_stack(
            vjust = 0.5,
            reverse = TRUE
        ),
        color = "white",
        fontface = "bold",
        size = 3.5
    ) +
    facet_wrap(
        ~ direction,
        ncol = 2
    ) +
    scale_fill_manual(
        values = c(
            high_co2_only = "#3979BD",
            shared = "#64748B",
            low_ph_only = "#0D9488"
        ),
        labels = c(
            high_co2_only = "High CO2 only",
            shared = "Shared",
            low_ph_only = "Low pH only"
        )
    ) +
    labs(
        title = "Functional overlap between stress conditions",
        subtitle = paste(
            "Overlap of significant GO identifiers",
            "within the same expression direction"
        ),
        x = "Gene Ontology",
        y = "Number of significant GO terms",
        fill = NULL,
        caption = paste(
            "\"Only\" indicates significance in one condition,",
            "not a statistically demonstrated condition-specific effect."
        )
    ) +
    plot_theme

ggsave(
    file.path(output_dir, "go_overlap.png"),
    plot = p_overlap,
    width = 11,
    height = 6,
    dpi = 300,
    bg = "white"
)


# 8. Final validation -----------------------------------------

stopifnot(
    nrow(overlap_summary) == 6L,
    !anyDuplicated(
        overlap_summary[, c("direction", "ontology")]
    ),
    sum(overlap_summary$union) ==
        nrow(overlap_terms),
    all(
        overlap_summary$high_co2_total +
        overlap_summary$low_ph_total -
        overlap_summary$shared ==
        overlap_summary$union
    ),
    all(
        is.na(overlap_summary$jaccard) |
        (
            overlap_summary$jaccard >= 0 &
            overlap_summary$jaccard <= 1
        )
    )
)

expected_figures <- c(
    paste0(
        "go_dotplot_",
        unique(as.character(plot_data$ontology)),
        ".png"
    ),
    "go_enrichment_summary.png",
    "go_overlap.png"
)

figure_paths <- file.path(
    output_dir,
    expected_figures
)

stopifnot(
    all(file.exists(figure_paths)),
    all(file.info(figure_paths)$size > 0)
)

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "session_info.txt")
)

cat("\nFigures generated:", length(figure_paths), "\n")
cat("Functional overlap validation: PASS\n")
cat("Figure validation: PASS\n")
cat("\nFunctional enrichment visualization completed.\n")
