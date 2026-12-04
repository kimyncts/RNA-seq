
#!/usr/bin/env Rscript

# ============================================================
# 25. Functional enrichment analysis
# Method: GO Over-Representation Analysis (ORA)
# Organism: Saccharomyces cerevisiae
# ============================================================

suppressPackageStartupMessages({
    library(clusterProfiler)
    library(org.Sc.sgd.db)
    library(AnnotationDbi)
    library(GO.db)
    library(dplyr)
})

# 1. Configuration --------------------------------------------

input_file <- file.path(
    "results", "statistics",
    "differential_expression", "de_results.rds"
)

output_dir <- file.path(
    "results", "statistics", "functional_enrichment"
)

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

alpha_de <- 0.05
alpha_go <- 0.05

min_gs_size <- 10L
max_gs_size <- 500L

ontologies <- c("BP", "MF", "CC")

org_db <- org.Sc.sgd.db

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

cat("clusterProfiler:",
    as.character(packageVersion("clusterProfiler")), "\n")

cat("org.Sc.sgd.db:",
    as.character(packageVersion("org.Sc.sgd.db")), "\n")

cat("GO.db:",
    as.character(packageVersion("GO.db")), "\n")


# 2. Import and validate DE results ---------------------------

stopifnot(file.exists(input_file))

de_data <- readRDS(input_file)

co2 <- de_data$comparisons$
    high_co2_vs_control$result_table

ph <- de_data$comparisons$
    low_ph_vs_control$result_table

required_columns <- c(
    "gene_id",
    "gene_name",
    "gene_description",
    "padj",
    "log2fc_shrunken",
    "significant"
)

stopifnot(
    all(required_columns %in% names(co2)),
    all(required_columns %in% names(ph)),
    !anyNA(co2$gene_id),
    !anyNA(ph$gene_id),
    !anyDuplicated(co2$gene_id),
    !anyDuplicated(ph$gene_id),
    setequal(co2$gene_id, ph$gene_id),
    all(is.finite(co2$padj)),
    all(is.finite(ph$padj)),
    all(co2$padj >= 0 & co2$padj <= 1),
    all(ph$padj >= 0 & ph$padj <= 1),
    all(co2$significant == (co2$padj < alpha_de)),
    all(ph$significant == (ph$padj < alpha_de)),
    all(is.finite(
        co2$log2fc_shrunken[co2$significant]
    )),
    all(is.finite(
        ph$log2fc_shrunken[ph$significant]
    ))
)

universe <- unique(co2$gene_id)

cat("\nInitial universe:", length(universe), "\n")
cat("Input validation: PASS\n")


# 3. Define DEG lists -----------------------------------------

gene_lists <- list(

    high_co2_up = co2$gene_id[
        co2$padj < alpha_de &
        co2$log2fc_shrunken > 0
    ],

    high_co2_down = co2$gene_id[
        co2$padj < alpha_de &
        co2$log2fc_shrunken < 0
    ],

    low_ph_up = ph$gene_id[
        ph$padj < alpha_de &
        ph$log2fc_shrunken > 0
    ],

    low_ph_down = ph$gene_id[
        ph$padj < alpha_de &
        ph$log2fc_shrunken < 0
    ]
)

stopifnot(
    all(vapply(
        gene_lists,
        function(x) all(x %in% universe),
        logical(1)
    )),
    all(vapply(
        gene_lists,
        function(x) !anyDuplicated(x),
        logical(1)
    )),
    length(intersect(
        gene_lists$high_co2_up,
        gene_lists$high_co2_down
    )) == 0,
    length(intersect(
        gene_lists$low_ph_up,
        gene_lists$low_ph_down
    )) == 0,
    sum(lengths(gene_lists[1:2])) ==
        sum(co2$significant),
    sum(lengths(gene_lists[3:4])) ==
        sum(ph$significant)
)

cat("\nDEG list sizes:\n")
print(lengths(gene_lists))


# 4. Retrieve GO annotations ----------------------------------

db_ids <- AnnotationDbi::keys(
    org_db,
    keytype = "ORF"
)

matched_ids <- intersect(universe, db_ids)
unmatched_ids <- setdiff(universe, db_ids)

stopifnot(length(matched_ids) > 0)

cat("\nIdentifier mapping:\n")
cat("Matched:", length(matched_ids), "\n")
cat("Unmatched:", length(unmatched_ids), "\n")

go_annotations <- AnnotationDbi::select(
    org_db,
    keys = matched_ids,
    keytype = "ORF",
    columns = c(
        "GOALL",
        "ONTOLOGYALL",
        "EVIDENCEALL"
    )
)

go_annotations <- go_annotations %>%
    filter(
        !is.na(GOALL),
        ONTOLOGYALL %in% ontologies
    )

# Keep only GO terms recognized by GO.db.

valid_go_ids <- AnnotationDbi::keys(
    GO.db,
    keytype = "GOID"
)

invalid_go_ids <- setdiff(
    unique(go_annotations$GOALL),
    valid_go_ids
)

go_annotations <- go_annotations %>%
    filter(GOALL %in% valid_go_ids)

# Deduplicate gene-term associations.
# Multiple evidence codes must not inflate gene counts.

go_mapping <- go_annotations %>%
    select(
        gene_id = ORF,
        go_id = GOALL,
        ontology = ONTOLOGYALL
    ) %>%
    distinct()

stopifnot(
    !anyDuplicated(go_mapping),
    all(go_mapping$gene_id %in% universe),
    all(go_mapping$go_id %in% valid_go_ids)
)

cat("\nGO annotation rows:",
    nrow(go_annotations), "\n")

cat("Unique gene-GO associations:",
    nrow(go_mapping), "\n")

cat("Unrecognized GO terms:",
    length(invalid_go_ids), "\n")

cat("GO mapping validation: PASS\n")


# 5. Annotation coverage --------------------------------------

coverage_summary <- bind_rows(
    lapply(ontologies, function(ont) {

        mapping <- go_mapping %>%
            filter(ontology == ont)

        annotated_ids <- unique(mapping$gene_id)

        data.frame(
            ontology = ont,
            initial_universe = length(universe),
            annotated_genes = length(annotated_ids),
            unannotated_genes =
                length(universe) - length(annotated_ids),
            coverage_percent =
                100 * length(annotated_ids) /
                length(universe),
            go_terms = length(unique(mapping$go_id))
        )
    })
)

deg_coverage <- bind_rows(
    lapply(names(gene_lists), function(list_name) {

        ids <- gene_lists[[list_name]]

        bind_rows(
            lapply(ontologies, function(ont) {

                annotated_ids <- unique(
                    go_mapping$gene_id[
                        go_mapping$ontology == ont
                    ]
                )

                mapped_ids <- intersect(
                    ids,
                    annotated_ids
                )

                data.frame(
                    gene_list = list_name,
                    ontology = ont,
                    total_degs = length(ids),
                    annotated_degs = length(mapped_ids),
                    unannotated_degs =
                        length(ids) - length(mapped_ids),
                    coverage_percent =
                        if (length(ids) > 0) {
                            100 * length(mapped_ids) /
                                length(ids)
                        } else {
                            NA_real_
                        }
                )
            })
        )
    })
)

cat("\nAnnotation coverage:\n")
print(coverage_summary)

cat("\nDEG annotation coverage:\n")
print(deg_coverage)


# 6. Preserve original gene annotations -----------------------

gene_annotation <- co2 %>%
    select(
        gene_id,
        gene_name,
        gene_description
    )

if ("gene_type" %in% names(co2)) {
    gene_annotation$gene_type <- co2$gene_type
}

stopifnot(
    !anyDuplicated(gene_annotation$gene_id),
    setequal(gene_annotation$gene_id, universe)
)


# 7. Run GO enrichment ----------------------------------------

ora_results <- list()
summary_rows <- list()
all_tables <- list()
significant_tables <- list()
term_gene_tables <- list()

for (list_name in names(gene_lists)) {

    ids <- gene_lists[[list_name]]

    ora_results[[list_name]] <- list()

    for (ont in ontologies) {

        analysis_name <- paste(
            list_name, ont, sep = "_"
        )

        analysis_dir <- file.path(
            output_dir, list_name, ont
        )

        dir.create(
            analysis_dir,
            recursive = TRUE,
            showWarnings = FALSE
        )

        cat("\n========================================\n")
        cat("Analysis:", analysis_name, "\n")
        cat("Input DEGs:", length(ids), "\n")
        cat("========================================\n")

        # Use permissive reporting cutoffs to retain
        # non-significant results for auditing.
        # Apply the final BH threshold afterwards.

        ego <- if (length(ids) > 0) {

            clusterProfiler::enrichGO(
                gene = ids,
                universe = universe,
                OrgDb = org_db,
                keyType = "ORF",
                ont = ont,
                pAdjustMethod = "BH",
                pvalueCutoff = 1,
                qvalueCutoff = 1,
                minGSSize = min_gs_size,
                maxGSSize = max_gs_size,
                readable = FALSE
            )

        } else {
            NULL
        }

        ora_results[[list_name]][ont] <- list(ego)

        result_table <- if (!is.null(ego)) {

            as.data.frame(ego@result)

        } else {

            data.frame()
        }

        effective_universe <- if (!is.null(ego)) {
            ego@universe
        } else {
            character(0)
        }

        stopifnot(
            all(effective_universe %in% universe)
        )

        # Handle analyses without testable GO terms.

        if (nrow(result_table) == 0) {

            summary_rows[[analysis_name]] <- data.frame(
                gene_list = list_name,
                ontology = ont,
                input_degs = length(ids),
                initial_universe = length(universe),
                effective_universe =
                    length(effective_universe),
                tested_terms = 0L,
                significant_terms = 0L,
                status = "no_testable_terms"
            )

            writeLines(
                "No testable GO terms.",
                file.path(analysis_dir, "status.txt")
            )

            cat("No testable GO terms.\n")

            next
        }

        result_table <- result_table %>%
            mutate(
                gene_list = list_name,
                ontology = ont,
                significant = !is.na(p.adjust) &
                    p.adjust < alpha_go
            ) %>%
            arrange(p.adjust, pvalue, ID)

        # Parse GeneRatio and BgRatio.

        parse_ratio <- function(x) {

            parts <- strsplit(
                as.character(x), "/", fixed = TRUE
            )

            stopifnot(all(lengths(parts) == 2))

            matrix(
                as.numeric(unlist(parts)),
                ncol = 2,
                byrow = TRUE
            )
        }

        gene_ratio <- parse_ratio(
            result_table$GeneRatio
        )

        bg_ratio <- parse_ratio(
            result_table$BgRatio
        )

        result_table$overlap_genes <- gene_ratio[, 1]
        result_table$effective_degs <- gene_ratio[, 2]

        result_table$term_size <- bg_ratio[, 1]
        result_table$background_size <- bg_ratio[, 2]

        result_table$expected_genes <-
            result_table$effective_degs *
            result_table$term_size /
            result_table$background_size

        result_table$fold_enrichment <-
            result_table$overlap_genes /
            result_table$expected_genes

        # Independently recompute hypergeometric p-values.

        manual_pvalues <- phyper(
            q = result_table$overlap_genes - 1,
            m = result_table$term_size,
            n = result_table$background_size -
                result_table$term_size,
            k = result_table$effective_degs,
            lower.tail = FALSE
        )

        manual_padj <- p.adjust(
            result_table$pvalue,
            method = "BH"
        )

        stopifnot(
            !anyDuplicated(result_table$ID),
            all(result_table$Count ==
                result_table$overlap_genes),
            all(result_table$term_size >= min_gs_size),
            all(result_table$term_size <= max_gs_size),
            all(result_table$background_size ==
                length(effective_universe)),
            all(result_table$pvalue >= 0 &
                result_table$pvalue <= 1),
            all(result_table$p.adjust >= 0 &
                result_table$p.adjust <= 1),
            isTRUE(all.equal(
                manual_pvalues,
                result_table$pvalue,
                tolerance = 1e-10
            )),
            isTRUE(all.equal(
                manual_padj,
                result_table$p.adjust,
                tolerance = 1e-10
            ))
        )

        significant_table <- result_table %>%
            filter(significant)

        # Recover genes associated with significant terms.

        term_genes <- bind_rows(
            lapply(
                seq_len(nrow(significant_table)),
                function(i) {

                    term <- significant_table[i, ]

                    term_ids <- unique(
                        strsplit(
                            term$geneID,
                            "/",
                            fixed = TRUE
                        )[[1]]
                    )

                    stopifnot(
                        all(term_ids %in% ids),
                        all(term_ids %in%
                            effective_universe),
                        length(term_ids) == term$Count
                    )

                    data.frame(
                        gene_list = list_name,
                        ontology = ont,
                        go_id = term$ID,
                        go_description = term$Description,
                        go_padj = term$p.adjust,
                        gene_id = term_ids
                    )
                }
            )
        )

        if (nrow(term_genes) > 0) {

            source_de <- if (
                startsWith(list_name, "high_co2")
            ) {
                co2
            } else {
                ph
            }

            term_genes <- term_genes %>%
                left_join(
                    gene_annotation,
                    by = "gene_id"
                ) %>%
                left_join(
                    source_de %>%
                        select(
                            gene_id,
                            gene_padj = padj,
                            log2fc_shrunken
                        ),
                    by = "gene_id"
                )

            stopifnot(
                !anyNA(term_genes$gene_padj),
                all(term_genes$gene_padj < alpha_de)
            )

        } else {

            term_genes <- data.frame(
                gene_list = character(),
                ontology = character(),
                go_id = character(),
                go_description = character(),
                go_padj = numeric(),
                gene_id = character(),
                gene_name = character(),
                gene_description = character(),
                gene_padj = numeric(),
                log2fc_shrunken = numeric()
            )
        }

        # Export analysis-specific results.

        write_tsv(
            result_table,
            file.path(analysis_dir, "all_terms.tsv")
        )

        write_tsv(
            significant_table,
            file.path(
                analysis_dir, "significant_terms.tsv"
            )
        )

        write_tsv(
            term_genes,
            file.path(
                analysis_dir, "significant_term_genes.tsv"
            )
        )

        writeLines(
            sort(effective_universe),
            file.path(
                analysis_dir, "effective_universe.txt"
            )
        )

        summary_rows[[analysis_name]] <- data.frame(
            gene_list = list_name,
            ontology = ont,
            input_degs = length(ids),
            initial_universe = length(universe),
            effective_universe =
                length(effective_universe),
            tested_terms = nrow(result_table),
            significant_terms =
                nrow(significant_table),
            status = "completed"
        )

        all_tables[[analysis_name]] <- result_table

        significant_tables[[analysis_name]] <-
            significant_table

        term_gene_tables[[analysis_name]] <- term_genes

        cat("Effective universe:",
            length(effective_universe), "\n")

        cat("Effective DEG denominator:",
            paste(
                unique(result_table$effective_degs),
                collapse = ", "
            ), "\n")

        cat("Tested terms:",
            nrow(result_table), "\n")

        cat("Significant terms:",
            nrow(significant_table), "\n")

        cat("Hypergeometric validation: PASS\n")
        cat("BH correction validation: PASS\n")
    }
}


# 8. Combine enrichment results -------------------------------

enrichment_summary <- bind_rows(summary_rows)

all_terms <- bind_rows(all_tables)

significant_terms <- bind_rows(significant_tables)

significant_term_genes <- bind_rows(term_gene_tables)

cat("\n========================================\n")
cat("FINAL GO ENRICHMENT SUMMARY\n")
cat("========================================\n")

print(enrichment_summary, row.names = FALSE)

cat("\nTotal tested terms across analyses:",
    nrow(all_terms), "\n")

cat("Total significant terms across analyses:",
    nrow(significant_terms), "\n")


# 9. Final validation -----------------------------------------

stopifnot(
    nrow(enrichment_summary) ==
        length(gene_lists) * length(ontologies),
    !anyDuplicated(
        enrichment_summary[, c("gene_list", "ontology")]
    ),
    sum(enrichment_summary$tested_terms) ==
        nrow(all_terms),
    sum(enrichment_summary$significant_terms) ==
        nrow(significant_terms)
)

if (nrow(significant_terms) > 0) {

    stopifnot(
        all(significant_terms$p.adjust < alpha_go),
        all(significant_terms$significant)
    )
}

cat("\nEnrichment validation: PASS\n")


# 10. Export combined results ---------------------------------

write_tsv(
    enrichment_summary,
    file.path(output_dir, "enrichment_summary.tsv")
)

write_tsv(
    coverage_summary,
    file.path(output_dir, "annotation_coverage.tsv")
)

write_tsv(
    deg_coverage,
    file.path(output_dir, "deg_annotation_coverage.tsv")
)

write_tsv(
    all_terms,
    file.path(output_dir, "all_go_terms.tsv")
)

write_tsv(
    significant_terms,
    file.path(output_dir, "significant_go_terms.tsv")
)

write_tsv(
    significant_term_genes,
    file.path(output_dir, "significant_term_genes.tsv")
)

write_tsv(
    go_mapping,
    file.path(output_dir, "go_mapping.tsv")
)

writeLines(
    sort(universe),
    file.path(output_dir, "initial_universe.txt")
)

writeLines(
    unmatched_ids,
    file.path(output_dir, "unmatched_gene_ids.txt")
)

writeLines(
    invalid_go_ids,
    file.path(output_dir, "unrecognized_go_ids.txt")
)

write_tsv(
    AnnotationDbi::metadata(org_db),
    file.path(output_dir, "orgdb_metadata.tsv")
)

write_tsv(
    AnnotationDbi::metadata(GO.db),
    file.path(output_dir, "go_db_metadata.tsv")
)

parameters <- list(
    method = "ORA",
    test = "hypergeometric",
    key_type = "ORF",
    alpha_de = alpha_de,
    alpha_go = alpha_go,
    p_adjust_method = "BH",
    min_gs_size = min_gs_size,
    max_gs_size = max_gs_size,
    ontologies = ontologies,
    evidence_filter = "none",
    direction_estimator = "apeglm"
)

saveRDS(
    list(
        parameters = parameters,
        universe = universe,
        gene_lists = gene_lists,
        gene_annotation = gene_annotation,
        go_mapping = go_mapping,
        annotation_coverage = coverage_summary,
        deg_coverage = deg_coverage,
        ora_results = ora_results,
        enrichment_summary = enrichment_summary,
        all_terms = all_terms,
        significant_terms = significant_terms,
        significant_term_genes = significant_term_genes
    ),
    file.path(output_dir, "enrichment_results.rds")
)

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "session_info.txt")
)

cat("\nFunctional enrichment completed successfully.\n")
