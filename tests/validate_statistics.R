#!/usr/bin/env Rscript

# ============================================================
# Statistical reproducibility validation
# Manual analysis vs Nextflow pipeline
# ============================================================

suppressPackageStartupMessages({
    library(DESeq2)
})

# 1. Configuration --------------------------------------------

manual_dir <- "results/statistics"
nextflow_dir <- "results_nextflow/statistics"

tolerance <- 1e-8

checks <- logical(0)


# 2. Validation functions -------------------------------------

check <- function(name, result) {

    passed <- isTRUE(result)

    checks[name] <<- passed

    cat(
        name, ": ",
        if (passed) "PASS" else "FAIL",
        "\n",
        sep = ""
    )
}

compare_numeric <- function(a, b) {

    isTRUE(
        all.equal(
            a,
            b,
            tolerance = tolerance,
            check.attributes = TRUE
        )
    )
}

load_pair <- function(relative_path) {

    manual_file <- file.path(
        manual_dir,
        relative_path
    )

    nextflow_file <- file.path(
        nextflow_dir,
        relative_path
    )

    stopifnot(
        file.exists(manual_file),
        file.exists(nextflow_file)
    )

    list(
        manual = readRDS(manual_file),
        nextflow = readRDS(nextflow_file)
    )
}


# 3. Data import ----------------------------------------------

cat("\n=== DATA IMPORT ===\n")

raw <- load_pair("import/raw_data.rds")

check(
    "Raw count matrix",
    identical(
        raw$manual$count_matrix,
        raw$nextflow$count_matrix
    )
)

check(
    "Sample metadata",
    identical(
        raw$manual$sample_metadata,
        raw$nextflow$sample_metadata
    )
)

check(
    "Gene annotation",
    identical(
        raw$manual$gene_annotation,
        raw$nextflow$gene_annotation
    )
)


# 4. Filtering ------------------------------------------------

cat("\n=== FILTERING ===\n")

filtered <- load_pair(
    "filtering/filtered_data.rds"
)

check(
    "Filtered count matrix",
    identical(
        filtered$manual$count_matrix,
        filtered$nextflow$count_matrix
    )
)

check(
    "Number of retained genes",
    nrow(filtered$nextflow$count_matrix) == 5411
)

check(
    "Filtering parameters",
    identical(
        filtered$manual$filtering_parameters,
        filtered$nextflow$filtering_parameters
    )
)


# 5. Normalization --------------------------------------------

cat("\n=== NORMALIZATION ===\n")

normalized <- load_pair(
    "normalization/normalized_dds.rds"
)

check(
    "Raw counts preserved",
    identical(
        counts(normalized$manual),
        counts(normalized$nextflow)
    )
)

check(
    "Size factors",
    compare_numeric(
        sizeFactors(normalized$manual),
        sizeFactors(normalized$nextflow)
    )
)

check(
    "Normalized counts",
    compare_numeric(
        counts(normalized$manual, normalized = TRUE),
        counts(normalized$nextflow, normalized = TRUE)
    )
)

check(
    "Experimental design",
    identical(
        design(normalized$manual),
        design(normalized$nextflow)
    )
)


# 6. Variance stabilizing transformation -----------------------

cat("\n=== VST ===\n")

vst <- load_pair(
    "transformation/vst_data.rds"
)

check(
    "VST expression matrix",
    compare_numeric(
        assay(vst$manual),
        assay(vst$nextflow)
    )
)


# 7. Exploratory analysis -------------------------------------

cat("\n=== EXPLORATORY ANALYSIS ===\n")

pca <- load_pair(
    "pca/pca_results.rds"
)

check(
    "PCA results",
    compare_numeric(
        pca$manual,
        pca$nextflow
    )
)

distances <- load_pair(
    "sample_distances/sample_distances.rds"
)

check(
    "Sample distances and correlations",
    compare_numeric(
        distances$manual,
        distances$nextflow
    )
)


# 8. DESeq2 model ---------------------------------------------

cat("\n=== DESEQ2 MODEL ===\n")

model <- load_pair(
    "model/fitted_dds.rds"
)

check(
    "Model coefficients",
    compare_numeric(
        coef(model$manual),
        coef(model$nextflow)
    )
)

check(
    "Gene dispersions",
    compare_numeric(
        dispersions(model$manual),
        dispersions(model$nextflow)
    )
)

check(
    "Cook's distances",
    compare_numeric(
        assays(model$manual)[["cooks"]],
        assays(model$nextflow)[["cooks"]]
    )
)

check(
    "Coefficient names",
    identical(
        resultsNames(model$manual),
        resultsNames(model$nextflow)
    )
)


# 9. Differential expression ----------------------------------

cat("\n=== DIFFERENTIAL EXPRESSION ===\n")

de <- load_pair(
    "differential_expression/de_results.rds"
)

comparisons <- c(
    "high_co2_vs_control",
    "low_ph_vs_control"
)

for (comparison in comparisons) {

    manual <- de$manual$comparisons[[comparison]]$result_table

    automated <- de$nextflow$comparisons[[comparison]]$result_table

    manual <- manual[order(manual$gene_id), ]
    automated <- automated[order(automated$gene_id), ]

    rownames(manual) <- NULL
    rownames(automated) <- NULL

    check(
        paste(comparison, "- gene identifiers"),
        identical(
            manual$gene_id,
            automated$gene_id
        )
    )

    check(
        paste(comparison, "- adjusted p-values"),
        compare_numeric(
            manual$padj,
            automated$padj
        )
    )

    check(
        paste(comparison, "- shrunken log2FC"),
        compare_numeric(
            manual$log2fc_shrunken,
            automated$log2fc_shrunken
        )
    )

    check(
        paste(comparison, "- significant genes"),
        identical(
            manual$significant,
            automated$significant
        )
    )

    check(
        paste(comparison, "- complete result table"),
        compare_numeric(
            manual,
            automated
        )
    )
}


# 10. Functional enrichment -----------------------------------

cat("\n=== FUNCTIONAL ENRICHMENT ===\n")

go <- load_pair(
    "functional_enrichment/enrichment_results.rds"
)

go_components <- c(
    "parameters",
    "universe",
    "gene_lists",
    "go_mapping",
    "annotation_coverage",
    "deg_coverage",
    "enrichment_summary",
    "all_terms",
    "significant_terms",
    "significant_term_genes"
)

for (component in go_components) {

    check(
        paste("GO -", component),

        component %in% names(go$manual) &&
        component %in% names(go$nextflow) &&
        compare_numeric(
            go$manual[[component]],
            go$nextflow[[component]]
        )
    )
}

check(
    "Number of significant GO results",
    nrow(go$nextflow$significant_terms) == 284
)


# 11. Validation summary ---------------------------------------

cat("\n=== VALIDATION SUMMARY ===\n")

cat("Passed:", sum(checks), "\n")
cat("Failed:", sum(!checks), "\n")
cat("Total:", length(checks), "\n")

if (!all(checks)) {

    cat("\nFailed checks:\n")
    print(names(checks)[!checks])

    cat("\nVALIDATION FAILED\n")

    quit(status = 1)
}

cat("\nVALIDATION PASSED\n")