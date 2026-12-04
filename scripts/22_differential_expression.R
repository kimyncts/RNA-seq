#!/usr/bin/env Rscript

# ============================================================
# Differential expression analysis
# Saccharomyces cerevisiae RNA-seq project
#
# Method: DESeq2 Wald test + BH correction
# Effect size shrinkage: apeglm
# ============================================================

suppressPackageStartupMessages({
    library(DESeq2)
    library(apeglm)
})

# 1. Configuration -------------------------------------------

input_file <- "results/statistics/model/fitted_dds.rds"

output_dir <- "results/statistics/differential_expression"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

alpha <- 0.05
lfc_threshold <- 1

set.seed(42)

comparisons <- c(
    high_co2_vs_control = "condition_high_co2_vs_control",
    low_ph_vs_control = "condition_low_ph_vs_control"
)

cat("DESeq2 version:\n")
print(packageVersion("DESeq2"))

cat("\napeglm version:\n")
print(packageVersion("apeglm"))


# 2. Load and validate fitted model ---------------------------

stopifnot(file.exists(input_file))

dds <- readRDS(input_file)

cat("\nInput dimensions:\n")
print(dim(dds))

stopifnot(
    inherits(dds, "DESeqDataSet"),
    nrow(dds) == 5411,
    ncol(dds) == 9,
    identical(
        levels(dds$condition),
        c("control", "high_co2", "low_ph")
    ),
    all(table(dds$condition) == 3),
    all(unname(comparisons) %in% resultsNames(dds)),
    all(mcols(dds)$betaConv),
    all(is.finite(dispersions(dds))),
    all(dispersions(dds) > 0),
    all(is.finite(sizeFactors(dds))),
    all(sizeFactors(dds) > 0)
)

cat("\nInput validation: PASS\n")

cat("\nAvailable coefficients:\n")
print(resultsNames(dds))


# 3. Extract gene annotations --------------------------------

annotation_columns <- c(
    "gene_id",
    "gene_type",
    "gene_name",
    "gene_description"
)

stopifnot(
    all(annotation_columns %in% colnames(rowData(dds)))
)

gene_annotation <- as.data.frame(
    rowData(dds)[, annotation_columns]
)

stopifnot(
    identical(
        as.character(gene_annotation$gene_id),
        rownames(dds)
    ),
    !anyDuplicated(gene_annotation$gene_id)
)


# 4. Initialize result containers ----------------------------

all_results <- list()
summary_list <- list()
filtering_list <- list()


# 5. Differential expression analysis ------------------------

for (comparison in names(comparisons)) {

    coefficient <- unname(comparisons[comparison])

    cat("\n========================================\n")
    cat("Comparison:", comparison, "\n")
    cat("Coefficient:", coefficient, "\n")
    cat("========================================\n")

    # 5.1 Extract Wald test results ---------------------------

    res <- results(
        dds,
        name = coefficient,
        alpha = alpha,
        pAdjustMethod = "BH",
        independentFiltering = TRUE,
        cooksCutoff = TRUE,
        lfcThreshold = 0,
        altHypothesis = "greaterAbs"
    )

    cat("\nDESeq2 results summary:\n")
    summary(res, alpha = alpha)


    # 5.2 Log2 fold change shrinkage --------------------------

    cat("\nApplying apeglm shrinkage...\n")

    res_shrunken <- lfcShrink(
        dds,
        coef = coefficient,
        res = res,
        type = "apeglm",
        apeMethod = "nbinomCR",
        svalue = FALSE,
        quiet = TRUE
    )

    cat("\nShrinkage completed.\n")


    # 5.3 Validate statistical consistency --------------------

    stopifnot(
        identical(rownames(res), rownames(dds)),
        identical(rownames(res_shrunken), rownames(dds)),
        isTRUE(all.equal(
            res$pvalue,
            res_shrunken$pvalue
        )),
        isTRUE(all.equal(
            res$padj,
            res_shrunken$padj
        )),
        isTRUE(all.equal(
            res$baseMean,
            res_shrunken$baseMean
        ))
    )

    cat("\nShrinkage validation: PASS\n")


    # 5.4 Combine results and annotations ---------------------

    result_table <- data.frame(
        gene_annotation,

        base_mean = res$baseMean,

        log2fc_mle = res$log2FoldChange,
        lfc_se_mle = res$lfcSE,

        wald_statistic = res$stat,
        pvalue = res$pvalue,
        padj = res$padj,

        log2fc_shrunken = res_shrunken$log2FoldChange,
        lfc_posterior_sd = res_shrunken$lfcSE,

        dispersion = dispersions(dds),
        dispersion_outlier = mcols(dds)$dispOutlier,

        stringsAsFactors = FALSE
    )


    # 5.5 Identify significant genes -------------------------

    result_table$significant <-
        !is.na(result_table$padj) &
        result_table$padj < alpha

    result_table$large_effect <-
        result_table$significant &
        !is.na(result_table$log2fc_shrunken) &
        abs(result_table$log2fc_shrunken) >= lfc_threshold


    # 5.6 Classify statistical status -------------------------

    result_table$statistical_status <- ifelse(
        is.na(result_table$pvalue),
        "not_tested",
        ifelse(
            is.na(result_table$padj),
            "independent_filtered",
            ifelse(
                result_table$significant,
                "significant",
                "not_significant"
            )
        )
    )


    # 5.7 Classify expression direction -----------------------

    result_table$direction <- "not_significant"

    result_table$direction[
        is.na(result_table$padj)
    ] <- "not_evaluated"

    result_table$direction[
        result_table$significant
    ] <- "undetermined"

    result_table$direction[
        result_table$significant &
        !is.na(result_table$log2fc_shrunken) &
        result_table$log2fc_shrunken > 0
    ] <- "upregulated"

    result_table$direction[
        result_table$significant &
        !is.na(result_table$log2fc_shrunken) &
        result_table$log2fc_shrunken < 0
    ] <- "downregulated"


    # 5.8 Classify significance and effect size ---------------

    result_table$expression_status <-
        result_table$statistical_status

    result_table$expression_status[
        result_table$significant &
        !is.na(result_table$log2fc_shrunken)
    ] <- "significant_small_effect"

    result_table$expression_status[
        result_table$large_effect &
        result_table$direction == "upregulated"
    ] <- "upregulated_large_effect"

    result_table$expression_status[
        result_table$large_effect &
        result_table$direction == "downregulated"
    ] <- "downregulated_large_effect"


    # 5.9 Sort by adjusted p-value ----------------------------

    result_table <- result_table[
        order(
            result_table$padj,
            -abs(result_table$log2fc_shrunken),
            na.last = TRUE
        ),
        ,
        drop = FALSE
    ]

    rownames(result_table) <- NULL


    # 5.10 Extract DEG subsets --------------------------------

    significant_genes <- result_table[
        result_table$significant,
        ,
        drop = FALSE
    ]

    large_effect_genes <- result_table[
        result_table$large_effect,
        ,
        drop = FALSE
    ]

    upregulated_genes <- large_effect_genes[
        large_effect_genes$direction == "upregulated",
        ,
        drop = FALSE
    ]

    downregulated_genes <- large_effect_genes[
        large_effect_genes$direction == "downregulated",
        ,
        drop = FALSE
    ]


    # 5.11 Summarize differential expression -------------------

    comparison_summary <- data.frame(

        comparison = comparison,

        total_genes = nrow(result_table),

        genes_with_pvalue = sum(
            !is.na(result_table$pvalue)
        ),

        genes_with_padj = sum(
            !is.na(result_table$padj)
        ),

        not_tested = sum(
            is.na(result_table$pvalue)
        ),

        independent_filtered = sum(
            !is.na(result_table$pvalue) &
            is.na(result_table$padj)
        ),

        not_significant = sum(
            !is.na(result_table$padj) &
            result_table$padj >= alpha
        ),

        significant = nrow(significant_genes),

        significant_upregulated = sum(
            significant_genes$direction == "upregulated"
        ),

        significant_downregulated = sum(
            significant_genes$direction == "downregulated"
        ),

        significant_undetermined = sum(
            significant_genes$direction == "undetermined"
        ),

        significant_small_effect = sum(
            result_table$expression_status ==
                "significant_small_effect"
        ),

        significant_missing_lfc = sum(
            result_table$significant &
            is.na(result_table$log2fc_shrunken)
        ),

        large_effect = nrow(large_effect_genes),

        upregulated_large_effect = nrow(
            upregulated_genes
        ),

        downregulated_large_effect = nrow(
            downregulated_genes
        )
    )

    cat("\nDifferential expression summary:\n")
    print(comparison_summary)


    # 5.12 Record independent filtering -----------------------

    filtering_summary <- data.frame(
        comparison = comparison,
        alpha = alpha,
        filter_threshold = as.numeric(
            metadata(res)$filterThreshold
        ),
        filter_theta = as.numeric(
            metadata(res)$filterTheta
        )
    )

    cat("\nIndependent filtering parameters:\n")
    print(filtering_summary)


    # 5.13 Validate result tables -----------------------------

    stopifnot(

        nrow(result_table) == nrow(dds),

        !anyDuplicated(result_table$gene_id),

        setequal(
            result_table$gene_id,
            rownames(dds)
        ),

        all(
            result_table$pvalue[
                !is.na(result_table$pvalue)
            ] >= 0
        ),

        all(
            result_table$pvalue[
                !is.na(result_table$pvalue)
            ] <= 1
        ),

        all(
            result_table$padj[
                !is.na(result_table$padj)
            ] >= 0
        ),

        all(
            result_table$padj[
                !is.na(result_table$padj)
            ] <= 1
        ),

        all(significant_genes$padj < alpha),

        all(large_effect_genes$padj < alpha),

        all(
            abs(large_effect_genes$log2fc_shrunken) >=
                lfc_threshold
        ),

        all(
            upregulated_genes$log2fc_shrunken >=
                lfc_threshold
        ),

        all(
            downregulated_genes$log2fc_shrunken <=
                -lfc_threshold
        ),

        nrow(large_effect_genes) ==
            nrow(upregulated_genes) +
            nrow(downregulated_genes),

        comparison_summary$total_genes ==
            comparison_summary$not_tested +
            comparison_summary$independent_filtered +
            comparison_summary$not_significant +
            comparison_summary$significant,

        comparison_summary$significant ==
            comparison_summary$significant_small_effect +
            comparison_summary$significant_missing_lfc +
            comparison_summary$large_effect
    )

    cat("\nResult validation: PASS\n")


    # 5.14 Export comparison results --------------------------

    comparison_dir <- file.path(
        output_dir,
        comparison
    )

    dir.create(
        comparison_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )

    tables <- list(
        all_genes = result_table,
        significant_genes = significant_genes,
        large_effect_genes = large_effect_genes,
        upregulated_large_effect = upregulated_genes,
        downregulated_large_effect = downregulated_genes
    )

    for (table_name in names(tables)) {

        write.table(
            tables[[table_name]],
            file = file.path(
                comparison_dir,
                paste0(table_name, ".tsv")
            ),
            sep = "\t",
            row.names = FALSE,
            quote = TRUE,
            na = "NA"
        )
    }

    all_results[[comparison]] <- list(
        wald_results = res,
        shrunken_results = res_shrunken,
        result_table = result_table,
        significant_genes = significant_genes,
        large_effect_genes = large_effect_genes,
        upregulated_genes = upregulated_genes,
        downregulated_genes = downregulated_genes
    )

    summary_list[[comparison]] <- comparison_summary

    filtering_list[[comparison]] <- filtering_summary
}


# 6. Combine comparison summaries ----------------------------

de_summary <- do.call(
    rbind,
    summary_list
)

filtering_summary <- do.call(
    rbind,
    filtering_list
)

rownames(de_summary) <- NULL
rownames(filtering_summary) <- NULL

cat("\n========================================\n")
cat("FINAL DIFFERENTIAL EXPRESSION SUMMARY\n")
cat("========================================\n")

print(de_summary)

cat("\nIndependent filtering summary:\n")
print(filtering_summary)


# 7. Export global results -----------------------------------

write.table(
    de_summary,
    file = file.path(
        output_dir,
        "de_summary.tsv"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    filtering_summary,
    file = file.path(
        output_dir,
        "independent_filtering_summary.tsv"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

saveRDS(
    list(
        comparisons = all_results,
        summary = de_summary,
        independent_filtering = filtering_summary,
        parameters = list(
            alpha = alpha,
            lfc_threshold = lfc_threshold,
            p_adjust_method = "BH",
            test = "Wald",
            null_lfc = 0,
            shrinkage_method = "apeglm",
            ape_method = "nbinomCR",
            independent_filtering = TRUE,
            cooks_cutoff = TRUE,
            seed = 42
        )
    ),
    file.path(
        output_dir,
        "de_results.rds"
    )
)


# 8. Record session information ------------------------------

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "session_info.txt")
)

cat("\nDifferential expression analysis completed successfully.\n")