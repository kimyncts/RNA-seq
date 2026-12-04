#!/usr/bin/env Rscript

library(DESeq2)

# 1. Load normalized data -------------------------------------

input_file <- "results/statistics/normalization/normalized_dds.rds"

output_dir <- "results/statistics/model"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

dds <- readRDS(input_file)

cat("DESeq2 version:\n")
print(packageVersion("DESeq2"))

cat("\nInput object:\n")
print(dds)

cat("\nInput dimensions:\n")
print(dim(dds))


# 2. Validate input data --------------------------------------

raw_counts <- counts(dds, normalized = FALSE)

initial_size_factors <- sizeFactors(dds)

stopifnot(
    inherits(dds, "DESeqDataSet"),
    identical(dim(dds), c(5411L, 9L)),
    !anyNA(raw_counts),
    all(is.finite(raw_counts)),
    all(raw_counts >= 0),
    all(raw_counts == floor(raw_counts)),
    !anyDuplicated(rownames(dds)),
    !anyDuplicated(colnames(dds)),
    identical(
        colnames(dds),
        rownames(colData(dds))
    ),
    length(initial_size_factors) == ncol(dds),
    all(is.finite(initial_size_factors)),
    all(initial_size_factors > 0),
    identical(
        names(initial_size_factors),
        colnames(dds)
    )
)

cat("\nInput validation: PASS\n")

# 3. Validate experimental design -----------------------------

stopifnot(
    identical(
        levels(dds$condition),
        c("control", "high_co2", "low_ph")
    ),
    all(table(dds$condition) == 3),
    identical(design(dds), ~ condition)
)

design_matrix <- model.matrix(
    design(dds),
    data = as.data.frame(colData(dds))
)

model_rank <- qr(design_matrix)$rank

residual_df <- nrow(design_matrix) - model_rank

stopifnot(
    model_rank == ncol(design_matrix),
    residual_df > 0
)

cat("\nExperimental design:\n")
print(design(dds))

cat("\nSamples per condition:\n")
print(table(dds$condition))

cat("\nDesign matrix:\n")
print(design_matrix)

cat("\nModel rank:\n")
print(model_rank)

cat("\nResidual degrees of freedom:\n")
print(residual_df)

cat("\nExperimental design validation: PASS\n")

# 4. Fit negative binomial GLM --------------------------------

cat("\nFitting DESeq2 model...\n")

start_time <- Sys.time()

dds <- DESeq(
    dds,
    test = "Wald",
    fitType = "parametric",
    betaPrior = FALSE,
    minReplicatesForReplace = 7,
    parallel = FALSE
)

end_time <- Sys.time()

elapsed_seconds <- as.numeric(
    difftime(
        end_time,
        start_time,
        units = "secs"
    )
)

actual_fit_type <- attr(
    dispersionFunction(dds),
    "fitType"
)

cat("\nModel fitting completed.\n")

cat("\nExecution time (seconds):\n")
print(elapsed_seconds)

cat("\nActual dispersion fit type:\n")
print(actual_fit_type)

cat("\nEstimated coefficients:\n")
print(resultsNames(dds))

# 5. Validate fitted model ------------------------------------

estimated_dispersions <- dispersions(dds)

model_coefficients <- coef(dds)

expected_coefficients <- c(
    "Intercept",
    "condition_high_co2_vs_control",
    "condition_low_ph_vs_control"
)

stopifnot(
    identical(dim(dds), c(5411L, 9L)),
    identical(counts(dds), raw_counts),
    identical(
        sizeFactors(dds),
        initial_size_factors
    ),
    identical(
        resultsNames(dds),
        expected_coefficients
    ),
    length(estimated_dispersions) == nrow(dds),
    all(is.finite(estimated_dispersions)),
    all(estimated_dispersions > 0),
    identical(
        dim(model_coefficients),
        c(5411L, 3L)
    ),
    identical(
        rownames(model_coefficients),
        rownames(dds)
    )
)

cat("\nDispersion distribution:\n")
print(summary(estimated_dispersions))

cat("\nCoefficient dimensions:\n")
print(dim(model_coefficients))

cat("\nCoefficient summary:\n")
print(summary(model_coefficients))

cat("\nModel convergence:\n")
print(
    table(
        mcols(dds)$betaConv,
        useNA = "ifany"
    )
)

cat("\nAvailable model metadata:\n")
print(names(mcols(dds)))

cat("\nAvailable assays:\n")
print(assayNames(dds))

cat("\nFitted model validation: PASS\n")


# 6. Export fitted model --------------------------------------

saveRDS(
    dds,
    file.path(output_dir, "fitted_dds.rds")
)

write.table(
    design_matrix,
    file.path(output_dir, "design_matrix.tsv"),
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

model_summary <- data.frame(
    parameter = c(
        "DESeq2_version",
        "n_genes",
        "n_samples",
        "design",
        "reference_condition",
        "test",
        "requested_fit_type",
        "actual_fit_type",
        "beta_prior",
        "min_replicates_for_replace",
        "model_rank",
        "residual_df",
        "converged_genes",
        "execution_time_seconds"
    ),
    value = c(
        as.character(packageVersion("DESeq2")),
        nrow(dds),
        ncol(dds),
        deparse(design(dds)),
        levels(dds$condition)[1],
        "Wald",
        "parametric",
        actual_fit_type,
        FALSE,
        7,
        model_rank,
        residual_df,
        sum(mcols(dds)$betaConv, na.rm = TRUE),
        elapsed_seconds
    )
)

write.table(
    model_summary,
    file.path(output_dir, "model_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "session_info.txt")
)

cat("\nDESeq2 model fitting completed successfully.\n")
