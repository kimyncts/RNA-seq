# ============================================================
# RNA-seq analysis
# Phase 5.5 - Data import and validation
# ============================================================

# 1. Input files ---------------------------------------------

counts_file <- "results/quantification/featurecounts/gene_counts.txt"

metadata_file <- "assets/samplesheet.csv"

annotation_file <- paste0(
    "data/RNA-Seq_Sample_Files/",
    "Saccharomyces_cerevisiae.R64-1-1.59.ann.txt"
)

# 2. Import featureCounts output -----------------------------

raw_counts <- read.delim(
    counts_file,
    header = TRUE,
    sep = "\t",
    skip = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

# Inspect imported data

cat("Raw data dimensions:\n")
print(dim(raw_counts))

cat("\nColumn names:\n")
print(colnames(raw_counts))

cat("\nFirst rows:\n")
print(head(raw_counts[, 1:9]))

# 3. Extract count matrix ------------------------------------

count_matrix <- as.matrix(raw_counts[, -(1:6)])

rownames(count_matrix) <- raw_counts$Geneid

# Extract sample identifiers from BAM filenames

colnames(count_matrix) <- sub(
    "_Aligned.sortedByCoord.out.bam$",
    "",
    basename(colnames(count_matrix)),
    fixed = FALSE
)

# Inspect count matrix

cat("\nCount matrix dimensions:\n")
print(dim(count_matrix))

cat("\nSample identifiers:\n")
print(colnames(count_matrix))

cat("\nCount matrix preview:\n")
print(head(count_matrix))

# 4. Validate count matrix -----------------------------------

stopifnot(
    nrow(count_matrix) == 7127,
    ncol(count_matrix) == 9,
    !anyNA(count_matrix),
    is.numeric(count_matrix),
    all(is.finite(count_matrix)),
    all(count_matrix >= 0),
    all(count_matrix == floor(count_matrix)),
    !anyDuplicated(rownames(count_matrix)),
    !anyDuplicated(colnames(count_matrix)),
    all(nzchar(rownames(count_matrix))),
    all(nzchar(colnames(count_matrix)))
)

cat("\nCount matrix validation: PASS\n")

cat("\nTotal counts per sample:\n")
print(colSums(count_matrix))


# 5. Import sample metadata ----------------------------------

sample_metadata <- read.csv(
    metadata_file,
    header = TRUE,
    stringsAsFactors = FALSE
)

# Validate sample identifiers

stopifnot(
    !anyNA(sample_metadata$sample),
    !anyDuplicated(sample_metadata$sample),
    setequal(
        sample_metadata$sample,
        colnames(count_matrix)
    )
)

# Set sample identifiers as row names

rownames(sample_metadata) <- sample_metadata$sample

# Retain biological variables

sample_metadata <- sample_metadata[, c(
    "condition",
    "pH",
    "CO2_percent"
)]

# Match metadata order to count matrix columns

sample_metadata <- sample_metadata[
    colnames(count_matrix),
    ,
    drop = FALSE
]

cat("\nSample metadata:\n")
print(sample_metadata)

# 6. Define experimental conditions --------------------------

sample_metadata$condition <- factor(
    sample_metadata$condition,
    levels = c("control", "high_co2", "low_ph")
)

cat("\nExperimental conditions:\n")
print(table(sample_metadata$condition))

cat("\nFactor levels:\n")
print(levels(sample_metadata$condition))

# 7. Validate sample metadata --------------------------------

stopifnot(
    nrow(sample_metadata) == ncol(count_matrix),
    identical(
        rownames(sample_metadata),
        colnames(count_matrix)
    ),
    !anyNA(sample_metadata),
    all(table(sample_metadata$condition) == 3)
)

cat("\nSample metadata validation: PASS\n")

# 8. Import gene annotation ----------------------------------

gene_annotation <- read.delim(
    annotation_file,
    header = TRUE,
    sep = "\t",
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
)

# Validate original column names

stopifnot(
    identical(
        colnames(gene_annotation),
        c(
            "Gene stable ID",
            "Gene type",
            "Gene name",
            "Gene description"
        )
    )
)

# Standardize column names

colnames(gene_annotation) <- c(
    "gene_id",
    "gene_type",
    "gene_name",
    "gene_description"
)

cat("\nGene annotation dimensions:\n")
print(dim(gene_annotation))

cat("\nGene annotation preview:\n")
print(head(gene_annotation[, 1:3]))

# 9. Validate gene identifiers --------------------------------

stopifnot(
    !anyNA(gene_annotation$gene_id),
    all(nzchar(gene_annotation$gene_id)),
    !anyDuplicated(gene_annotation$gene_id),
    setequal(
        gene_annotation$gene_id,
        rownames(count_matrix)
    )
)

# Set gene identifiers as row names

rownames(gene_annotation) <- gene_annotation$gene_id

# Match annotation order to count matrix rows

gene_annotation <- gene_annotation[
    rownames(count_matrix),
    ,
    drop = FALSE
]

# Validate final correspondence

stopifnot(
    nrow(gene_annotation) == nrow(count_matrix),
    identical(
        rownames(gene_annotation),
        rownames(count_matrix)
    )
)

cat("\nGene annotation validation: PASS\n")

cat("\nReordered gene annotation:\n")
print(head(gene_annotation[, 1:3]))


# 10. Inspect gene annotation --------------------------------

cat("\nGene type distribution:\n")
print(
    sort(
        table(gene_annotation$gene_type),
        decreasing = TRUE
    )
)

cat("\nMissing gene names:\n")
print(
    sum(
        is.na(gene_annotation$gene_name) |
        gene_annotation$gene_name == ""
    )
)

cat("\nMissing gene descriptions:\n")
print(
    sum(
        is.na(gene_annotation$gene_description) |
        gene_annotation$gene_description == ""
    )
)


# 11. Save validated data -------------------------------------

output_dir <- "results/statistics/import"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

saveRDS(
    list(
        count_matrix = count_matrix,
        sample_metadata = sample_metadata,
        gene_annotation = gene_annotation
    ),
    file.path(output_dir, "raw_data.rds")
)

cat("\nValidated data saved successfully.\n")