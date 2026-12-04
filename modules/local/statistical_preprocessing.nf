process STATISTICAL_PREPROCESSING {

    tag "preprocessing"

    cpus 2
    memory '4 GB'

    publishDir "${params.outdir}/statistics",
        mode: 'copy'

    input:
    path counts
    path metadata
    path annotation
    path r_scripts

    output:
    path "import", emit: imported
    path "descriptive", emit: descriptive
    path "filtering", emit: filtering
    path "normalization", emit: normalization
    path "transformation", emit: transformation

    script:
    """
    mkdir -p results/quantification/featurecounts
    mkdir -p assets
    mkdir -p data/RNA-Seq_Sample_Files

    cp "${counts}" results/quantification/featurecounts/gene_counts.txt
    cp "${metadata}" assets/samplesheet.csv
    cp "${annotation}" data/RNA-Seq_Sample_Files/

    Rscript --vanilla 13_import_data.R
    Rscript --vanilla 14_descriptive_analysis.R
    Rscript --vanilla 15_filtering.R
    Rscript --vanilla 16_normalization.R
    Rscript --vanilla 17_transformation.R

    test -s results/statistics/import/raw_data.rds
    test -s results/statistics/filtering/filtered_data.rds
    test -s results/statistics/normalization/normalized_dds.rds
    test -s results/statistics/transformation/vst_data.rds

    mv results/statistics/import .
    mv results/statistics/descriptive .
    mv results/statistics/filtering .
    mv results/statistics/normalization .
    mv results/statistics/transformation .
    """
}