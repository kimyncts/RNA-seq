process EXPLORATORY_ANALYSIS {

    tag "exploratory_analysis"

    cpus 2
    memory '2 GB'

    publishDir "${params.outdir}/statistics",
        mode: 'copy'

    input:
    path transformation
    path r_scripts

    output:
    path "pca", emit: pca
    path "sample_distances", emit: distances

    script:
    """
    mkdir -p results/statistics/transformation

    cp "${transformation}/vst_data.rds" \
        results/statistics/transformation/

    Rscript --vanilla 18_pca.R
    Rscript --vanilla 19_sample_distances.R

    mv results/statistics/pca .
    mv results/statistics/sample_distances .
    """
}