process GO_VISUALIZATION {

    tag "go_visualization"

    cpus 1
    memory '2 GB'

    publishDir "${params.outdir}/statistics",
        mode: 'copy'

    input:
    path enrichment
    path r_script

    output:
    path "enrichment_visualization", emit: visualization

    script:
    """
    mkdir -p results/statistics/functional_enrichment

    cp "${enrichment}/enrichment_results.rds" \
        results/statistics/functional_enrichment/

    Rscript --vanilla "${r_script}"

    mv results/statistics/enrichment_visualization .
    """
}