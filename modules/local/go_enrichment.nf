process GO_ENRICHMENT {

    tag "go_ora"

    cpus 2
    memory '4 GB'

    publishDir "${params.outdir}/statistics",
        mode: 'copy'

    input:
    path de
    path r_script

    output:
    path "functional_enrichment", emit: enrichment

    script:
    """
    mkdir -p results/statistics/differential_expression

    cp "${de}/de_results.rds" \
        results/statistics/differential_expression/

    Rscript --vanilla "${r_script}"

    test -s results/statistics/functional_enrichment/enrichment_results.rds

    mv results/statistics/functional_enrichment .
    """
}