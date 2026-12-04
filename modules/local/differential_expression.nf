process DIFFERENTIAL_EXPRESSION {

    tag "differential_expression"

    cpus 2
    memory '4 GB'

    publishDir "${params.outdir}/statistics",
        mode: 'copy'

    input:
    path normalization
    path transformation
    path r_scripts

    output:
    path "model", emit: model
    path "model_diagnostics", emit: diagnostics
    path "differential_expression", emit: de
    path "de_visualization", emit: visualization
    path "de_comparison", emit: comparison

    script:
    """
    mkdir -p results/statistics/normalization
    mkdir -p results/statistics/transformation

    cp "${normalization}/normalized_dds.rds" \
        results/statistics/normalization/

    cp "${transformation}/vst_data.rds" \
        results/statistics/transformation/

    Rscript --vanilla 20_deseq2_model.R
    Rscript --vanilla 21_model_diagnostics.R
    Rscript --vanilla 22_differential_expression.R
    Rscript --vanilla 23_de_visualization.R
    Rscript --vanilla 24_de_comparison.R

    test -s results/statistics/model/fitted_dds.rds
    test -s results/statistics/differential_expression/de_results.rds

    mv results/statistics/model .
    mv results/statistics/model_diagnostics .
    mv results/statistics/differential_expression .
    mv results/statistics/de_visualization .
    mv results/statistics/de_comparison .
    """
}