process MULTIQC_RAW {

    tag "raw_reads"

    cpus 1
    memory '2 GB'

    publishDir "${params.outdir}/qc/raw/multiqc",
        mode: 'copy'

    input:
    path reports

    output:
    path "multiqc_report.html", emit: html
    path "multiqc_report_data", emit: data
    path "versions.yml", emit: versions

    script:
    """
    multiqc . \\
        --module fastqc \\
        --require-logs \\
        --outdir . \\
        --filename multiqc_report.html \\
        --title "Raw RNA-seq Reads - Quality Control" \\
        --data-dir \\
        --no-ai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$(multiqc --version | sed 's/multiqc, version //')
    END_VERSIONS
    """
}