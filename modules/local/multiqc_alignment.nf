process MULTIQC_ALIGNMENT {

    tag "alignment"

    cpus 1
    memory '2 GB'

    publishDir "${params.outdir}/qc/alignment/multiqc",
        mode: 'copy'

    input:
    path star_logs
    path flagstat_reports
    path stats_reports
    path idxstats_reports

    output:
    path "multiqc_alignment_report.html", emit: html
    path "multiqc_alignment_report_data", emit: data
    path "versions.yml", emit: versions

    script:
    """
    multiqc . \\
        --module star \\
        --module samtools \\
        --require-logs \\
        --outdir . \\
        --filename multiqc_alignment_report.html \\
        --title "RNA-seq Alignment - Quality Control" \\
        --data-dir \\
        --no-ai

    test -s multiqc_alignment_report.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$(multiqc --version)
    END_VERSIONS
    """
}