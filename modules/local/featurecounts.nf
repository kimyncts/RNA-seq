process FEATURECOUNTS {

    tag "gene_quantification"

    cpus 4
    memory '4 GB'

    publishDir "${params.outdir}/quantification/featurecounts",
        mode: 'copy'

    input:
    path bams
    path annotation

    output:
    path "gene_counts.txt", emit: counts
    path "gene_counts.txt.summary", emit: summary
    path "featurecounts.log", emit: log
    path "versions.yml", emit: versions

    script:

    def bam_args = bams.collect { bam ->
        "\"${bam}\""
    }.join(' ')

    """
    test -s "${annotation}"

    featureCounts \\
        -T ${task.cpus} \\
        -F GTF \\
        -t exon \\
        -g gene_id \\
        -p \\
        --countReadPairs \\
        -B \\
        -s 2 \\
        -a "${annotation}" \\
        -o gene_counts.txt \\
        ${bam_args} \\
        2> featurecounts.log

    test -s gene_counts.txt
    test -s gene_counts.txt.summary

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        subread: \$(featureCounts -v 2>&1 | grep featureCounts)
    END_VERSIONS
    """
}