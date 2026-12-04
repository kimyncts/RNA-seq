process SAMTOOLS_QC {

    tag "${sample}"

    cpus 4
    memory '2 GB'

    publishDir { "${params.outdir}/qc/alignment/samtools/${sample}" },
        mode: 'copy',
        pattern: '*.txt'

    publishDir { "${params.outdir}/alignment/star/${sample}" },
        mode: 'copy',
        pattern: '*.bai'

    input:
    tuple val(sample), path(bam)

    output:
    tuple val(sample),
        path("${bam}.bai"),
        emit: bai

    tuple val(sample),
        path("${sample}_quickcheck.txt"),
        emit: quickcheck

    tuple val(sample),
        path("${sample}_flagstat.txt"),
        emit: flagstat

    tuple val(sample),
        path("${sample}_stats.txt"),
        emit: stats

    tuple val(sample),
        path("${sample}_idxstats.txt"),
        emit: idxstats

    path "versions.yml", emit: versions

    script:
    """
    samtools quickcheck -v "${bam}"

    echo "PASS: ${bam}" > "${sample}_quickcheck.txt"

    samtools index -@ ${task.cpus - 1} "${bam}"

    samtools flagstat -@ ${task.cpus - 1} "${bam}" \\
        > "${sample}_flagstat.txt"

    samtools stats -@ ${task.cpus - 1} "${bam}" \\
        > "${sample}_stats.txt"

    samtools idxstats "${bam}" \\
        > "${sample}_idxstats.txt"

    for FILE in \\
        "${bam}.bai" \\
        "${sample}_quickcheck.txt" \\
        "${sample}_flagstat.txt" \\
        "${sample}_stats.txt" \\
        "${sample}_idxstats.txt"
    do
        test -s "\$FILE"
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | sed -n '1p')
    END_VERSIONS
    """
}