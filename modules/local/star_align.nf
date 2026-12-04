process STAR_ALIGN {

    tag "${sample}"

    cpus 4
    memory '6 GB'

    publishDir { "${params.outdir}/alignment/star/${sample}" },
        mode: 'copy'

    input:
    tuple val(sample), path(read1), path(read2)
    path index

    output:
    tuple val(sample),
        path("${sample}_Aligned.sortedByCoord.out.bam"),
        emit: bam

    tuple val(sample),
        path("${sample}_Log.final.out"),
        emit: final_log

    path "${sample}_Log.out", emit: log
    path "${sample}_Log.progress.out", emit: progress
    path "${sample}_SJ.out.tab", emit: junctions
    path "versions.yml", emit: versions

    script:
    """
    for FILE in Genome SA SAindex
    do
        test -s "${index}/\$FILE"
    done

    STAR \\
        --runMode alignReads \\
        --runThreadN ${task.cpus} \\
        --genomeDir "${index}" \\
        --readFilesIn "${read1}" "${read2}" \\
        --twopassMode None \\
        --outFilterMultimapNmax 10 \\
        --outFilterMismatchNmax 10 \\
        --outFilterMismatchNoverLmax 0.3 \\
        --outFilterMismatchNoverReadLmax 1.0 \\
        --alignEndsType Local \\
        --outSAMtype BAM SortedByCoordinate \\
        --outSAMattributes NH HI AS nM NM MD \\
        --outFileNamePrefix "${sample}_"

    test -s "${sample}_Aligned.sortedByCoord.out.bam"
    test -s "${sample}_Log.final.out"

    samtools quickcheck -v \\
        "${sample}_Aligned.sortedByCoord.out.bam"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$(STAR --version)
        samtools: \$(samtools --version | sed -n '1p')
    END_VERSIONS
    """
}