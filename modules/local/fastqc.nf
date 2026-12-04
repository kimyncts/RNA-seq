process FASTQC {

    tag "${sample}"

    cpus 2
    memory '1 GB'

    publishDir "${params.outdir}/qc/raw/fastqc",
        mode: 'copy',
        pattern: '*_fastqc.{html,zip}'

    input:
    tuple val(sample), path(read1), path(read2)

    output:
    tuple val(sample), path("*_fastqc.html", arity: '2'), emit: html
    tuple val(sample), path("*_fastqc.zip", arity: '2'), emit: zip
    path "versions.yml", emit: versions

    script:
    """
    fastqc \\
        --threads ${task.cpus} \\
        --noextract \\
        --outdir . \\
        "${read1}" "${read2}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastqc: \$(fastqc --version | sed 's/FastQC v//')
    END_VERSIONS
    """
}