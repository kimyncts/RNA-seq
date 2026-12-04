process DECOMPRESS_READS {

    tag "${sample}"

    cpus 1
    memory '1 GB'

    input:
    tuple val(sample), path(read1), path(read2)

    output:
    tuple val(sample),
        path("${read1.baseName}"),
        path("${read2.baseName}"),
        emit: reads

    script:
    """
    gzip -dc "${read1}" > "${read1.baseName}"
    gzip -dc "${read2}" > "${read2.baseName}"

    test -s "${read1.baseName}"
    test -s "${read2.baseName}"
    """
}