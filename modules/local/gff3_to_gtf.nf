process GFF3_TO_GTF {

    tag "annotation"

    cpus 1
    memory '1 GB'

    input:
    path annotation
    path converter

    output:
    path "*.custom.gtf", emit: gtf
    path "conversion.log", emit: log

    script:
    """
    python "${converter}" \\
        --input "${annotation}" \\
        --output "${annotation.baseName}.custom.gtf" \\
        2>&1 | tee conversion.log
    """
}