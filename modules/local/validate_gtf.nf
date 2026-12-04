process VALIDATE_GTF {

    tag "annotation"

    cpus 1
    memory '1 GB'

    publishDir "${params.outdir}/reference",
        mode: 'copy'

    input:
    path annotation
    path gtf
    path validator

    output:
    path "*.custom.gtf", includeInputs: true, emit: gtf
    path "gtf_validation.txt", emit: report

    script:
    """
    python "${validator}" \\
        --gff3 "${annotation}" \\
        --gtf "${gtf}" \\
        | tee gtf_validation.txt

    grep -q "^VALIDATION PASSED" gtf_validation.txt
    """
}