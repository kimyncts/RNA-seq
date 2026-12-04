process DECOMPRESS_REFERENCE {

    tag "reference"

    cpus 1
    memory '1 GB'

    input:
    path genome
    path annotation

    output:
    path "*.fa", emit: genome
    path "*.gff3", emit: annotation

    script:
    """
    gzip -dc "${genome}" > "${genome.baseName}"
    gzip -dc "${annotation}" > "${annotation.baseName}"

    test -s "${genome.baseName}"
    test -s "${annotation.baseName}"
    """
}