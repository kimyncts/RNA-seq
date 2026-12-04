process STAR_INDEX {

    tag "reference"

    cpus 4
    memory '8 GB'

    publishDir "${params.outdir}/reference",
        mode: 'copy'

    input:
    path genome
    path gtf

    output:
    path "star_index_gtf", emit: index
    path "versions.yml", emit: versions

    script:
    """
    mkdir -p star_index_gtf

    STAR \\
        --runMode genomeGenerate \\
        --runThreadN ${task.cpus} \\
        --genomeDir star_index_gtf \\
        --genomeFastaFiles "${genome}" \\
        --sjdbGTFfile "${gtf}" \\
        --sjdbGTFfeatureExon exon \\
        --sjdbGTFtagExonParentTranscript transcript_id \\
        --sjdbGTFtagExonParentGene gene_id \\
        --genomeSAindexNbases 10 \\
        --genomeChrBinNbits 18 \\
        --sjdbOverhang 149 \\
        --limitGenomeGenerateRAM 8000000000 \\
        --outFileNamePrefix star_index_gtf/

    test -s star_index_gtf/Genome
    test -s star_index_gtf/SA
    test -s star_index_gtf/SAindex

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$(STAR --version)
    END_VERSIONS
    """
}