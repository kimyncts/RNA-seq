include { FASTQC } from './modules/local/fastqc'
include { MULTIQC_RAW } from './modules/local/multiqc'

include { DECOMPRESS_REFERENCE } from './modules/local/decompress_reference'
include { GFF3_TO_GTF } from './modules/local/gff3_to_gtf'
include { VALIDATE_GTF } from './modules/local/validate_gtf'
include { STAR_INDEX } from './modules/local/star_index'

include { DECOMPRESS_READS } from './modules/local/decompress_reads'
include { STAR_ALIGN } from './modules/local/star_align'
include { SAMTOOLS_QC } from './modules/local/samtools_qc'
include { MULTIQC_ALIGNMENT } from './modules/local/multiqc_alignment'

include { FEATURECOUNTS } from './modules/local/featurecounts'

include { STATISTICAL_PREPROCESSING } from './modules/local/statistical_preprocessing'
include { EXPLORATORY_ANALYSIS } from './modules/local/exploratory_analysis'
include { DIFFERENTIAL_EXPRESSION } from './modules/local/differential_expression'
include { GO_ENRICHMENT } from './modules/local/go_enrichment'
include { GO_VISUALIZATION } from './modules/local/go_visualization'

workflow {

    // 1. Read sample metadata

    samples_ch = channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            tuple(
                row.sample,
                file(
                    "${params.reads_dir}/${row.fastq_1}",
                    checkIfExists: true
                ),
                file(
                    "${params.reads_dir}/${row.fastq_2}",
                    checkIfExists: true
                )
            )
        }

    // 2. Raw read quality control

    FASTQC(samples_ch)

    reports_ch = FASTQC.out.zip
        .map { _sample, reports -> reports }
        .flatten()
        .collect()

    MULTIQC_RAW(reports_ch)

    // 3. Reference input files

    genome = file(
        params.genome,
        checkIfExists: true
    )

    annotation = file(
        params.annotation,
        checkIfExists: true
    )

    converter = file(
        "${projectDir}/scripts/05_gff3_to_gtf.py",
        checkIfExists: true
    )

    validator = file(
        "${projectDir}/scripts/06_validate_gtf.py",
        checkIfExists: true
    )

    // 4. Reference decompression

    DECOMPRESS_REFERENCE(
        genome,
        annotation
    )

    // 5. GFF3 to GTF conversion

    GFF3_TO_GTF(
        DECOMPRESS_REFERENCE.out.annotation,
        converter
    )

    // 6. Annotation validation

    VALIDATE_GTF(
        DECOMPRESS_REFERENCE.out.annotation,
        GFF3_TO_GTF.out.gtf,
        validator
    )

    // 7. STAR genome indexing

    STAR_INDEX(
        DECOMPRESS_REFERENCE.out.genome,
        VALIDATE_GTF.out.gtf
    )

    // 8. Read decompression

    DECOMPRESS_READS(samples_ch)

    // 9. Paired-end alignment

    STAR_ALIGN(
        DECOMPRESS_READS.out.reads,
        STAR_INDEX.out.index
    )

    // 10. Alignment quality control

    SAMTOOLS_QC(STAR_ALIGN.out.bam)

    // 11. Collect alignment reports

    star_logs_ch = STAR_ALIGN.out.final_log
        .map { _sample, report -> report }
        .collect()

    flagstat_ch = SAMTOOLS_QC.out.flagstat
        .map { _sample, report -> report }
        .collect()

    stats_ch = SAMTOOLS_QC.out.stats
        .map { _sample, report -> report }
        .collect()

    idxstats_ch = SAMTOOLS_QC.out.idxstats
        .map { _sample, report -> report }
        .collect()

    // 12. Aggregate alignment quality reports

    MULTIQC_ALIGNMENT(
        star_logs_ch,
        flagstat_ch,
        stats_ch,
        idxstats_ch
    )

    // 13. Collect and sort BAM files

    bams_ch = STAR_ALIGN.out.bam
        .map { _sample, bam -> bam }
        .collect(sort: { bam -> bam.name })

    // 14. Gene expression quantification

    FEATURECOUNTS(
        bams_ch,
        VALIDATE_GTF.out.gtf
    )

    // 15. Statistical input files

    metadata = file(
        params.input,
        checkIfExists: true
    )

    gene_annotation = file(
        params.gene_annotation,
        checkIfExists: true
    )

    preprocessing_scripts = [
        '13_import_data.R',
        '14_descriptive_analysis.R',
        '15_filtering.R',
        '16_normalization.R',
        '17_transformation.R'
    ].collect { name ->
        file(
            "${projectDir}/scripts/${name}",
            checkIfExists: true
        )
    }

    exploratory_scripts = [
        '18_pca.R',
        '19_sample_distances.R'
    ].collect { name ->
        file(
            "${projectDir}/scripts/${name}",
            checkIfExists: true
        )
    }

    de_scripts = [
        '20_deseq2_model.R',
        '21_model_diagnostics.R',
        '22_differential_expression.R',
        '23_de_visualization.R',
        '24_de_comparison.R'
    ].collect { name ->
        file(
            "${projectDir}/scripts/${name}",
            checkIfExists: true
        )
    }

    enrichment_script = file(
        "${projectDir}/scripts/25_functional_enrichment.R",
        checkIfExists: true
    )

    visualization_script = file(
        "${projectDir}/scripts/26_enrichment_visualization.R",
        checkIfExists: true
    )

    // 16. Statistical preprocessing

    STATISTICAL_PREPROCESSING(
        FEATURECOUNTS.out.counts,
        metadata,
        gene_annotation,
        preprocessing_scripts
    )

    // 17. Exploratory analysis

    EXPLORATORY_ANALYSIS(
        STATISTICAL_PREPROCESSING.out.transformation,
        exploratory_scripts
    )

    // 18. Differential expression

    DIFFERENTIAL_EXPRESSION(
        STATISTICAL_PREPROCESSING.out.normalization,
        STATISTICAL_PREPROCESSING.out.transformation,
        de_scripts
    )

    // 19. Functional enrichment

    GO_ENRICHMENT(
        DIFFERENTIAL_EXPRESSION.out.de,
        enrichment_script
    )

    // 20. Functional enrichment visualization

    GO_VISUALIZATION(
        GO_ENRICHMENT.out.enrichment,
        visualization_script
    )
}