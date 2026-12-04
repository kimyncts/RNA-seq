# Scientific Methodology

## 1. Study objectives and experimental design

### 1.1. Biological question

This project investigates the transcriptional response of *Saccharomyces cerevisiae* to elevated carbon dioxide concentrations and extracellular acidification.

The objectives are to:

- Identify differentially expressed genes associated with each environmental stress.
- Characterize shared and distinct transcriptional responses.
- Identify enriched biological processes, molecular functions and cellular components.
- Assess the qualitative consistency of the results with the original biological study.

### 1.2. Data source

The dataset was obtained from the [BioinfoGP RNA-seq sample repository](https://bioinfogp.cnb.csic.es/files/samples/rnaseq/) and originates from the study published by Hakkaart et al. (2020) [1].

The dataset contains nine biological samples, each represented by one million paired-end sequencing fragments.

| Condition | Sample accession | pH | CO₂ |
|---|---|---:|---:|
| Control | SRR9336468–SRR9336470 | 5 | 0.04% |
| High CO₂ | SRR9336471–SRR9336473 | 5 | 50% |
| Low pH | SRR9336474–SRR9336476 | 3 | 0.04% |

The experimental design includes three biological replicates per condition.

The combined high-CO₂ and low-pH condition from the original study is not represented in the selected dataset. Consequently, interactions between the two environmental stresses cannot be estimated.

### 1.3. Reference genome

The reference genome and annotation distributed with the dataset were retained throughout the analysis.

- Reference organism: *Saccharomyces cerevisiae* S288C.
- Genome assembly: R64-1-1.
- Assembly accession: GCA_000146045.2.
- Annotation release: Ensembl Fungi 59.
- Reference sequences: 17.
- Total genome length: 12,157,105 bp.
- Annotated genes: 7,127.

The experimental strain, CEN.PK113-7D, differs from the reference strain. This difference represents a potential source of alignment and quantification bias.

## 2. Raw data quality control

### 2.1. Data integrity

Before processing, sequencing files were evaluated for:

- Gzip archive integrity.
- FASTQ structural validity.
- Consistency between sequence and quality score lengths.
- Read length distributions.
- Read counts.
- Synchronization of paired-end read identifiers.

All 18 FASTQ files passed the structural checks, containing one million reads of 150 bp per file.

Reference sequence identifiers and lengths were compared between the FASTA and GFF3 files. Gene identifiers were also compared between the GFF3 annotation and the accompanying gene annotation table.

### 2.2. Sequencing quality assessment

**Tools:** FastQC 0.12.1 and MultiQC 1.35.

FastQC was applied independently to each sequencing file. MultiQC was used to aggregate the 18 reports and facilitate comparisons across samples and experimental conditions.

The assessment included per-base sequencing quality, sequence quality distributions, nucleotide composition, GC content, ambiguous bases, duplication levels, overrepresented sequences and adapter content.

This approach follows the general principles of standardized RNA-seq quality assessment described by Overbey et al. (2021) [2].

### 2.3. Read preprocessing strategy

Systematic adapter trimming and quality trimming were not performed.

This decision was based on the observed sequencing quality and adapter content, rather than an assumption that trimming is universally unnecessary.

All sequencing files passed the FastQC adapter content and per-base sequencing quality modules. Sequence composition and duplication warnings were investigated but did not justify automatic read removal.

RNA-seq duplication can reflect genuine transcript abundance, making systematic deduplication inappropriate without additional molecular information.

Liao and Shi (2020) demonstrated that read trimming is not necessarily required for accurate gene-level RNA-seq quantification [3].

The selected strategy preserves the original sequencing reads and avoids unnecessary preprocessing.

## 3. Reference annotation preparation

### 3.1. GFF3-to-GTF conversion

The original GFF3 annotation represents relationships between genes, transcripts and exons through hierarchical identifiers.

Initial STAR indexing revealed that exon-to-gene relationships were not correctly reconstructed using the original annotation directly.

A custom Python converter was therefore implemented to generate a GTF representation containing explicit `gene_id` and `transcript_id` attributes.

The conversion preserves genomic coordinates, strand information, gene identifiers, transcript identifiers and supported genomic features.

An initial conversion using GffRead was evaluated but not retained because it omitted 91 transposable-element-associated exons and other annotation features.

### 3.2. Independent annotation validation

A separate validation script compared the converted GTF with the original GFF3 annotation.

| Validation metric | Result |
|---|---:|
| Expected normalized annotation records | 28,678 |
| Observed normalized annotation records | 28,678 |
| Missing records | 0 |
| Unexpected records | 0 |
| Gene identifiers | 7,127 |
| Exons | 7,507 |

All expected normalized structural annotation records were preserved.

This validation establishes structural consistency for the supported annotation features. It does not constitute an exhaustive validation of every descriptive metadata attribute.

## 4. Genome alignment

### 4.1. Aligner selection

**Tool:** STAR 2.7.11b.

STAR was selected because it supports splice-aware alignment of RNA-seq reads and produces alignment files and quality metrics suitable for downstream gene-level quantification.

Alternative strategies, including HISAT2 and transcriptome-based quantification, were considered.

Genome-based alignment was retained to support alignment inspection, splice-junction assessment and explicit gene-level fragment counting.

STAR was also used in the original biological study [1] and is included in standardized RNA-seq processing workflows [2].

### 4.2. Genome indexing

The STAR genome index was generated using the validated GTF annotation.

| Parameter | Value |
|---|---:|
| `genomeSAindexNbases` | 10 |
| `sjdbOverhang` | 149 |
| `genomeChrBinNbits` | 18 |
| `runThreadN` | 4 |
| `limitGenomeGenerateRAM` | 8000000000 |

The splice-junction database overhang was set to the read length minus one.

The genome index parameters were adapted to the relatively small yeast reference genome.

The final index contained 7,127 genes, 7,507 exons and 364 annotated splice junctions.

### 4.3. Alignment strategy

A one-pass alignment strategy was selected.

The relatively small yeast genome, limited number of annotated splice junctions, reduced sequencing depth and gene-level analysis objectives did not provide sufficient justification for additional two-pass splice-junction discovery.

| Parameter | Value |
|---|---|
| `twopassMode` | None |
| `outFilterMultimapNmax` | 10 |
| `outFilterMismatchNmax` | 10 |
| `outFilterMismatchNoverLmax` | 0.3 |
| `outFilterMismatchNoverReadLmax` | 1.0 |
| `alignEndsType` | Local |
| `outSAMtype` | BAM SortedByCoordinate |
| `outSAMattributes` | NH HI AS nM NM MD |

Local alignment allows soft clipping of read ends where appropriate.

The selected parameters are documented in the STAR manual [4]. They represent the configuration used in this project, rather than parameters demonstrated to be universally optimal.

## 5. Alignment quality control

**Tools:** SAMtools 1.21 and MultiQC 1.35.

Alignment quality was assessed using STAR output metrics and complementary SAMtools commands:

- `quickcheck`: basic BAM integrity assessment.
- `index`: generation of BAM index files.
- `flagstat`: alignment flag statistics.
- `stats`: detailed alignment statistics.
- `idxstats`: reference sequence-level alignment counts.

SAMtools provides standardized operations for processing and inspecting sequencing alignments [5].

The assessment considered mapping rates, uniquely mapped fragments, multimapping, mismatch rates, splice-junction characteristics, pairing consistency and reference sequence coverage.

Across the nine samples, 8,474,285 of 9,000,000 input read pairs were mapped, corresponding to an overall alignment rate of 94.16%.

Some condition-associated differences in mismatch rates and splice-junction characteristics were observed. However, the available evidence did not establish whether these differences were biological or technical.

All nine samples were retained.

## 6. Gene-level quantification

### 6.1. Quantification strategy

**Tool:** featureCounts, Subread 2.1.1.

Gene-level quantification was performed by assigning aligned paired-end fragments to annotated exonic regions and aggregating counts by gene identifier.

This strategy generates integer count matrices suitable for count-based differential expression methods.

### 6.2. Strandedness assessment

Library strandedness was investigated using the available experimental metadata and featureCounts assignment comparisons.

Three configurations were evaluated:

| Parameter | Interpretation |
|---|---|
| `-s 0` | Unstranded |
| `-s 1` | Forward stranded |
| `-s 2` | Reverse stranded |

Reverse-stranded quantification consistently produced substantially more assigned fragments than forward-stranded quantification across all nine samples.

The reverse-stranded configuration was therefore retained.

These comparisons provide indirect evidence of library orientation and should not be interpreted as a direct estimate of the proportion of stranded reads.

### 6.3. Quantification parameters

| Parameter | Purpose |
|---|---|
| `-F GTF` | GTF annotation format |
| `-t exon` | Exon-level feature selection |
| `-g gene_id` | Gene-level aggregation |
| `-p` | Paired-end input |
| `--countReadPairs` | Fragment counting |
| `-B` | Require both mates to be aligned |
| `-s 2` | Reverse-stranded quantification |
| `-T 4` | Four processing threads |

Multimapping fragments and ambiguous assignments were excluded under the selected counting configuration.

No additional MAPQ threshold, duplicate removal or fractional counting was applied.

The parameter definitions follow the Subread documentation [6].

### 6.4. Count matrix validation

The resulting count matrix contained 7,127 genes and nine biological samples.

Validation included:

- Unique gene and sample identifiers.
- Non-negative integer counts.
- Consistency with the original annotation.
- Agreement between matrix column sums and featureCounts assignment summaries.
- Agreement between individual and combined quantification runs.

A total of 7,424,269 fragments were assigned to annotated genes.

## 7. Statistical preprocessing

### 7.1. Data import

Raw counts, sample metadata and gene annotations were imported into R 4.4.3.

Sample metadata were explicitly reordered to match count matrix columns. Gene annotations were similarly reordered to match count matrix rows.

These checks prevent incorrect associations between expression measurements, experimental conditions and gene identifiers.

### 7.2. Low-expression filtering

Genes were retained when they contained at least ten assigned fragments in at least three samples.

The threshold was selected in relation to the experimental design, which contains three biological replicates per condition.

Low-expression filtering reduces the number of weakly informative features and unnecessary statistical tests.

The strategy is consistent with the prefiltering approach illustrated in the DESeq2 documentation [7], although the selected threshold is not assumed to be optimal for every dataset.

| Metric | Value |
|---|---:|
| Initial genes | 7,127 |
| Genes with zero counts in all samples | 528 |
| Additional low-expression genes removed | 1,188 |
| Retained genes | 5,411 |
| Retained proportion | 75.92% |
| Retained assigned fragments | 99.76% |

Filtering was performed without using differential expression test results.

### 7.3. Normalization

DESeq2 median-of-ratios normalization was applied to account for differences in sequencing depth and RNA composition.

For each gene, a geometric mean across samples is calculated when supported by the count data. Sample-specific size factors are then estimated from the median ratios between observed counts and these geometric means.

Of the 5,411 retained genes, 5,392 had strictly positive counts across all samples and contributed to standard ratio-based size-factor estimation.

The remaining 19 genes were retained for statistical modelling.

Size factors and normalized counts were independently checked against manually calculated values.

Raw integer counts were preserved for differential expression analysis.

### 7.4. Variance-stabilizing transformation

Variance-stabilizing transformation was applied to reduce the dependence of expression variance on mean expression.

The transformed matrix was used for exploratory analysis, including principal component analysis, sample distances and expression heatmaps.

Transformed values were not used as input to the negative binomial differential expression model.

Normalization and transformation procedures follow the DESeq2 methodology and documentation [7].

## 8. Exploratory analysis

### 8.1. Principal component analysis

PCA was used to investigate global expression patterns, sample similarity and potential atypical observations.

Three feature selections were evaluated:

| Gene selection | PC1 + PC2 explained variance |
|---|---:|
| Top 500 variable genes | 80.80% |
| Top 1,000 variable genes | 76.05% |
| All retained genes | 64.33% |

Comparing multiple feature selections allowed assessment of whether the principal patterns depended strongly on the selected genes.

PCA was used for exploratory purposes only and did not determine which genes entered differential expression analysis.

### 8.2. Sample similarity

Sample relationships were evaluated using Euclidean distances, Pearson correlations and hierarchical clustering with Ward.D2 linkage.

All 5,411 variance-stabilized genes were included.

Mean within-condition Euclidean distance was 29.95, compared with 40.51 between conditions.

Low-pH samples displayed the clearest separation. Two samples from different conditions, SRR9336470 and SRR9336471, showed relatively similar expression profiles.

These observations were investigated alongside sequencing quality and model diagnostics.

No samples were excluded, and no batch correction was applied because the available metadata did not establish a batch structure.

## 9. Differential expression analysis

### 9.1. Statistical method

**Tools:** DESeq2 1.46.0 and apeglm 1.28.0.

RNA-seq gene counts are discrete, non-negative measurements that commonly exhibit variability beyond that represented by a Poisson distribution.

DESeq2 models gene counts using negative binomial generalized linear models, incorporating sample-specific normalization factors and gene-specific dispersion estimates.

For each gene and sample, the expected count depends on the sample size factor and the expression level associated with the experimental condition.

The model design was:

```r
design = ~ condition
```

Control was defined as the reference condition.

The design matrix contained nine observations and three coefficients, with rank three and six residual degrees of freedom.

Two contrasts were evaluated:

- High CO₂ versus Control.
- Low pH versus Control.

The analysis estimates condition-associated changes in gene expression rather than predictive performance. Consequently, machine learning feature selection and training/test partitioning were not appropriate for this objective.

### 9.2. Dispersion estimation

Gene-specific dispersions were estimated using the DESeq2 dispersion estimation procedure.

Information is shared across genes through a fitted mean–dispersion relationship, improving estimation stability when the number of biological replicates is limited.

A parametric dispersion trend was successfully fitted.

Twenty-five genes were identified as dispersion outliers and retained their individual dispersion estimates.

### 9.3. Model diagnostics

Model convergence and influential observations were assessed before interpreting differential expression results.

Cook's distance was evaluated using the DESeq2 threshold based on the 99th percentile of an F distribution with three and six degrees of freedom.

| Diagnostic | Result |
|---|---:|
| Converged gene models | 5,411 |
| Cook's distance threshold | 9.7795 |
| Maximum observed Cook's distance | 8.3391 |
| Observations exceeding threshold | 0 |

No observations were excluded on the basis of Cook's distance.

### 9.4. Hypothesis testing and multiple testing correction

Two-sided Wald tests were used to evaluate the null hypothesis of no condition-associated expression change for each gene.

Multiple testing correction was performed using the Benjamini–Hochberg procedure separately for each contrast.

Statistical significance was defined as:

```r
padj < 0.05
```

Independent filtering was enabled through DESeq2.

All 5,411 retained genes received adjusted p-values in both contrasts.

### 9.5. Log2 fold-change shrinkage

The apeglm method was used to stabilize log2 fold-change estimates.

Shrinkage reduces the magnitude of uncertain effect estimates, particularly when information is limited, while allowing strongly supported effects to remain substantial.

The original Wald-test p-values and adjusted p-values were preserved.

A descriptive large-effect subset was additionally defined as:

```r
padj < 0.05 & abs(log2FoldChange_shrunken) >= 1
```

This threshold identifies statistically significant genes with substantial estimated expression changes. It does not constitute a formal hypothesis test that the true absolute log2 fold change exceeds one.

### 9.6. Differential expression results

| Contrast | Significant genes | Upregulated | Downregulated | Large-effect genes |
|---|---:|---:|---:|---:|
| High CO₂ vs Control | 86 | 39 | 47 | 57 |
| Low pH vs Control | 524 | 389 | 135 | 241 |

MA plots, volcano plots, expression heatmaps and shrinkage comparisons were generated to support interpretation.

The statistical modelling, testing and shrinkage procedures follow the DESeq2 documentation [7].

## 10. Comparison of transcriptional responses

Significant gene sets were compared between the two experimental contrasts.

The comparison included:

- Intersection and union of significant genes.
- Jaccard similarity.
- Concordance of expression change directions.
- Pearson and Spearman correlations between estimated log2 fold changes.

Thirty-four genes were significant in both contrasts, of which 25 showed concordant expression change directions.

The Jaccard similarity between significant gene sets was approximately 0.059.

Genes significant in only one contrast were not classified as definitively stress-specific, because differences in statistical significance do not establish statistically significant differences between treatment effects.

The two contrasts also share the same control samples, which may contribute to correlations between their estimated effects.

## 11. Functional enrichment analysis

### 11.1. Method selection

**Tools:** clusterProfiler 4.14.0, org.Sc.sgd.db 3.20.0, AnnotationDbi 1.68.0 and GO.db 3.20.0.

Gene Ontology over-representation analysis was selected to characterize biological functions associated with statistically significant genes.

clusterProfiler provides a framework for functional enrichment and comparison of gene lists derived from omics experiments [8].

ORA was preferred for the primary analysis because the objective was to interpret the significant gene sets identified by differential expression analysis.

Rank-based gene set enrichment analysis was not performed.

### 11.2. Gene universe and target lists

The initial background universe consisted of all 5,411 genes eligible for differential expression analysis and possessing adjusted p-values.

For each ontology, the effective background was restricted to genes with corresponding functional annotations.

Using the tested gene universe avoids treating genes excluded during statistical preprocessing as if they had been eligible for selection.

Significant genes were separated by expression direction.

| Gene list | Number of genes |
|---|---:|
| High CO₂ — upregulated | 39 |
| High CO₂ — downregulated | 47 |
| Low pH — upregulated | 389 |
| Low pH — downregulated | 135 |

No additional fold-change threshold was applied when constructing the enrichment gene lists.

### 11.3. Statistical enrichment

Enrichment was evaluated using the upper tail of the hypergeometric distribution.

The test evaluates whether a functional category contains more selected genes than expected under random selection from the effective background universe.

The following parameters were applied:

| Parameter | Value |
|---|---|
| Ontologies | BP, MF, CC |
| Minimum gene set size | 10 |
| Maximum gene set size | 500 |
| Multiple testing correction | Benjamini–Hochberg |
| Adjusted p-value threshold | 0.05 |
| Number of separate analyses | 12 |

Multiple testing correction was performed separately for each enrichment analysis.

### 11.4. Enrichment results

A total of 3,740 GO enrichment hypotheses were evaluated, producing 284 significant enrichment results.

| Condition | Upregulated gene enrichment | Downregulated gene enrichment |
|---|---:|---:|
| High CO₂ | 60 | 12 |
| Low pH | 175 | 37 |

Significant results were visualized using dot plots and comparative summaries.

The dot plots display up to 15 significant terms per gene list and ontology.

GO categories are hierarchically related and may contain overlapping gene sets. Therefore, the number of enriched terms should not be interpreted as the number of independent biological mechanisms.

Enrichment also does not directly demonstrate pathway activation, inhibition or metabolic flux.

## 12. Biological interpretation

The low-pH condition was associated with a broader transcriptional response than elevated CO₂, both in the number of differentially expressed genes and in the number of significant functional enrichment results.

Elevated CO₂ was associated with transcriptional changes involving organic acid metabolism, nucleotide metabolism and oxidoreductase-related functions.

Low pH was associated with changes involving carbohydrate metabolism, energy-related processes, cell wall organization and transport functions.

Both environmental stresses showed enrichment of mating and pheromone-related processes among downregulated genes.

Comparison with Hakkaart et al. (2020) [1] identified qualitative agreement in the stronger response to low pH and in several CO₂-associated expression changes, including:

- Downregulation of NCE103.
- Upregulation of FBP1.
- Upregulation of ICL1.

Differences between the present analysis and the original publication are expected because of reduced sequencing depth, differences in quantification and statistical methods, significance thresholds and functional annotation procedures.

The present study represents a methodological reanalysis of a subset of the original dataset, rather than an exact reproduction of the published analysis.

## 13. Workflow automation and reproducibility

### 13.1. Workflow development strategy

The scientific analysis was initially implemented and validated manually using Bash, Python and R.

Only after validation were the individual processing steps integrated into a modular Nextflow DSL2 workflow.

This approach separates scientific method development from workflow orchestration and enables direct comparison between manual and automated results.

### 13.2. Nextflow architecture

The automated pipeline contains 16 modules covering:

- Sequencing quality control.
- Reference preparation and annotation validation.
- Genome indexing and alignment.
- Alignment quality control.
- Gene quantification.
- Statistical preprocessing.
- Exploratory analysis.
- Differential expression.
- Functional enrichment and visualization.

Nextflow provides explicit task dependencies, isolated execution directories, parallel processing and execution caching.

The modular design follows general principles of reproducible and community-oriented bioinformatics workflow development described by Ewels et al. (2020) [9].

### 13.3. Software environments

Four Conda environments separate the main software dependency groups:

| Environment | Scope |
|---|---|
| rnaseq-qc | Quality control and Python annotation processing |
| rnaseq-alignment | STAR and SAMtools |
| rnaseq-quantification | featureCounts |
| rnaseq-statistics | R and Bioconductor |

Versioned YAML environment definitions are provided together with macOS x86_64 dependency records.

The portable Conda profile is intended to facilitate environment reconstruction. Complete cross-platform reproducibility has not yet been established.

### 13.4. Scientific regression testing

Manual and automated outputs were compared to verify that workflow integration preserved the scientific results.

| Validation category | Successful comparisons |
|---|---:|
| FastQC reports | 18/18 |
| MultiQC tables | 12/12 |
| Alignment results | 36/36 |
| Quantification results | 10/10 |
| Statistical results | 38/38 |

Comparisons included exact count matrix equality and numerical comparisons of statistical objects using a tolerance of 10⁻⁸ where appropriate.

The statistical validation covered normalization, transformation, exploratory analysis, model estimates, differential expression and functional enrichment.

These tests establish agreement between the selected manual and automated outputs in the validated environment. They do not independently establish biological accuracy or universal cross-platform equivalence.

### 13.5. Automated software testing

Python unit tests validate sample metadata and experimental design consistency.

Four representative Nextflow modules are tested using nf-test and synthetic fixtures.

Positive tests verify expected outputs, while negative tests verify rejection of invalid input data and expected error messages.

| Test category | Result |
|---|---:|
| Python unit tests | 9/9 passed |
| nf-test module tests | 7/7 passed |
| Nextflow syntax validation | 17 files, no errors |

The tests provide targeted coverage of critical workflow components but do not constitute exhaustive coverage of all 16 modules.

### 13.6. Continuous integration

GitHub Actions is configured to perform automated metadata tests, Nextflow syntax validation and nf-test module testing on Ubuntu 24.04.

Java 21 is used for compatibility with the testing framework.

The legacy Nextflow syntax parser is enabled specifically for nf-test-generated workflows. The production pipeline remains compatible with the strict syntax parser.

Local validation and remote GitHub Actions CI validation have been successfully completed. Full pipeline execution on Linux remains to be validated.

## 14. Study limitations

The principal limitations are:

- Reduced sequencing depth compared with the original experiment.
- Three biological replicates per experimental condition.
- Absence of the combined low-pH and high-CO₂ condition.
- Differences between experimental and reference genome strains.
- Potential technical variability without sufficient batch metadata.
- Dependence of functional enrichment on annotation coverage and gene selection.
- Lack of direct experimental measurements of protein activity or metabolic flux.
- Dataset-specific assumptions in the statistical scripts.
- Incomplete cross-platform and module-level validation.

These limitations define the scope within which the scientific and computational results should be interpreted.

## 15. References

### Scientific publications

**[1] Hakkaart et al. (2020).** Physiological responses of Saccharomyces cerevisiae to industrially relevant conditions: Slow growth, low pH, and high CO₂ levels. *Biotechnology and Bioengineering*, 117, 721–735.

https://doi.org/10.1002/bit.27210

**[2] Overbey et al. (2021).** NASA GeneLab RNA-seq consensus pipeline: Standardized processing of short-read RNA-seq data. *iScience*, 24, 102361.

https://doi.org/10.1016/j.isci.2021.102361

**[3] Liao and Shi (2020).** Read trimming is not required for mapping and quantification of RNA-seq reads at the gene level. *NAR Genomics and Bioinformatics*, 2, lqaa068.

https://doi.org/10.1093/nargab/lqaa068

**[5] Danecek et al. (2021).** Twelve years of SAMtools and BCFtools. *GigaScience*, 10, giab008.

https://doi.org/10.1093/gigascience/giab008

**[8] Wu et al. (2021).** clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. *The Innovation*, 2, 100141.

https://doi.org/10.1016/j.xinn.2021.100141

**[9] Ewels et al. (2020).** The nf-core framework for community-curated bioinformatics pipelines. *Nature Biotechnology*, 38, 276–278.

https://doi.org/10.1038/s41587-020-0439-x

### Technical documentation

**[4] STAR documentation**

https://github.com/alexdobin/STAR

**[6] Subread and featureCounts documentation**

https://subread.sourceforge.net/

**[7] DESeq2 documentation — Bioconductor 3.20**

https://bioconductor.org/packages/3.20/bioc/vignettes/DESeq2/inst/doc/DESeq2.html

### Additional software documentation

- FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- MultiQC: https://docs.seqera.io/multiqc/
- Nextflow: https://www.nextflow.io/docs/latest/
- nf-test: https://www.nf-test.com/
- Conda: https://docs.conda.io/
- GitHub Actions: https://docs.github.com/actions

### Data resources

- BioinfoGP: https://bioinfogp.cnb.csic.es/files/samples/rnaseq/
- GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133136
- BioProject: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA550078
