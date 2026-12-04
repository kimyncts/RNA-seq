# RNA-seq — Reproducible Transcriptomic Analysis Pipeline

[![RNA-seq Pipeline CI](https://github.com/kimyncts/RNA-seq/actions/workflows/ci.yml/badge.svg)](https://github.com/kimyncts/RNA-seq/actions/workflows/ci.yml)
![Nextflow](https://img.shields.io/badge/Nextflow-26.04.4-23AA62)
![R](https://img.shields.io/badge/R-4.4.3-276DC3)
![Python](https://img.shields.io/badge/Python-3.12-3776AB)
![DESeq2](https://img.shields.io/badge/DESeq2-1.46.0-blue)
![nf-test](https://img.shields.io/badge/nf--test-0.9.3-green)
![Conda](https://img.shields.io/badge/Conda-environments-44A833)

## Overview

An end-to-end bulk RNA-seq analysis pipeline developed using Nextflow DSL2, Bash, Python and R/Bioconductor.

The workflow covers the complete transcriptomic analysis process, from raw sequencing read quality control to differential gene expression and functional enrichment. It integrates modular workflow automation, versioned software environments, automated testing and continuous integration.

The project investigates the transcriptional response of *Saccharomyces cerevisiae* to two industrially relevant environmental stresses: elevated carbon dioxide concentration and low pH.

## Key features

- Processing of 18 million paired-end sequencing reads across nine biological samples.
- Raw read and alignment quality control using FastQC, MultiQC and SAMtools.
- Splice-aware genome alignment using STAR.
- Custom GFF3-to-GTF conversion with independent structural validation.
- Gene-level fragment quantification using featureCounts.
- Statistical analysis using R and Bioconductor.
- Differential expression analysis using DESeq2 and apeglm.
- Gene Ontology enrichment using clusterProfiler.
- Automated execution through 16 Nextflow DSL2 modules.
- Versioned Conda environments and platform-specific dependency records.
- Automated Python and nf-test tests.
- Scientific regression testing against an independently executed manual workflow.
- GitHub Actions continuous integration configuration.

## Biological context

Environmental conditions encountered during industrial fermentation can affect yeast physiology, metabolism and cellular adaptation.

This project investigates how elevated CO₂ concentration and extracellular acidification influence gene expression in *Saccharomyces cerevisiae*.

The analysis is based on publicly available RNA-seq data associated with:

Hakkaart et al. (2020). *Physiological responses of Saccharomyces cerevisiae to industrially relevant conditions: Slow growth, low pH, and high CO₂ levels.*

DOI: [10.1002/bit.27210](https://doi.org/10.1002/bit.27210)

## Dataset and experimental design

The dataset was obtained from the [BioinfoGP RNA-seq sample dataset](https://bioinfogp.cnb.csic.es/files/samples/rnaseq/).

| Property | Description |
|---|---|
| Organism | Saccharomyces cerevisiae |
| Experimental strain | CEN.PK113-7D |
| Reference genome | S288C — R64-1-1 |
| Sequencing technology | Illumina HiSeq 2500 |
| Sequencing layout | Paired-end |
| Read length | 150 bp |
| Biological samples | 9 |
| Biological replicates | 3 per condition |
| Read pairs per sample | 1,000,000 |
| Total read pairs | 9,000,000 |
| Total individual reads | 18,000,000 |
| BioProject | PRJNA550078 |
| GEO accession | GSE133136 |

### Experimental conditions

| Condition | pH | CO₂ concentration | Replicates |
|---|---:|---:|---:|
| Control | 5 | 0.04% | 3 |
| High CO₂ | 5 | 50% | 3 |
| Low pH | 3 | 0.04% | 3 |

Two differential expression contrasts were investigated:

- High CO₂ vs Control
- Low pH vs Control

## Workflow architecture

```mermaid
flowchart TD
    A[Paired-end FASTQ files] --> B[FastQC]
    B --> C[MultiQC raw reads]

    D[Reference genome and GFF3] --> E[Reference decompression]
    E --> F[GFF3 to GTF conversion]
    F --> G[Annotation validation]
    G --> H[STAR genome indexing]

    A --> I[Read decompression]
    I --> J[STAR alignment]
    H --> J

    J --> K[SAMtools quality control]
    K --> L[MultiQC alignment]

    J --> M[featureCounts]
    G --> M

    M --> N[Statistical preprocessing]
    N --> O[Exploratory analysis]
    N --> P[Differential expression]
    P --> Q[GO enrichment]
    Q --> R[Functional visualization]
```

## Software and dependencies

| Tool | Version | Purpose |
|---|---|---|
| Nextflow | 26.04.4 | Workflow orchestration |
| FastQC | 0.12.1 | Read quality control |
| MultiQC | 1.35 | QC report aggregation |
| STAR | 2.7.11b | Genome alignment |
| SAMtools | 1.21 | Alignment quality control |
| Subread / featureCounts | 2.1.1 | Gene quantification |
| Python | 3.12.12 | Annotation processing and validation |
| R | 4.4.3 | Statistical analysis |
| DESeq2 | 1.46.0 | Differential expression |
| apeglm | 1.28.0 | Log2 fold-change shrinkage |
| clusterProfiler | 4.14.0 | Functional enrichment |
| org.Sc.sgd.db | 3.20.0 | Yeast functional annotation |
| nf-test | 0.9.3 | Nextflow module testing |

## Repository structure

```text
RNA-seq/
├── .github/
│   └── workflows/
│       └── ci.yml
├── assets/
│   └── samplesheet.csv
├── docs/
│   ├── figures/
│   ├── reports/
│   ├── tables/
│   └── methodology.md
├── envs/
├── modules/
│   └── local/
├── scripts/
├── tests/
│   ├── fixtures/
│   └── modules/
├── main.nf
├── nextflow.config
├── nf-test.config
└── README.md
```

Raw sequencing data, intermediate files, execution caches and complete analysis outputs are excluded from version control.

## Installation and usage

### Prerequisites

- Linux or macOS
- Java 21
- Nextflow 26.04.4
- Conda
- Bash
- nf-test 0.9.3 for module testing

### Clone the repository

```bash
git clone https://github.com/kimyncts/RNA-seq.git
cd RNA-seq
```

### Prepare the dataset

Download the original RNA-seq dataset from BioinfoGP and extract its contents into:

```text
data/RNA-Seq_Sample_Files/
```

The dataset must contain the 18 paired-end FASTQ files, reference genome, GFF3 annotation and gene annotation table.

Sample metadata are provided in `assets/samplesheet.csv`.

### Execute the pipeline

The portable Conda profile is designed to resolve software dependencies from the YAML environment definitions provided in `envs/`.

```bash
NXF_VER=26.04.4 nextflow run main.nf \
    -profile conda \
    -with-report execution_report.html \
    -with-timeline timeline.html \
    -with-trace trace.tsv \
    -with-dag dag.html
```

To resume a previous execution:

```bash
NXF_VER=26.04.4 nextflow run main.nf \
    -profile conda \
    -resume
```

A `local_existing` profile is also provided for the original development environment. Its absolute Conda paths must be adapted before use on another machine.

The complete workflow has been validated on macOS x86_64 using existing Conda environments. Full execution using the portable Conda profile on other platforms remains to be validated.

## Results

### Read quality control and alignment

All nine biological samples were retained following sequencing and alignment quality assessment.

| Metric | Result |
|---|---:|
| Input read pairs | 9,000,000 |
| Mapped read pairs | 8,474,285 |
| Overall alignment rate | 94.16% |
| Assigned fragments | 7,424,269 |
| Annotated genes | 7,127 |
| Genes retained after filtering | 5,411 |
| Retained genes | 75.92% |

No systematic read trimming was applied following assessment of sequencing quality and adapter content.

### Normalization

Raw gene counts were normalized using the DESeq2 median-of-ratios method.

![Normalization](docs/figures/density_before_after.png)

Variance-stabilizing transformation was subsequently applied for exploratory analysis, while raw integer counts were retained for statistical modelling.

### Exploratory analysis

Principal component analysis was performed using different subsets of variable genes to assess the robustness of sample separation.

![PCA comparison](docs/figures/pca_comparison.png)

The first two principal components explained:

| Gene selection | Explained variance |
|---|---:|
| Top 500 variable genes | 80.80% |
| Top 1,000 variable genes | 76.05% |
| All 5,411 retained genes | 64.33% |

Low-pH samples displayed the strongest separation from the other experimental conditions.

![Sample distances](docs/figures/sample_distance_heatmap.png)

### Statistical modelling

Differential expression was assessed using negative binomial generalized linear models implemented in DESeq2.

The experimental design was defined as:

```r
design = ~ condition
```

![Dispersion estimation](docs/figures/dispersion_plot.png)

Model diagnostics identified no observations exceeding the Cook's distance threshold used in the analysis.

### Differential gene expression

Statistical significance was defined using Benjamini–Hochberg adjusted p-values below 0.05.

Log2 fold-change estimates were stabilized using apeglm shrinkage.

| Contrast | Significant DEGs | Upregulated | Downregulated |
|---|---:|---:|---:|
| High CO₂ vs Control | 86 | 39 | 47 |
| Low pH vs Control | 524 | 389 | 135 |

A descriptive large-effect subset was defined using an additional absolute shrunken log2 fold-change threshold of 1.

| Contrast | Large-effect DEGs |
|---|---:|
| High CO₂ vs Control | 57 |
| Low pH vs Control | 241 |

![Differential expression](docs/figures/volcano_comparison.png)

Low pH was associated with approximately six times as many significant differentially expressed genes as elevated CO₂.

### Comparison of transcriptional responses

![DEG overlap](docs/figures/deg_overlap_venn.png)

Among the significant genes:

- 52 were significant only in the High CO₂ contrast.
- 490 were significant only in the Low pH contrast.
- 34 were significant in both contrasts.

Of the 34 shared genes, 25 showed concordant directions of expression change.

These results indicate partially shared transcriptional responses, although significance in only one contrast does not establish stress-specific regulation.

### Functional enrichment

Gene Ontology over-representation analysis was performed separately for upregulated and downregulated genes across three ontologies:

- Biological Process (BP)
- Molecular Function (MF)
- Cellular Component (CC)

![GO Biological Process](docs/figures/go_dotplot_BP.png)

A total of 12 enrichment analyses were performed, identifying 284 significant enrichment results across contrasts, expression directions and ontologies.

| Condition | Upregulated gene enrichment | Downregulated gene enrichment | Total |
|---|---:|---:|---:|
| High CO₂ | 60 | 12 | 72 |
| Low pH | 175 | 37 | 212 |

![GO enrichment summary](docs/figures/go_enrichment_summary.png)

Elevated CO₂ was primarily associated with changes in organic acid metabolism, nucleotide metabolism and oxidoreductase-related functions.

Low pH was associated with broader transcriptional changes involving carbohydrate metabolism, energy-related processes, cell wall organization and transport functions.

Both conditions showed enrichment of mating and pheromone-related processes among downregulated genes.

### Biological interpretation

The stronger transcriptional response observed under low-pH conditions is qualitatively consistent with the original study by Hakkaart et al. (2020).

Several genes associated with elevated CO₂ also showed concordant expression changes, including downregulation of NCE103 and upregulation of FBP1 and ICL1.

The analysis provides an independent, reduced-depth reanalysis of the original biological experiment using a different statistical and computational workflow.

## Testing and reproducibility

The project was initially developed and executed manually using Bash, Python and R before being integrated into Nextflow.

Outputs from the automated workflow were subsequently compared with the manual analysis.

| Validation | Result |
|---|---|
| Python metadata unit tests | 9/9 passed |
| nf-test module tests | 7/7 passed |
| FastQC report comparisons | 18/18 matched |
| MultiQC table comparisons | 12/12 matched |
| Alignment comparisons | 36/36 passed |
| Quantification comparisons | 10/10 passed |
| Statistical regression tests | 38/38 passed |
| Nextflow syntax validation | 17 files, no errors |

The statistical regression tests cover count matrices, sample metadata, normalization factors, transformed expression values, exploratory analysis, model estimates, differential expression and functional enrichment results.

### Module testing

Four representative Nextflow modules are tested using synthetic fixtures:

- DECOMPRESS_READS
- FASTQC
- GFF3_TO_GTF
- VALIDATE_GTF

Tests include both valid inputs and deliberately invalid inputs, with verification of expected error messages.

```bash
NXF_SYNTAX_PARSER=v1 nf-test test --profile ci --ci
```

The legacy syntax parser is required for compatibility between nf-test 0.9.3 and the generated test workflows.

### Python unit tests

```bash
python -m unittest discover \
    -s tests \
    -p "test_*.py" \
    -v
```

### Nextflow syntax validation

```bash
NXF_SYNTAX_PARSER=v2 nextflow lint main.nf
```

## Continuous integration

A GitHub Actions workflow is configured to perform:

- Software environment setup.
- Python metadata validation.
- Nextflow syntax validation.
- nf-test module testing.
- JUnit XML test report generation.

The CI workflow targets Ubuntu 24.04 and Java 21.

Local and remote CI tests passed successfully on Ubuntu 24.04. Full pipeline execution on Linux remains to be validated.

## Documentation

- [Scientific methodology](docs/methodology.md)
- [Differential expression summary](docs/tables/de_summary.tsv)
- [Gene filtering report](docs/tables/filtering_report.tsv)
- [GO enrichment overlap](docs/tables/go_overlap_summary.tsv)
- [Workflow DAG](docs/reports/full_dag.html)
- [Execution timeline](docs/reports/full_timeline.html)
- [Execution trace](docs/reports/full_trace.tsv)

Complete quality control and execution reports can be regenerated locally.

## Limitations

- The dataset contains subsampled sequencing reads rather than the original full-depth libraries.
- Each experimental condition contains three biological replicates.
- The combined low-pH and high-CO₂ condition is unavailable in the selected dataset, preventing interaction analysis.
- The experimental strain differs from the reference genome strain.
- Gene expression and functional enrichment do not directly establish protein activity or metabolic flux.
- The workflow is currently tailored to this dataset and experimental design.
- Full cross-platform execution and exhaustive module testing remain outside the current validation scope.

## References

- Hakkaart et al. (2020). Physiological responses of Saccharomyces cerevisiae to industrially relevant conditions: Slow growth, low pH, and high CO₂ levels. [DOI](https://doi.org/10.1002/bit.27210).
- Liao and Shi (2020). Read trimming is not required for mapping and quantification of RNA-seq reads at the gene level. [DOI](https://doi.org/10.1093/nargab/lqaa068).
- Overbey et al. (2021). NASA GeneLab RNA-seq consensus pipeline: Standardized processing of short-read RNA-seq data. [DOI](https://doi.org/10.1016/j.isci.2021.102361).
- Danecek et al. (2021). Twelve years of SAMtools and BCFtools. [DOI](https://doi.org/10.1093/gigascience/giab008).
- Ewels et al. (2020). The nf-core framework for community-curated bioinformatics pipelines. [DOI](https://doi.org/10.1038/s41587-020-0439-x).

## Author

Kimsay Nacitas

[GitHub](https://github.com/kimyncts)
