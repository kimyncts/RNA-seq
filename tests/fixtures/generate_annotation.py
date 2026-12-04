from pathlib import Path


OUTPUT_DIR = Path(__file__).resolve().parent / "reference"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# 1. Valid GFF3 annotation -----------------------------------

gff3_records = [
    (
        "I", "synthetic", "chromosome", 1, 1000,
        ".", ".", ".",
        "ID=chromosome:I"
    ),
    (
        "I", "synthetic", "gene", 100, 500,
        ".", "+", ".",
        "ID=gene:G001;gene_id=G001;biotype=protein_coding"
    ),
    (
        "I", "synthetic", "mRNA", 100, 500,
        ".", "+", ".",
        "ID=transcript:T001;Parent=gene:G001;"
        "transcript_id=T001;biotype=protein_coding"
    ),
    (
        "I", "synthetic", "exon", 100, 200,
        ".", "+", ".",
        "ID=exon:E001;Parent=transcript:T001"
    ),
    (
        "I", "synthetic", "exon", 300, 500,
        ".", "+", ".",
        "ID=exon:E002;Parent=transcript:T001"
    ),
    (
        "I", "synthetic", "five_prime_UTR", 100, 109,
        ".", "+", ".",
        "Parent=transcript:T001"
    ),
    (
        "I", "synthetic", "CDS", 110, 200,
        ".", "+", "0",
        "Parent=transcript:T001"
    ),
    (
        "I", "synthetic", "CDS", 300, 500,
        ".", "+", "2",
        "Parent=transcript:T001"
    ),
    (
        "I", "synthetic", "transposable_element_gene",
        600, 900, ".", "-", ".",
        "ID=gene:G002;gene_id=G002;"
        "biotype=transposable_element"
    ),
    (
        "I", "synthetic", "transposable_element",
        600, 900, ".", "-", ".",
        "ID=transcript:T002;Parent=gene:G002;"
        "transcript_id=T002;biotype=transposable_element"
    ),
    (
        "I", "synthetic", "exon", 600, 900,
        ".", "-", ".",
        "ID=exon:E003;Parent=transcript:T002"
    ),
]

gff3_text = (
    "##gff-version 3\n"
    "##sequence-region I 1 1000\n"
    + "\n".join(
        "\t".join(map(str, record))
        for record in gff3_records
    )
    + "\n"
)

(OUTPUT_DIR / "valid.gff3").write_text(
    gff3_text,
    encoding="utf-8"
)


# 2. Invalid GFF3 annotation --------------------------------

invalid_gff3 = gff3_text.replace(
    "ID=exon:E001;Parent=transcript:T001",
    "ID=exon:E001;Parent=transcript:UNKNOWN",
    1
)

(OUTPUT_DIR / "invalid.gff3").write_text(
    invalid_gff3,
    encoding="utf-8"
)


# 3. Independently defined expected GTF ---------------------

gtf_records = [
    ("gene", 100, 500, "+", ".", "G001", None),
    ("transcript", 100, 500, "+", ".", "G001", "T001"),
    ("exon", 100, 200, "+", ".", "G001", "T001"),
    ("exon", 300, 500, "+", ".", "G001", "T001"),
    ("five_prime_UTR", 100, 109, "+", ".", "G001", "T001"),
    ("CDS", 110, 200, "+", "0", "G001", "T001"),
    ("CDS", 300, 500, "+", "2", "G001", "T001"),
    ("gene", 600, 900, "-", ".", "G002", None),
    ("transcript", 600, 900, "-", ".", "G002", "T002"),
    ("exon", 600, 900, "-", ".", "G002", "T002"),
]

gtf_lines = []

for feature, start, end, strand, phase, gene, transcript in gtf_records:

    attributes = f'gene_id "{gene}";'

    if transcript is not None:
        attributes += f' transcript_id "{transcript}";'

    fields = [
        "I",
        "synthetic",
        feature,
        str(start),
        str(end),
        ".",
        strand,
        phase,
        attributes,
    ]

    gtf_lines.append("\t".join(fields))

gtf_text = "\n".join(gtf_lines) + "\n"

(OUTPUT_DIR / "valid.custom.gtf").write_text(
    gtf_text,
    encoding="utf-8"
)


# 4. Invalid GTF annotation ---------------------------------

invalid_gtf = gtf_text.replace(
    "\texon\t100\t200\t",
    "\texon\t100\t201\t",
    1
)

(OUTPUT_DIR / "invalid.custom.gtf").write_text(
    invalid_gtf,
    encoding="utf-8"
)


# 5. Summary ------------------------------------------------

for path in sorted(OUTPUT_DIR.iterdir()):

    if path.is_file():
        print(f"Generated: {path.name}")