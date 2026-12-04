
#!/usr/bin/env python3

import argparse
import logging
from pathlib import Path
from collections import Counter
from urllib.parse import unquote


GENE_TYPES = {
    "gene",
    "ncRNA_gene",
    "transposable_element_gene",
    "pseudogene",
}

TRANSCRIPT_TYPES = {
    "mRNA",
    "tRNA",
    "rRNA",
    "ncRNA",
    "snRNA",
    "snoRNA",
    "transposable_element",
    "pseudogenic_transcript",
}

CHILD_TYPES = {
    "exon",
    "CDS",
    "five_prime_UTR",
}


def parse_attributes(text):
    """Parse GFF3 attributes into a dictionary."""

    attributes = {}

    for field in text.split(";"):
        if not field:
            continue

        key, value = field.split("=", 1)

        if key in attributes:
            raise ValueError(f"Duplicate attribute: {key}")

        attributes[key] = unquote(value)

    return attributes


def read_gff3(path):
    """Read GFF3 records and preserve their coordinates."""

    records = []

    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):

            if line.startswith("##FASTA"):
                break

            if line.startswith("#") or not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                raise ValueError(
                    f"Invalid GFF3 line: {line_number}"
                )

            records.append({
                "fields": fields[:8],
                "type": fields[2],
                "attributes": parse_attributes(fields[8]),
                "line_number": line_number,
            })

    return records


def build_indexes(records):
    """Index genes and transcripts by their GFF3 IDs."""

    genes = {}
    transcripts = {}

    for record in records:

        feature_type = record["type"]
        attrs = record["attributes"]

        if feature_type in GENE_TYPES:
            index = genes

        elif feature_type in TRANSCRIPT_TYPES:
            index = transcripts

        else:
            continue

        feature_id = attrs["ID"]

        if feature_id in index:
            raise ValueError(
                f"Duplicate feature ID: {feature_id}"
            )

        index[feature_id] = record

    return genes, transcripts


def validate_parent(child, parent):
    """Check chromosome, strand and coordinate consistency."""

    c = child["fields"]
    p = parent["fields"]

    if c[0] != p[0]:
        raise ValueError("Parent chromosome mismatch")

    if c[6] != p[6]:
        raise ValueError("Parent strand mismatch")

    if int(c[3]) < int(p[3]) or int(c[4]) > int(p[4]):
        raise ValueError("Child outside parent coordinates")


def resolve_gene(transcript, genes):
    """Resolve the gene associated with a transcript."""

    parent_id = transcript["attributes"]["Parent"]

    if parent_id not in genes:
        raise ValueError(f"Unknown gene: {parent_id}")

    gene = genes[parent_id]

    validate_parent(transcript, gene)

    return gene


def format_attributes(attributes):
    """Serialize attributes using GTF syntax."""

    formatted = []

    for key, value in attributes.items():

        value = str(value)

        value = (
            value.replace("\\", "\\\\")
            .replace('"', '\\"')
            .replace("\n", "\\n")
            .replace("\t", "\\t")
            .replace("\r", "\\r")
        )

        formatted.append(f'{key} "{value}";')

    return " ".join(formatted)


def convert_record(record, genes, transcripts):
    """Convert one GFF3 record into a GTF record."""

    feature_type = record["type"]
    fields = record["fields"].copy()
    attrs = record["attributes"]

    output_attrs = {}

    if feature_type == "chromosome":
        return None

    if feature_type in GENE_TYPES:

        gene = record
        transcript = None
        fields[2] = "gene"

    elif feature_type in TRANSCRIPT_TYPES:

        transcript = record
        gene = resolve_gene(transcript, genes)
        fields[2] = "transcript"

    elif feature_type in CHILD_TYPES:

        parent_id = attrs["Parent"]

        if parent_id not in transcripts:
            raise ValueError(
                f"Unknown transcript: {parent_id}"
            )

        transcript = transcripts[parent_id]
        gene = resolve_gene(transcript, genes)

        validate_parent(record, transcript)

    else:
        raise ValueError(
            f"Unsupported feature type: {feature_type}"
        )

    gene_attrs = gene["attributes"]

    output_attrs["gene_id"] = gene_attrs["gene_id"]

    if transcript is not None:

        transcript_attrs = transcript["attributes"]

        output_attrs["transcript_id"] = (
            transcript_attrs["transcript_id"]
        )

        output_attrs["transcript_biotype"] = (
            transcript_attrs["biotype"]
        )

    output_attrs["gene_biotype"] = gene_attrs["biotype"]
    output_attrs["original_feature_type"] = feature_type

    # Preserve the remaining original attributes.
    for key, value in attrs.items():

        if key not in {"ID", "Parent", "gene_id", "transcript_id"}:
            output_attrs.setdefault(key, value)

    # Preserve original hierarchical identifiers.
    if "ID" in attrs:
        output_attrs["gff3_id"] = attrs["ID"]

    if "Parent" in attrs:
        output_attrs["gff3_parent"] = attrs["Parent"]

    return fields + [format_attributes(output_attrs)]


def main():

    parser = argparse.ArgumentParser(
        description="Convert Ensembl yeast GFF3 to GTF."
    )

    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)

    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO,
        format="%(levelname)s: %(message)s",
    )

    if args.input.resolve() == args.output.resolve():
        raise ValueError("Input and output must be different")

    if args.output.exists():
        raise FileExistsError(args.output)

    records = read_gff3(args.input)
    genes, transcripts = build_indexes(records)

    logging.info("Genes indexed: %d", len(genes))
    logging.info("Transcripts indexed: %d", len(transcripts))

    input_counts = Counter(
        record["type"] for record in records
    )

    output_counts = Counter()
    converted = []

    for record in records:

        try:
            result = convert_record(
                record, genes, transcripts
            )

        except (ValueError, KeyError) as error:
            raise ValueError(
                f"Line {record['line_number']}: {error}"
            ) from error

        if result is not None:
            converted.append(result)
            output_counts[result[2]] += 1

    # Validate structural feature counts before writing.
    expected_counts = {
        "gene": len(genes),
        "transcript": len(transcripts),
        "exon": input_counts["exon"],
        "CDS": input_counts["CDS"],
        "five_prime_UTR": input_counts["five_prime_UTR"],
    }

    for feature_type, expected in expected_counts.items():

        observed = output_counts[feature_type]

        if observed != expected:
            raise ValueError(
                f"{feature_type}: expected {expected}, "
                f"observed {observed}"
            )

    args.output.parent.mkdir(
        parents=True, exist_ok=True
    )

    with args.output.open("x", encoding="utf-8") as handle:

        for fields in converted:
            handle.write("\t".join(fields) + "\n")

    logging.info("Output feature counts:")

    for feature_type, count in sorted(output_counts.items()):
        logging.info("%s: %d", feature_type, count)

    logging.info("Conversion completed: %s", args.output)


if __name__ == "__main__":
    main()
