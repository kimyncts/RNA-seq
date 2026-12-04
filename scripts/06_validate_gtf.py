
#!/usr/bin/env python3

import argparse
import re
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

STRUCTURAL_TYPES = {
    "exon",
    "CDS",
    "five_prime_UTR",
}


def read_records(path):

    with path.open(encoding="utf-8") as handle:
        for line in handle:

            if line.startswith("##FASTA"):
                break

            if line.startswith("#") or not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                raise ValueError(f"Invalid record in {path}")

            yield fields


def parse_gff3(text):

    return {
        key: unquote(value)
        for key, value in (
            field.split("=", 1)
            for field in text.split(";")
            if field
        )
    }


def parse_gtf(text):

    return dict(
        re.findall(
            r'(\S+)\s+"((?:\\.|[^"\\])*)"\s*;',
            text
        )
    )


def gff3_signatures(path):

    records = list(read_records(path))

    genes = {}
    transcripts = {}

    for fields in records:

        attrs = parse_gff3(fields[8])

        if fields[2] in GENE_TYPES:

            genes[attrs["ID"]] = attrs["gene_id"]

        elif fields[2] in TRANSCRIPT_TYPES:

            transcripts[attrs["ID"]] = (
                attrs["transcript_id"],
                attrs["Parent"]
            )

    signatures = Counter()

    for fields in records:

        attrs = parse_gff3(fields[8])
        feature_type = fields[2]

        if feature_type in GENE_TYPES:

            signature = (
                fields[0], fields[1], "gene",
                *fields[3:8],
                attrs["gene_id"], ""
            )

        elif feature_type in TRANSCRIPT_TYPES:

            signature = (
                fields[0], fields[1], "transcript",
                *fields[3:8],
                genes[attrs["Parent"]],
                attrs["transcript_id"]
            )

        elif feature_type in STRUCTURAL_TYPES:

            transcript_id, gene_parent = transcripts[
                attrs["Parent"]
            ]

            signature = (
                *fields[:8],
                genes[gene_parent],
                transcript_id
            )

        elif feature_type == "chromosome":
            continue

        else:
            raise ValueError(
                f"Unexpected feature: {feature_type}"
            )

        signatures[signature] += 1

    return signatures


def gtf_signatures(path):

    signatures = Counter()

    for fields in read_records(path):

        attrs = parse_gtf(fields[8])

        gene_id = attrs["gene_id"]

        if fields[2] == "gene":
            transcript_id = ""
        else:
            transcript_id = attrs["transcript_id"]

        signature = (
            *fields[:8],
            gene_id,
            transcript_id
        )

        signatures[signature] += 1

    return signatures


def exon_signatures(path, normalize_prefix=False):

    signatures = Counter()

    for fields in read_records(path):

        if fields[2] != "exon":
            continue

        attrs = parse_gtf(fields[8])

        gene_id = attrs["gene_id"]
        transcript_id = attrs["transcript_id"]

        if normalize_prefix:

            gene_id = gene_id.removeprefix("gene:")

            transcript_id = transcript_id.removeprefix(
                "transcript:"
            )

        signature = (
            fields[0],
            fields[3],
            fields[4],
            fields[6],
            gene_id,
            transcript_id
        )

        signatures[signature] += 1

    return signatures


def main():

    parser = argparse.ArgumentParser(
        description="Validate converted yeast GTF."
    )

    parser.add_argument("--gff3", type=Path, required=True)
    parser.add_argument("--gtf", type=Path, required=True)
    parser.add_argument("--gffread", type=Path, default=None)

    args = parser.parse_args()

    original = gff3_signatures(args.gff3)
    converted = gtf_signatures(args.gtf)

    missing = original - converted
    unexpected = converted - original

    print("=== GFF3 vs custom GTF ===")

    print("Original annotations:", sum(original.values()))
    print("Converted annotations:", sum(converted.values()))

    print(
        "Identical annotations:",
        sum((original & converted).values())
    )

    print("Missing annotations:", sum(missing.values()))
    print("Unexpected annotations:", sum(unexpected.values()))

    for signature, count in list(missing.items())[:5]:
        print("Missing example:", signature, count)

    for signature, count in list(unexpected.items())[:5]:
        print("Unexpected example:", signature, count)

    if not original or not converted:
        raise SystemExit("ERROR: Empty annotation")

    if missing or unexpected:
        raise SystemExit("\nVALIDATION FAILED")

    # Optional comparison with GffRead

    if args.gffread is not None:

        print("\n=== GffRead vs custom GTF ===")

        gffread = exon_signatures(
            args.gffread,
            normalize_prefix=True
        )

        custom = exon_signatures(args.gtf)

        common = gffread & custom
        gffread_only = gffread - custom
        custom_only = custom - gffread

        print("GffRead exons:", sum(gffread.values()))
        print("Custom GTF exons:", sum(custom.values()))
        print("Identical exons:", sum(common.values()))
        print("GffRead-only exons:", sum(gffread_only.values()))
        print("Custom-only exons:", sum(custom_only.values()))

        for signature, count in list(gffread_only.items())[:5]:
            print("GffRead-only example:", signature, count)

        if gffread_only:
            raise SystemExit("\nVALIDATION FAILED")

    else:
        print("\nGffRead comparison: SKIPPED (optional)")

    print("\nVALIDATION PASSED")


if __name__ == "__main__":
    main()