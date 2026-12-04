import gzip
import random

from pathlib import Path


OUTPUT_DIR = Path(__file__).resolve().parent / "fastq"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SEED = 42
N_READS = 100
READ_LENGTH = 150

rng = random.Random(SEED)

for mate in (1, 2):

    output_file = OUTPUT_DIR / f"test_R{mate}.fastq"

    with output_file.open("w") as handle:

        for i in range(1, N_READS + 1):

            sequence = "".join(
                rng.choices("ACGT", k=READ_LENGTH)
            )

            quality = "I" * READ_LENGTH

            handle.write(
                f"@synthetic_read_{i}/{mate}\n"
                f"{sequence}\n"
                f"+\n"
                f"{quality}\n"
            )

    compressed_file = output_file.with_suffix(".fastq.gz")

    with compressed_file.open("wb") as raw:

        with gzip.GzipFile(
            filename="",
            mode="wb",
            fileobj=raw,
            mtime=0,
        ) as compressed:

            compressed.write(output_file.read_bytes())

    print(f"Generated: {output_file}")
    print(f"Generated: {compressed_file}")

invalid_file = OUTPUT_DIR / "invalid.fastq.gz"

invalid_file.write_bytes(b"Invalid gzip content\n")

print(f"Generated: {invalid_file}")