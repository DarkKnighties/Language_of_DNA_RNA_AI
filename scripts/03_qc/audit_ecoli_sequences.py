#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import Counter

PROJECT_ROOT = Path(__file__).resolve().parents[2]

MANIFEST = (
    PROJECT_ROOT
    / "data/metadata/ecoli/ecoli_100_manifest.csv"
)

ASSEMBLY_DIR = (
    PROJECT_ROOT
    / "data/genomes/ecoli/assemblies"
)

FALLBACK_DIR = (
    PROJECT_ROOT
    / "data/genomes/ecoli/fallback"
)

OUTPUT_DIR = (
    PROJECT_ROOT
    / "analysis/ecoli/sequence_qc"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


def read_fasta(path):
    """Return FASTA records as (header, sequence)."""
    records = []

    header = None
    sequence = []

    with open(path) as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(sequence)))

                header = line[1:]
                sequence = []
            else:
                sequence.append(line)

    if header is not None:
        records.append((header, "".join(sequence)))

    return records


def sequence_stats(records):
    """Calculate statistics across FASTA records."""
    sequences = [seq.upper() for _, seq in records]

    combined_length = sum(len(seq) for seq in sequences)

    valid = set("ACGT")
    invalid_counts = Counter()

    for seq in sequences:
        for base in seq:
            if base not in valid:
                invalid_counts[base] += 1

    gc = sum(
        seq.count("G") + seq.count("C")
        for seq in sequences
    )

    atgc = sum(
        seq.count("A")
        + seq.count("T")
        + seq.count("G")
        + seq.count("C")
        for seq in sequences
    )

    gc_percent = (
        100 * gc / atgc
        if atgc > 0
        else 0
    )

    return {
        "records": len(records),
        "total_length": combined_length,
        "gc_percent": gc_percent,
        "invalid_bases": sum(invalid_counts.values()),
        "invalid_symbols": ",".join(
            f"{base}:{count}"
            for base, count in sorted(invalid_counts.items())
        ),
    }


def main():

    print("=" * 70)
    print("E. COLI MIDSEM SEQUENCE INTEGRITY AUDIT")
    print("=" * 70)

    # ------------------------------------------------------------
    # Read selected 100-genome manifest
    # ------------------------------------------------------------

    with open(MANIFEST, newline="") as f:
        manifest = list(csv.DictReader(f))

    print()
    print(f"Manifest genomes: {len(manifest)}")

    if len(manifest) != 100:
        raise RuntimeError(
            f"Expected 100 genomes, found {len(manifest)}"
        )

    # ------------------------------------------------------------
    # Locate assembly FASTAs
    # ------------------------------------------------------------

    assembly_files = sorted(
        ASSEMBLY_DIR.rglob("*_genomic.fna")
    )

    fallback_files = sorted(
        FALLBACK_DIR.glob("*.fna")
    )

    print(f"Assembly FASTAs:  {len(assembly_files)}")
    print(f"Fallback FASTAs:  {len(fallback_files)}")

    if len(assembly_files) != 92:
        raise RuntimeError(
            f"Expected 92 assembly FASTAs, found {len(assembly_files)}"
        )

    if len(fallback_files) != 8:
        raise RuntimeError(
            f"Expected 8 fallback FASTAs, found {len(fallback_files)}"
        )

    # ------------------------------------------------------------
    # Audit all sequence files
    # ------------------------------------------------------------

    results = []

    print()
    print("Auditing assembly genomes...")

    for path in assembly_files:

        records = read_fasta(path)
        stats = sequence_stats(records)

        # Assembly accession is the directory immediately above
        # the FASTA file.
        accession = path.parent.name

        results.append({
            "source": "assembly",
            "identifier": accession,
            "path": str(path.relative_to(PROJECT_ROOT)),
            **stats,
        })

    print("Auditing fallback genomes...")

    for path in fallback_files:

        records = read_fasta(path)
        stats = sequence_stats(records)

        results.append({
            "source": "fallback",
            "identifier": path.stem,
            "path": str(path.relative_to(PROJECT_ROOT)),
            **stats,
        })

    # ------------------------------------------------------------
    # Summary
    # ------------------------------------------------------------

    print()
    print("=" * 70)
    print("SUMMARY")
    print("=" * 70)

    print(f"Total sequence files: {len(results)}")

    total_invalid = sum(
        r["invalid_bases"]
        for r in results
    )

    zero_length = [
        r for r in results
        if r["total_length"] == 0
    ]

    print(f"Zero-length genomes:   {len(zero_length)}")
    print(f"Invalid bases:         {total_invalid}")

    lengths = [
        r["total_length"]
        for r in results
    ]

    print(f"Shortest genome:       {min(lengths):,} bp")
    print(f"Longest genome:        {max(lengths):,} bp")
    print(
        f"Mean genome length:    "
        f"{sum(lengths) / len(lengths):,.1f} bp"
    )

    # ------------------------------------------------------------
    # Write detailed audit
    # ------------------------------------------------------------

    output_csv = OUTPUT_DIR / "sequence_integrity_audit.csv"

    fieldnames = [
        "source",
        "identifier",
        "path",
        "records",
        "total_length",
        "gc_percent",
        "invalid_bases",
        "invalid_symbols",
    ]

    with open(output_csv, "w", newline="") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fieldnames
        )

        writer.writeheader()
        writer.writerows(results)

    print()
    print(f"Detailed audit written to:")
    print(output_csv)

    # ------------------------------------------------------------
    # Show suspicious genomes
    # ------------------------------------------------------------

    suspicious = [
        r for r in results
        if r["invalid_bases"] > 0
        or r["total_length"] == 0
    ]

    print()

    if suspicious:

        print("SUSPICIOUS SEQUENCES:")

        for r in suspicious:
            print(
                f"  {r['identifier']}: "
                f"length={r['total_length']}, "
                f"invalid={r['invalid_bases']}, "
                f"symbols={r['invalid_symbols']}"
            )

    else:

        print("No invalid bases or zero-length genomes detected.")

    print()
    print("=" * 70)
    print("AUDIT COMPLETE")
    print("=" * 70)


if __name__ == "__main__":
    main()