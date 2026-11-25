#!/usr/bin/env python3

import csv
import time
from pathlib import Path
from Bio import Entrez, SeqIO


PROJECT_ROOT = Path(__file__).resolve().parents[2]

FALLBACK_CSV = (
    PROJECT_ROOT
    / "data/metadata/ecoli/genbank_fallback.csv"
)

OUTPUT_DIR = (
    PROJECT_ROOT
    / "data/genomes/ecoli/fallback"
)

# NCBI requires an email for Entrez requests.
import os

Entrez.email = os.environ.get("NCBI_EMAIL")

if not Entrez.email:
    raise RuntimeError("Set NCBI_EMAIL before running this script.")


def fetch_accession(accession: str):
    """Fetch one GenBank accession as FASTA records."""
    handle = Entrez.efetch(
        db="nuccore",
        id=accession,
        rettype="fasta",
        retmode="text",
    )

    records = list(SeqIO.parse(handle, "fasta"))
    handle.close()

    return records


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    with open(FALLBACK_CSV, newline="") as f:
        rows = list(csv.DictReader(f))

    print(f"Fallback genomes: {len(rows)}")

    total_records = 0

    for row in rows:
        midsem_id = row["midsem_id"]
        accessions = [
            x.strip()
            for x in row["genbank_accessions"].split(",")
            if x.strip()
        ]

        output_file = OUTPUT_DIR / f"{midsem_id}.fna"

        print()
        print(f"{midsem_id}")
        print(f"  GenBank records: {len(accessions)}")

        all_records = []

        for accession in accessions:
            print(f"  Fetching {accession} ...")

            try:
                records = fetch_accession(accession)

                for record in records:
                    # Preserve the original accession in the FASTA header.
                    record.id = accession
                    record.name = accession
                    record.description = f"{accession} {record.description}"

                    all_records.append(record)

                print(f"    Retrieved {len(records)} FASTA record(s)")

            except Exception as e:
                print(f"    ERROR: {e}")
                raise

            # Stay comfortably below NCBI's request rate.
            time.sleep(0.4)

        SeqIO.write(all_records, output_file, "fasta")

        print(f"  Written: {output_file}")
        print(f"  FASTA records: {len(all_records)}")

        total_records += len(all_records)

    print()
    print("=" * 60)
    print(f"Total FASTA records retrieved: {total_records}")
    print(f"Output directory: {OUTPUT_DIR}")
    print("=" * 60)


if __name__ == "__main__":
    main()