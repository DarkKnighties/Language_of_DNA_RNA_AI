#!/usr/bin/env python3
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "data/metadata/ecoli/ecoli_100_manifest.csv"
GENOME_ROOT = ROOT / "data/genomes/ecoli"
OUT = ROOT / "data/processed/midsem/midsem_dataset.csv"

def read_fasta(path):
    records = []
    header = None
    chunks = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append("".join(chunks).upper())
                header = line[1:]
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            records.append("".join(chunks).upper())
    return records

def kmers_from_records(records, k):
    out = []
    for seq in records:
        # Split at every non-ACGT character. Thus no k-mer crosses N/ambiguity.
        for segment in re.split(r"[^ACGT]+", seq):
            if len(segment) >= k:
                out.extend(segment[i:i+k] for i in range(len(segment)-k+1))
    return " ".join(out)

def main():
    rows = list(csv.DictReader(open(MANIFEST, newline="", encoding="utf-8")))
    if len(rows) != 100:
        raise RuntimeError(f"Expected 100 genomes in manifest, found {len(rows)}")

    # Locate all downloaded FASTA files.
    fasta_by_accession = {}
    for p in GENOME_ROOT.rglob("*.fna"):
        fasta_by_accession[p.name.split("_genomic.fna")[0]] = p
        m = re.search(r"(GC[AF]_\d+\.\d+)", p.name)
        if m:
            fasta_by_accession[m.group(1)] = p

    # Fallback files are named ECOLI_XXX.fna.
    for p in (GENOME_ROOT / "fallback").glob("*.fna"):
        fasta_by_accession[p.stem] = p

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="", encoding="utf-8") as fout:
        writer = csv.DictWriter(
            fout,
            fieldnames=["id", "sequence", "label", "kmers_3", "kmers_4", "kmers_6"],
            quoting=csv.QUOTE_MINIMAL,
        )
        writer.writeheader()

        for n, row in enumerate(rows, 1):
            midsem_id = row.get("midsem_id") or row.get("id") or row.get("genome_id")
            label = row["pathogenicity_label"] if "pathogenicity_label" in row else row["label"]
            accession = row.get("assembly_accession", "")

            path = None
            if accession and accession in fasta_by_accession:
                path = fasta_by_accession[accession]
            if path is None and midsem_id in fasta_by_accession:
                path = fasta_by_accession[midsem_id]

            if path is None:
                # Try matching accession/id in filenames.
                candidates = list(GENOME_ROOT.rglob("*.fna"))
                for p in candidates:
                    if accession and accession in p.name:
                        path = p; break
                    if midsem_id and midsem_id in p.name:
                        path = p; break

            if path is None:
                raise FileNotFoundError(
                    f"No FASTA found for {midsem_id} / {accession}"
                )

            records = read_fasta(path)
            if not records:
                raise RuntimeError(f"Empty FASTA: {path}")

            # Keep raw sequence including ambiguity characters, but never let
            # ambiguity cross a k-mer window.
            sequence = "".join(records)

            writer.writerow({
                "id": midsem_id,
                "sequence": sequence,
                "label": label,
                "kmers_3": kmers_from_records(records, 3),
                "kmers_4": kmers_from_records(records, 4),
                "kmers_6": kmers_from_records(records, 6),
            })

            print(f"[{n:3}/100] {midsem_id} {label} -> {path.name}")

    print(f"\nDONE: {OUT}")
    print("Rows: 100")
    print("Columns: id, sequence, label, kmers_3, kmers_4, kmers_6")

if __name__ == "__main__":
    main()
