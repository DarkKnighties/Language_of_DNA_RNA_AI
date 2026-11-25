
#!/usr/bin/env python3

"""
Experiment 1: Genome Window Inventory

Purpose:
    Inspect all genomes in the experiment manifest and calculate
    how they can be partitioned into non-overlapping 100 kb windows.

This script does NOT generate windows or extract k-mers.
It only creates genome-level and contig-level inventory reports.
"""

import argparse
import csv
from collections import Counter
from pathlib import Path


# ============================================================
# CONFIGURATION
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[2]

MANIFEST = None

ASSEMBLY_DIR = (
    PROJECT_ROOT
    / "data/genomes/ecoli/assemblies"
)

FALLBACK_DIR = (
    PROJECT_ROOT
    / "data/genomes/ecoli/fallback"
)

OUTPUT_DIR = None

WINDOW_SIZE = 100_000

VALID_BASES = set("ACGT")


# ============================================================
# FASTA PARSER
# ============================================================

def read_fasta(path):
    """
    Yield individual FASTA records as:
        (record_id, sequence)

    Each FASTA record is treated as an independent contig.
    """

    header = None
    chunks = []

    with open(path, "r", encoding="utf-8") as f:

        for line in f:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if header is not None:
                    yield (
                        header.split()[0],
                        "".join(chunks).upper()
                    )

                header = line[1:]
                chunks = []

            else:

                if header is None:
                    raise ValueError(
                        f"Sequence encountered before FASTA header: {path}"
                    )

                chunks.append(line)

    if header is not None:
        yield (
            header.split()[0],
            "".join(chunks).upper()
        )


# ============================================================
# FASTA FILE MAPPING
# ============================================================

def locate_fasta(sample):

    accession = sample.get("assembly_accession", "").strip()
    sample_id = sample["sample_id"].strip()

    if accession:

        candidates = [
            p for p in ASSEMBLY_DIR.rglob("*_genomic.fna")
            if p.parent.name == accession
        ]

        if len(candidates) != 1:
            raise RuntimeError(
                f"{sample_id}: expected exactly one assembly FASTA "
                f"for {accession}, found {len(candidates)}"
            )

        return candidates[0], "assembly"

    fallback_path = FALLBACK_DIR / f"{sample_id}.fna"

    if not fallback_path.is_file():
        raise FileNotFoundError(
            f"{sample_id}: fallback FASTA not found: {fallback_path}"
        )

    return fallback_path, "fallback"


# ============================================================
# CONTIG STATISTICS
# ============================================================

def calculate_contig_stats(sequence):

    counts = Counter(sequence)

    length = len(sequence)

    acgt_count = sum(
        counts[base] for base in VALID_BASES
    )

    ambiguous_count = length - acgt_count

    gc_count = counts["G"] + counts["C"]

    gc_percent = (
        100 * gc_count / acgt_count
        if acgt_count else 0
    )

    ambiguity_percent = (
        100 * ambiguous_count / length
        if length else 0
    )

    complete_windows = length // WINDOW_SIZE

    remainder = length % WINDOW_SIZE

    ambiguous_symbols = ";".join(
        f"{symbol}:{count}"
        for symbol, count in sorted(counts.items())
        if symbol not in VALID_BASES
    )

    return {
        "contig_length": length,
        "acgt_bases": acgt_count,
        "ambiguous_bases": ambiguous_count,
        "ambiguity_percent": ambiguity_percent,
        "gc_percent": gc_percent,
        "complete_windows": complete_windows,
        "remainder_bases": remainder,
        "ambiguous_symbols": ambiguous_symbols,
    }


# ============================================================
# MAIN INVENTORY
# ============================================================

def main():

    global MANIFEST, OUTPUT_DIR

    parser = argparse.ArgumentParser(
        description="Create a window inventory for a genome manifest."
    )
    parser.add_argument(
        "--manifest",
        required=True,
        help="Manifest CSV path (relative to project root or absolute).",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory for inventory CSVs (relative to project root or absolute).",
    )
    args = parser.parse_args()

    MANIFEST = Path(args.manifest)
    if not MANIFEST.is_absolute():
        MANIFEST = PROJECT_ROOT / MANIFEST

    OUTPUT_DIR = Path(args.output_dir)
    if not OUTPUT_DIR.is_absolute():
        OUTPUT_DIR = PROJECT_ROOT / OUTPUT_DIR

    if not MANIFEST.is_file():
        raise FileNotFoundError(f"Manifest not found: {MANIFEST}")

    print("=" * 70)
    print("EXPERIMENT 1: GENOME WINDOW INVENTORY")
    print("=" * 70)

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # --------------------------------------------------------
    # Read manifest
    # --------------------------------------------------------

    with open(MANIFEST, newline="", encoding="utf-8") as f:
        samples = list(csv.DictReader(f))

    if not samples:
        raise RuntimeError(f"Manifest contains no genomes: {MANIFEST}")

    sample_ids = [s["sample_id"] for s in samples]

    if len(set(sample_ids)) != len(sample_ids):
        raise RuntimeError("Duplicate sample IDs in manifest")

    print(f"\nManifest genomes: {len(samples)}")
    print(f"Window size: {WINDOW_SIZE:,} bp")

    # --------------------------------------------------------
    # Locate FASTA files
    # --------------------------------------------------------

    genome_results = []
    contig_results = []

    used_paths = set()

    for index, sample in enumerate(samples, 1):

        sample_id = sample["sample_id"]
        label = sample["pathogenicity_label"]

        path, source = locate_fasta(sample)

        resolved_path = path.resolve()

        if resolved_path in used_paths:
            raise RuntimeError(
                f"FASTA assigned to multiple genomes: {path}"
            )

        used_paths.add(resolved_path)

        contig_count = 0
        total_length = 0
        total_acgt = 0
        total_ambiguous = 0
        total_gc = 0
        total_windows = 0
        total_remainder = 0

        for contig_index, (contig_id, sequence) in enumerate(
            read_fasta(path), 1
        ):

            stats = calculate_contig_stats(sequence)

            contig_count += 1

            total_length += stats["contig_length"]
            total_acgt += stats["acgt_bases"]
            total_ambiguous += stats["ambiguous_bases"]
            total_gc += (
                sequence.count("G") + sequence.count("C")
            )

            total_windows += stats["complete_windows"]
            total_remainder += stats["remainder_bases"]

            contig_results.append({
                "sample_id": sample_id,
                "genome_id": sample["genome_id"],
                "label": label,
                "source": source,
                "identifier": (
                    sample.get("assembly_accession", "").strip()
                    or sample_id
                ),
                "contig_index": contig_index,
                "contig_id": contig_id,
                **stats,
            })

        if contig_count == 0:
            raise RuntimeError(f"Empty FASTA: {path}")

        genome_results.append({
            "sample_id": sample_id,
            "genome_id": sample["genome_id"],
            "label": label,
            "source": source,
            "identifier": (
                sample.get("assembly_accession", "").strip()
                or sample_id
            ),
            "fasta_path": str(path.relative_to(PROJECT_ROOT)),
            "contig_count": contig_count,
            "total_length": total_length,
            "acgt_bases": total_acgt,
            "ambiguous_bases": total_ambiguous,
            "ambiguity_percent": (
                100 * total_ambiguous / total_length
                if total_length else 0
            ),
            "gc_percent": (
                100 * total_gc / total_acgt
                if total_acgt else 0
            ),
            "complete_windows": total_windows,
            "remainder_bases": total_remainder,
            "bases_in_complete_windows": (
                total_windows * WINDOW_SIZE
            ),
        })

        print(
            f"[{index:3}/{len(samples)}] {sample_id} "
            f"{label} | {contig_count} contigs | "
            f"{total_windows} windows"
        )

    # --------------------------------------------------------
    # Verify every manifest genome mapped to exactly one FASTA
    # --------------------------------------------------------

    if len(used_paths) != len(samples):
        raise RuntimeError(
            f"Expected {len(samples)} unique FASTA files, "
            f"mapped {len(used_paths)}"
        )

    # --------------------------------------------------------
    # Write CSV reports
    # --------------------------------------------------------

    genome_csv = OUTPUT_DIR / "window_inventory_by_genome.csv"
    contig_csv = OUTPUT_DIR / "window_inventory_by_contig.csv"

    def write_csv(path, rows):

        if not rows:
            raise RuntimeError(f"No records to write: {path}")

        with open(path, "w", newline="", encoding="utf-8") as f:

            writer = csv.DictWriter(
                f,
                fieldnames=list(rows[0].keys())
            )

            writer.writeheader()
            writer.writerows(rows)

    write_csv(genome_csv, genome_results)
    write_csv(contig_csv, contig_results)

    # --------------------------------------------------------
    # Summary
    # --------------------------------------------------------

    total_windows = sum(
        r["complete_windows"] for r in genome_results
    )

    total_bases = sum(
        r["total_length"] for r in genome_results
    )

    total_remainder = sum(
        r["remainder_bases"] for r in genome_results
    )

    total_ambiguous = sum(
        r["ambiguous_bases"] for r in genome_results
    )

    hp_windows = sum(
        r["complete_windows"]
        for r in genome_results
        if r["label"] == "HP"
    )

    nhp_windows = sum(
        r["complete_windows"]
        for r in genome_results
        if r["label"] == "NHP"
    )

    print("\n" + "=" * 70)
    print("INVENTORY SUMMARY")
    print("=" * 70)

    print(f"Genomes:                 {len(genome_results)}")
    print(f"Contigs:                 {len(contig_results)}")
    print(f"Total sequence:          {total_bases:,} bp")
    print(f"Ambiguous bases:         {total_ambiguous:,}")
    print(f"Complete windows:        {total_windows:,}")
    print(f"HP windows:              {hp_windows:,}")
    print(f"NHP windows:             {nhp_windows:,}")
    print(f"Remainder bases:         {total_remainder:,}")

    print(
        f"Complete-window coverage: "
        f"{100 * total_windows * WINDOW_SIZE / total_bases:.2f}%"
    )

    print("\nReports written:")
    print(genome_csv)
    print(contig_csv)

    print("\nINVENTORY COMPLETE")


if __name__ == "__main__":
    main()
