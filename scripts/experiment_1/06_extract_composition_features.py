
#!/usr/bin/env python3

"""
Experiment 1: Extract nucleotide-composition features.

Uses the same:
- Genome manifests
- FASTA contig boundaries
- Non-overlapping 100 kb windows
- Ambiguous-base handling

No window crosses a contig boundary.
"""

from pathlib import Path
from collections import Counter

import pandas as pd


# --------------------------------------------------
# Configuration
# --------------------------------------------------

ROOT = Path(__file__).resolve().parents[2]

MANIFEST_DIR = ROOT / "data/metadata/ecoli/experiment_1"

ASSEMBLY_DIR = ROOT / "data/genomes/ecoli/assemblies"
FALLBACK_DIR = ROOT / "data/genomes/ecoli/fallback"

OUTPUT_DIR = ROOT / "data/processed/experiment_1"

WINDOW_SIZE = 100_000
VALID_BASES = set("ACGT")


# --------------------------------------------------
# FASTA parser
# --------------------------------------------------

def read_fasta(path):

    header = None
    chunks = []

    with open(path, "r", encoding="utf-8") as handle:

        for line in handle:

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
                        f"Sequence before FASTA header: {path}"
                    )

                chunks.append(line)

    if header is not None:
        yield header.split()[0], "".join(chunks).upper()


# --------------------------------------------------
# Locate FASTA files
# --------------------------------------------------

def build_accession_index():

    index = {}

    for path in ASSEMBLY_DIR.rglob("*_genomic.fna"):

        accession = path.parent.name

        if accession in index:
            raise RuntimeError(
                f"Duplicate assembly accession: {accession}"
            )

        index[accession] = path

    return index


def locate_fasta(sample, accession_index):

    accession = str(
        sample.get("assembly_accession", "")
    ).strip()

    sample_id = sample["sample_id"]

    if accession and accession.lower() != "nan":

        if accession not in accession_index:
            raise FileNotFoundError(
                f"No assembly FASTA found for {sample_id}: {accession}"
            )

        return accession_index[accession]

    fallback = FALLBACK_DIR / f"{sample_id}.fna"

    if not fallback.is_file():
        raise FileNotFoundError(
            f"Fallback FASTA not found: {fallback}"
        )

    return fallback


# --------------------------------------------------
# Extract features from one window
# --------------------------------------------------

def calculate_composition(sequence):

    counts = Counter(sequence)

    length = len(sequence)

    valid_count = sum(
        counts[base] for base in VALID_BASES
    )

    ambiguous_count = length - valid_count

    if valid_count == 0:
        return None

    return {
        "A_freq": counts["A"] / valid_count,
        "C_freq": counts["C"] / valid_count,
        "G_freq": counts["G"] / valid_count,
        "T_freq": counts["T"] / valid_count,
        "ambiguous_fraction": ambiguous_count / length,
        "valid_base_count": valid_count,
        "ambiguous_base_count": ambiguous_count,
    }


# --------------------------------------------------
# Process one manifest
# --------------------------------------------------

def process_manifest(split, accession_index):

    manifest_path = MANIFEST_DIR / f"{split}_manifest.csv"

    if not manifest_path.is_file():
        raise FileNotFoundError(manifest_path)

    manifest = pd.read_csv(
        manifest_path,
        dtype={"sample_id": str}
    )

    required = {
        "sample_id",
        "pathogenicity_label",
        "assembly_accession"
    }

    missing = required - set(manifest.columns)

    if missing:
        raise ValueError(
            f"Manifest missing columns: {sorted(missing)}"
        )

    records = []

    print(f"\nProcessing {split} genomes: {len(manifest)}")

    for genome_number, (_, sample) in enumerate(
        manifest.iterrows(), start=1
    ):

        sample_id = sample["sample_id"]
        label = sample["pathogenicity_label"]

        fasta_path = locate_fasta(
            sample, accession_index
        )

        window_count = 0

        for contig_index, (contig_id, sequence) in enumerate(
            read_fasta(fasta_path), start=1
        ):

            # Each contig is partitioned independently.
            for start in range(
                0,
                len(sequence) - WINDOW_SIZE + 1,
                WINDOW_SIZE
            ):

                window = sequence[
                    start:start + WINDOW_SIZE
                ]

                features = calculate_composition(window)

                # Match the k-mer ML-ready policy:
                # exclude windows containing no valid bases.
                if features is None:
                    continue

                window_number = (
                    start // WINDOW_SIZE
                ) + 1

                window_id = (
                    f"{sample_id}_C{contig_index:03d}"
                    f"_W{window_number:03d}"
                )

                records.append({
                    "window_id": window_id,
                    "sample_id": sample_id,
                    "pathogenicity_label": label,
                    "genome_id": sample.get("genome_id", ""),
                    "contig_index": contig_index,
                    "contig_id": contig_id,
                    "start_position": start,
                    "end_position": start + WINDOW_SIZE,
                    "window_length": WINDOW_SIZE,
                    **features
                })

                window_count += 1

        print(
            f"  [{genome_number}/{len(manifest)}] "
            f"{sample_id}: {window_count} usable windows",
            flush=True
        )

    result = pd.DataFrame(records)

    if result.empty:
        raise RuntimeError(f"No windows extracted for {split}")

    if result["window_id"].duplicated().any():
        raise RuntimeError("Duplicate window IDs generated.")

    output_path = (
        OUTPUT_DIR / split / "composition_features.csv"
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)

    result.to_csv(output_path, index=False)

    print(f"\n{split.upper()} SUMMARY")
    print(f"Windows: {len(result)}")
    print(f"Genomes: {result['sample_id'].nunique()}")
    print(f"Features saved: {output_path}")


# --------------------------------------------------
# Main
# --------------------------------------------------

def main():

    print("=" * 65)
    print("EXPERIMENT 1: NUCLEOTIDE COMPOSITION EXTRACTION")
    print("=" * 65)

    accession_index = build_accession_index()

    print(
        f"Indexed assembly FASTAs: {len(accession_index)}"
    )

    process_manifest("train", accession_index)
    process_manifest("test", accession_index)

    print("\nCOMPOSITION FEATURE EXTRACTION COMPLETE.")


if __name__ == "__main__":
    main()
