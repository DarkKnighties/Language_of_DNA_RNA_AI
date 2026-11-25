#!/usr/bin/env python3
# ======================================================================
# GENERATED FILE - do not edit by hand.
#
# Produced by scripts/experiment_5/make_avian_extractor.py from
# scripts/experiment_1/03_extract_kmer_features.py.
#
# Experiment 5 adaptations (all defaults reproduce Experiment 1):
#   --fasta-column           FASTA paths from the manifest
#   --labels                 any two label values
#   --positive-label         which label the summary counts as positive
#   --max-ambiguous-bases    drop N-containing windows from ml_ready
#
# Regenerate with:
#   python scripts/experiment_5/make_avian_extractor.py
# ======================================================================

#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path

import numpy as np


# =========================================================
# CONFIGURATION
# =========================================================

PROJECT_ROOT = Path(__file__).resolve().parents[2]

DEFAULT_MANIFEST = (
    PROJECT_ROOT / "data/metadata/ecoli/genome_manifest.csv"
)

ASSEMBLY_DIR = (
    PROJECT_ROOT / "data/genomes/ecoli/assemblies/ncbi_dataset/data"
)

FALLBACK_DIR = (
    PROJECT_ROOT / "data/genomes/ecoli/fallback"
)

DEFAULT_OUTPUT_DIR = (
    PROJECT_ROOT / "data/processed/experiment_1"
)

DEFAULT_WINDOW_SIZE = 100_000

BASE_TO_INT = np.full(256, 255, dtype=np.uint8)

for base, value in {
    "A": 0,
    "C": 1,
    "G": 2,
    "T": 3,
}.items():
    BASE_TO_INT[ord(base)] = value


# =========================================================
# FASTA HANDLING
# =========================================================

def read_fasta(path):
    """Yield individual contigs from a FASTA file."""

    header = None
    sequence_parts = []

    with path.open("r") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence_parts)

                header = line[1:]
                sequence_parts = []

            else:
                sequence_parts.append(line.upper())

    if header is not None:
        yield header, "".join(sequence_parts)


def build_fasta_index():
    """Build FASTA lookup dictionaries once."""

    assembly_index = {}
    fallback_index = {}

    for path in ASSEMBLY_DIR.rglob("*_genomic.fna"):
        accession = path.parent.name
        assembly_index[accession] = path

    for path in FALLBACK_DIR.glob("*.fna"):
        fallback_index[path.stem] = path

    return assembly_index, fallback_index


def locate_fasta(row, assembly_index, fallback_index):

    accession = row.get("assembly_accession", "").strip()
    sample_id = row["sample_id"].strip()

    if accession and accession in assembly_index:
        return assembly_index[accession]

    if sample_id in fallback_index:
        return fallback_index[sample_id]

    raise FileNotFoundError(
        f"No FASTA found for {sample_id} "
        f"(assembly accession: {accession})"
    )


# =========================================================
# CANONICAL K-MER VOCABULARY
# =========================================================

def reverse_complement_code(code, k):
    """Calculate the integer code of a reverse-complement k-mer."""

    result = 0

    for _ in range(k):
        base = code & 3
        complement = 3 - base

        result = (result << 2) | complement
        code >>= 2

    return result


def decode_kmer(code, k):
    """Convert an integer k-mer code back to DNA letters."""

    chars = []

    for shift in range(k - 1, -1, -1):
        value = (int(code) >> (2 * shift)) & 3
        chars.append("ACGT"[value])

    return "".join(chars)


def build_vocabulary(k):
    """
    Generate all canonical k-mers.

    A k-mer and its reverse complement share one feature.
    """

    total_codes = 4 ** k

    codes = np.arange(total_codes, dtype=np.uint32)

    reverse_complements = np.empty(
        total_codes,
        dtype=np.uint32
    )

    for code in range(total_codes):
        reverse_complements[code] = reverse_complement_code(
            int(code), k
        )

    canonical_codes = np.minimum(
        codes,
        reverse_complements
    )

    unique_codes = np.unique(canonical_codes)

    code_to_column = np.full(
        total_codes,
        -1,
        dtype=np.int32
    )

    for column, code in enumerate(unique_codes):
        code_to_column[code] = column

    feature_names = [
        "kmer_" + decode_kmer(code, k)
        for code in unique_codes
    ]

    return (
        reverse_complements,
        code_to_column,
        feature_names
    )


# =========================================================
# K-MER FEATURE EXTRACTION
# =========================================================

def extract_features(
    sequence,
    k,
    code_to_column,
    reverse_complements,
    n_features
):
    """
    Calculate normalized canonical k-mer frequencies.

    Ambiguous bases invalidate every k-mer spanning them.
    No k-mer is formed across an ambiguous position.

    Returns:
        frequencies
        valid_kmer_count
        ambiguous_base_count
    """

    encoded = BASE_TO_INT[
        np.frombuffer(
            sequence.encode("ascii"),
            dtype=np.uint8
        )
    ]

    n_positions = len(encoded) - k + 1

    ambiguous_base_count = int(
        np.count_nonzero(encoded >= 4)
    )

    if n_positions <= 0:
        return (
            np.zeros(n_features),
            0,
            ambiguous_base_count
        )

    codes = np.zeros(
        n_positions,
        dtype=np.uint32
    )

    valid = np.ones(
        n_positions,
        dtype=bool
    )

    for offset in range(k):

        bases = encoded[
            offset:offset + n_positions
        ]

        valid &= bases < 4

        codes = (
            (codes << 2) |
            (bases & 3)
        )

    valid_codes = codes[valid]

    valid_count = len(valid_codes)

    # No usable DNA k-mers in this window.
    if valid_count == 0:
        return (
            np.zeros(n_features),
            0,
            ambiguous_base_count
        )

    # Canonicalize reverse-complement pairs.
    canonical = np.minimum(
        valid_codes,
        reverse_complements[valid_codes]
    )

    columns = code_to_column[canonical]

    counts = np.bincount(
        columns,
        minlength=n_features
    )

    frequencies = (
        counts.astype(np.float64) / valid_count
    )

    return (
        frequencies,
        valid_count,
        ambiguous_base_count
    )


# =========================================================
# MAIN PIPELINE
# =========================================================

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Extract canonical DNA k-mer frequencies "
            "from non-overlapping genomic windows."
        )
    )

    parser.add_argument(
        "--k",
        type=int,
        required=True,
        help="K-mer length, e.g. 3, 4 or 6."
    )

    parser.add_argument(
        "--window-size",
        type=int,
        default=DEFAULT_WINDOW_SIZE,
        help="Window size in bp. Default: 100000."
    )

    parser.add_argument(
        "--manifest",
        type=Path,
        default=DEFAULT_MANIFEST
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR
    )

    parser.add_argument(
        "--keep-empty-windows",
        action="store_true",
        help=(
            "Include zero-valid-k-mer windows in the "
            "ML-ready output. Excluded by default."
        )
    )

    parser.add_argument(
        "--fasta-column",
        default=None,
        help=(
            "Manifest column holding each genome's FASTA path, e.g. "
            "fasta_path. When given, FASTAs are read from there and the "
            "ecoli assembly/fallback directories are not consulted."
        )
    )

    parser.add_argument(
        "--labels",
        default="HP,NHP",
        help=(
            "The two permitted values of pathogenicity_label, comma "
            "separated. Default: HP,NHP (Experiment 1)."
        )
    )

    parser.add_argument(
        "--positive-label",
        default="HP",
        help=(
            "Which label the summary counts as positive. Must be one of "
            "--labels. Default: HP."
        )
    )

    parser.add_argument(
        "--max-ambiguous-bases",
        type=int,
        default=None,
        help=(
            "Drop windows carrying more than this many ambiguous bases "
            "from the ml_ready output. 0 drops any window containing an "
            "N. Default: no limit (Experiment 1 behaviour)."
        )
    )

    args = parser.parse_args()

    k = args.k
    window_size = args.window_size

    if not 1 <= k <= 8:
        parser.error("k must be between 1 and 8.")

    if window_size < k:
        parser.error("Window size must be at least k.")

    if not args.manifest.exists():
        raise FileNotFoundError(args.manifest)

    args.output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    # Output files.
    full_output = (
        args.output_dir / f"kmer_features_k{k}.csv"
    )

    ml_output = (
        args.output_dir / f"kmer_features_k{k}_ml_ready.csv"
    )

    print("=" * 70)
    print("EXPERIMENT 1: K-MER FEATURE EXTRACTION")
    print("=" * 70)

    print(f"K-mer length:       {k}")
    print(f"Window size:        {window_size:,} bp")

    # Build vocabulary.
    (
        reverse_complements,
        code_to_column,
        feature_names
    ) = build_vocabulary(k)

    n_features = len(feature_names)

    print(f"Canonical features: {n_features:,}")

    # Read manifest.
    with args.manifest.open(
        newline="",
        encoding="utf-8"
    ) as handle:

        reader = csv.DictReader(handle)
        manifest = list(reader)

    if not manifest:
        raise ValueError("Manifest contains no genomes.")

    required = {
        "sample_id",
        "pathogenicity_label",
    }

    if args.fasta_column:
        required.add(args.fasta_column)
    else:
        required.add("assembly_accession")

    missing = required - set(manifest[0].keys())

    if missing:
        raise ValueError(
            f"Manifest missing columns: {sorted(missing)}"
        )

    sample_ids = [
        row["sample_id"].strip()
        for row in manifest
    ]

    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError("Duplicate sample IDs in manifest.")

    # Validate labels.
    allowed_labels = {
        part.strip()
        for part in args.labels.split(",")
        if part.strip()
    }

    if len(allowed_labels) != 2:
        raise ValueError(
            f"--labels needs exactly two distinct values, got "
            f"{sorted(allowed_labels)}"
        )

    if args.positive_label not in allowed_labels:
        raise ValueError(
            f"--positive-label {args.positive_label!r} is not one of "
            f"{sorted(allowed_labels)}"
        )

    for row in manifest:
        label = row["pathogenicity_label"].strip()

        if label not in allowed_labels:
            raise ValueError(
                f"Unexpected label {label!r} "
                f"for {row['sample_id']} "
                f"(allowed: {sorted(allowed_labels)})"
            )

    # Build FASTA index (not needed when paths come from the manifest).
    if args.fasta_column:
        assembly_index, fallback_index = {}, {}
    else:
        assembly_index, fallback_index = build_fasta_index()

    print(f"Manifest genomes:   {len(manifest)}")
    print("Starting extraction...\n")

    metadata_columns = [
        "window_id",
        "sample_id",
        "pathogenicity_label",
        "genome_id",
        "contig_index",
        "contig_id",
        "start_position",
        "end_position",
        "window_length",
        "valid_kmer_count",
        "ambiguous_base_count",
    ]

    header = metadata_columns + feature_names

    # Overall statistics.
    total_windows = 0
    retained_windows = 0
    excluded_windows = 0

    hp_windows = 0
    nhp_windows = 0

    hp_excluded = 0
    nhp_excluded = 0

    total_valid_kmers = 0
    total_ambiguous_bases = 0

    # Write both datasets simultaneously.
    with (
        full_output.open("w", newline="", encoding="utf-8") as full_handle,
        ml_output.open("w", newline="", encoding="utf-8") as ml_handle
    ):

        full_writer = csv.writer(full_handle)
        ml_writer = csv.writer(ml_handle)

        full_writer.writerow(header)
        ml_writer.writerow(header)

        for genome_number, row in enumerate(
            manifest,
            start=1
        ):

            sample_id = row["sample_id"].strip()
            label = row["pathogenicity_label"].strip()
            genome_id = row.get("genome_id", "").strip()

            if args.fasta_column:
                fasta_path = Path(row[args.fasta_column].strip())

                if not fasta_path.is_absolute():
                    fasta_path = PROJECT_ROOT / fasta_path

                if not fasta_path.is_file():
                    raise FileNotFoundError(
                        f"{sample_id}: FASTA not found at {fasta_path}"
                    )
            else:
                fasta_path = locate_fasta(
                    row,
                    assembly_index,
                    fallback_index
                )

            genome_windows = 0
            genome_excluded = 0

            for contig_index, (
                contig_header,
                sequence
            ) in enumerate(
                read_fasta(fasta_path),
                start=1
            ):

                contig_id = contig_header.split()[0]

                # Non-overlapping windows within each contig.
                for start in range(
                    0,
                    len(sequence),
                    window_size
                ):

                    window = sequence[
                        start:start + window_size
                    ]

                    # Ignore incomplete contig tails.
                    if len(window) != window_size:
                        continue

                    (
                        frequencies,
                        valid_count,
                        ambiguous_count
                    ) = extract_features(
                        window,
                        k,
                        code_to_column,
                        reverse_complements,
                        n_features
                    )

                    window_number = (
                        start // window_size + 1
                    )

                    window_id = (
                        f"{sample_id}_C{contig_index:03d}_"
                        f"W{window_number:03d}"
                    )

                    metadata = [
                        window_id,
                        sample_id,
                        label,
                        genome_id,
                        contig_index,
                        contig_id,
                        start + 1,
                        start + window_size,
                        len(window),
                        valid_count,
                        ambiguous_count,
                    ]

                    output_row = (
                        metadata + frequencies.tolist()
                    )

                    # Always preserve every complete window.
                    full_writer.writerow(output_row)

                    total_windows += 1
                    genome_windows += 1

                    total_valid_kmers += valid_count
                    total_ambiguous_bases += ambiguous_count

                    if label == args.positive_label:
                        hp_windows += 1
                    else:
                        nhp_windows += 1

                    # Create ML-ready dataset.
                    keep_window = (
                        valid_count > 0 or args.keep_empty_windows
                    )

                    if args.max_ambiguous_bases is not None:
                        keep_window = keep_window and (
                            ambiguous_count
                            <= args.max_ambiguous_bases
                        )

                    if keep_window:

                        ml_writer.writerow(output_row)

                        retained_windows += 1

                    else:

                        excluded_windows += 1
                        genome_excluded += 1

                        if label == "HP":
                            hp_excluded += 1
                        else:
                            nhp_excluded += 1

            print(
                f"[{genome_number:3}/{len(manifest)}] "
                f"{sample_id} {label} | "
                f"{genome_windows} windows | "
                f"{genome_excluded} excluded"
            )

    # =====================================================
    # SUMMARY
    # =====================================================

    print("\n" + "=" * 70)
    print("EXTRACTION SUMMARY")
    print("=" * 70)

    print(f"Genomes processed:          {len(manifest):,}")
    print(f"Complete windows:           {total_windows:,}")
    print(f"Canonical features/window:  {n_features:,}")

    print("\nOriginal window distribution:")
    print(f"HP:                         {hp_windows:,}")
    print(f"NHP:                        {nhp_windows:,}")

    print("\nML-ready dataset:")
    print(f"Retained windows:           {retained_windows:,}")
    print(f"Excluded empty windows:     {excluded_windows:,}")

    print("\nExcluded windows by class:")
    print(f"HP:                         {hp_excluded:,}")
    print(f"NHP:                        {nhp_excluded:,}")

    print("\nSequence statistics:")
    print(f"Valid k-mers counted:       {total_valid_kmers:,}")
    print(f"Ambiguous base positions:   {total_ambiguous_bases:,}")

    print("\nOutput files:")
    print(f"Complete dataset:\n{full_output}")
    print(f"\nML-ready dataset:\n{ml_output}")

    print("\nEXTRACTION COMPLETE")


if __name__ == "__main__":
    main()
