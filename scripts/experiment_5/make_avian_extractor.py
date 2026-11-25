#!/usr/bin/env python3
"""
Experiment 5 - generate the avian k-mer extractor from Experiment 1's.

experiment_1/03_extract_kmer_features.py does the numerically delicate
part (canonical k-mer codes, reverse-complement folding, per-window
validity). Experiment 5 needs four behavioural changes, and rewriting
the file would risk the numerics and break comparability with
Experiment 1. So this applies targeted patches instead and writes

    scripts/experiment_5/03_extract_kmer_features_avian.py

Experiment 1's file is READ ONLY and never modified, which matters:
reproduce_on_new_machine.md marks its outputs "do NOT regenerate".

Changes:
  1. --fasta-column      read FASTA paths from the manifest instead of
                         globbing the ecoli assembly/fallback dirs
  2. --labels            accept any two label values, not just HP/NHP
  3. --positive-label    which label the summary counts as positive
  4. --max-ambiguous-bases
                         drop windows with more than N ambiguous bases
                         from the ml_ready output (0 = drop any window
                         containing an N). This is the step 02c
                         mitigation: ambiguity was the strongest single
                         metadata predictor, |AUC-0.5| = 0.129.
  5. skip build_fasta_index() when reading paths from the manifest
  6. require the fasta column instead of assembly_accession
  7. relax the hardcoded HP/NHP label check

Every default reproduces Experiment 1's behaviour exactly, so the
generated file can also run Experiment 1's commands unchanged.

Usage (from the repository root):
    python scripts/experiment_5/make_avian_extractor.py
    python scripts/experiment_5/make_avian_extractor.py --check
"""

import argparse
import sys
from pathlib import Path

SRC = Path("scripts/experiment_1/03_extract_kmer_features.py")
DST = Path("scripts/experiment_5/03_extract_kmer_features_avian.py")

HEADER = '''#!/usr/bin/env python3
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
'''

PATCHES = [
    # 1. argparse additions, inserted before parse_args().
    (
        "    args = parser.parse_args()",
        '''    parser.add_argument(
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

    args = parser.parse_args()''',
    ),

    # 2. Required columns depend on how FASTAs are resolved.
    (
        '''    required = {
        "sample_id",
        "pathogenicity_label",
        "assembly_accession"
    }''',
        '''    required = {
        "sample_id",
        "pathogenicity_label",
    }

    if args.fasta_column:
        required.add(args.fasta_column)
    else:
        required.add("assembly_accession")''',
    ),

    # 3. Label validation: parse --labels, check membership.
    (
        '''    # Validate labels.
    for row in manifest:
        label = row["pathogenicity_label"].strip()

        if label not in {"HP", "NHP"}:
            raise ValueError(
                f"Unexpected label {label!r} "
                f"for {row['sample_id']}"
            )''',
        '''    # Validate labels.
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
            )''',
    ),

    # 4. Skip the ecoli FASTA index when paths come from the manifest.
    (
        '''    # Build FASTA index.
    assembly_index, fallback_index = build_fasta_index()''',
        '''    # Build FASTA index (not needed when paths come from the manifest).
    if args.fasta_column:
        assembly_index, fallback_index = {}, {}
    else:
        assembly_index, fallback_index = build_fasta_index()''',
    ),

    # 5. Resolve the FASTA from the manifest column when asked.
    (
        '''            fasta_path = locate_fasta(
                row,
                assembly_index,
                fallback_index
            )''',
        '''            if args.fasta_column:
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
                )''',
    ),

    # 6. Positive-label counting instead of hardcoded "HP".
    (
        '''                    if label == "HP":
                        hp_windows += 1
                    else:
                        nhp_windows += 1''',
        '''                    if label == args.positive_label:
                        hp_windows += 1
                    else:
                        nhp_windows += 1''',
    ),

    # 6b. The SAME hardcoded comparison in the exclusion counter. Missed
    # on the first pass, which made the run report "HP: 0 excluded,
    # NHP: 1,439" when the per-genome log plainly showed exclusions on
    # both classes - every window fell through to the else branch.
    # Cosmetic only: the retain/exclude decision never reads the label.
    (
        '''                        if label == "HP":
                            hp_excluded += 1
                        else:
                            nhp_excluded += 1''',
        '''                        if label == args.positive_label:
                            hp_excluded += 1
                        else:
                            nhp_excluded += 1''',
    ),

    # 6c. Print the real label names in the summary, so a mismatch like
    # the one above cannot hide behind "HP"/"NHP" again. Also rename
    # "Excluded empty windows", which now covers N-containing windows.
    (
        '''    print("\\nOriginal window distribution:")
    print(f"HP:                         {hp_windows:,}")
    print(f"NHP:                        {nhp_windows:,}")''',
        '''    other_label = sorted(allowed_labels - {args.positive_label})[0]

    print("\\nOriginal window distribution:")
    print(f"{args.positive_label + ':':<28}{hp_windows:,}")
    print(f"{other_label + ':':<28}{nhp_windows:,}")''',
    ),

    (
        '''    print(f"Excluded empty windows:     {excluded_windows:,}")

    print("\\nExcluded windows by class:")
    print(f"HP:                         {hp_excluded:,}")
    print(f"NHP:                        {nhp_excluded:,}")''',
        '''    print(f"Excluded windows:           {excluded_windows:,}")
    if args.max_ambiguous_bases is not None:
        print(f"  (empty, or > {args.max_ambiguous_bases} ambiguous bases)")

    print("\\nExcluded windows by class:")
    print(f"{args.positive_label + ':':<28}{hp_excluded:,}")
    print(f"{other_label + ':':<28}{nhp_excluded:,}")''',
    ),

    # 7. The ambiguity mitigation at the ml_ready filter.
    (
        '''                    # Create ML-ready dataset.
                    if valid_count > 0 or args.keep_empty_windows:''',
        '''                    # Create ML-ready dataset.
                    keep_window = (
                        valid_count > 0 or args.keep_empty_windows
                    )

                    if args.max_ambiguous_bases is not None:
                        keep_window = keep_window and (
                            ambiguous_count
                            <= args.max_ambiguous_bases
                        )

                    if keep_window:''',
    ),
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", type=Path, default=SRC)
    ap.add_argument("--dst", type=Path, default=DST)
    ap.add_argument("--check", action="store_true",
                    help="verify patches apply; write nothing")
    args = ap.parse_args()

    if not args.src.is_file():
        print(f"source not found: {args.src}")
        print("Run this from the repository root, on a branch that has "
              "Experiment 1's scripts.")
        return 1

    text = original = args.src.read_text()
    print(f"source: {args.src} ({len(text.splitlines())} lines)")

    for i, (old, new) in enumerate(PATCHES, 1):
        n = text.count(old)
        if n != 1:
            print(f"\n  PATCH {i} FAILED: anchor found {n} times, "
                  f"expected exactly 1.")
            print("  Experiment 1's script has changed since this "
                  "generator was written.")
            print("  Anchor was:\n")
            for line in old.splitlines()[:6]:
                print(f"    |{line}")
            return 1
        text = text.replace(old, new, 1)
        print(f"  patch {i}/{len(PATCHES)} applied")

    if text == original:
        print("\n  nothing changed - refusing to write")
        return 1

    # Keep the shebang first, then the generated-file banner.
    lines = text.splitlines(keepends=True)
    body = "".join(lines[1:]) if lines and lines[0].startswith("#!") \
        else text
    out = HEADER + body

    try:
        compile(out, str(args.dst), "exec")
    except SyntaxError as e:
        print(f"\n  generated file does not compile: {e}")
        return 1
    print("  generated file compiles")

    if args.check:
        print("\n  --check: all patches apply, nothing written")
        return 0

    args.dst.parent.mkdir(parents=True, exist_ok=True)
    args.dst.write_text(out)
    print(f"\nwrote {args.dst} ({len(out.splitlines())} lines)")
    print("\nExperiment 5 (10 kb windows, N-containing windows dropped):")
    print("""
  for k in 3 4 6; do
    python scripts/experiment_5/03_extract_kmer_features_avian.py \\
        --k $k \\
        --window-size 10000 \\
        --manifest data/metadata/avian/avian_manifest_uk.csv \\
        --output-dir data/processed/experiment_5/uk \\
        --fasta-column fasta_path \\
        --labels "Infection,Asymptomatic" \\
        --positive-label Infection \\
        --max-ambiguous-bases 0
  done
""")
    print("Experiment 1's file was not modified:")
    print(f"  git diff --stat {args.src}   # should be empty")
    return 0


if __name__ == "__main__":
    sys.exit(main())