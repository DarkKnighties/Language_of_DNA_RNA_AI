#!/usr/bin/env bash
# Experiment 5, step 01c - fetch the avian E. coli assemblies.
#
# Source: Mageiros et al. 2021, Nat Commun 12:765
#         Figshare doi 10.6084/m9.figshare.12011811
#
# ~2.98 GB across six tars, plus TableS1.xlsx. Flat archives of
# '<Identifier>_<Isolate_name>.fas' files (the authors' own SPAdes
# 3.10.0 assemblies).
#
# Resumable and idempotent: re-run after an interruption and wget picks
# up where it stopped; files that already match their md5 are skipped.
#
# Run from the repository root:
#     bash scripts/experiment_5/01c_fetch_assemblies.sh
#
# Disk: ~3 GB of tars + ~2.8 GB extracted. Delete the tars afterwards
# if space is tight (see the hint at the end).

set -uo pipefail

RAW_DIR="data/raw/avian/figshare"
OUT_DIR="data/genomes/avian/assemblies"
BASE="https://ndownloader.figshare.com/files"

if [[ ! -d .git && ! -d scripts ]]; then
    echo "Run this from the repository root." >&2
    exit 1
fi

mkdir -p "$RAW_DIR" "$OUT_DIR"

# figshare_file_id  md5  filename
FILES=(
  "22084773 6ec4f3959d574188cdd4c3d5c6b85e44 Mageiros_etal_APEC_contigs1.tar"
  "22086105 d1f2211a10428c46e1a90ed60b3cbe47 Mageiros_etal_APEC_contigs2.tar"
  "22086117 8e9fd015e6055e59d8f10b8a097d1c22 Mageiros_etal_APEC_contigs3.tar"
  "22086114 5f484eda85573ebb50588164ffe1e138 Mageiros_etal_APEC_contigs4.tar"
  "22086129 1c24a301f06c33c527514fbd5c57b4f7 Mageiros_etal_APEC_contigs5.tar"
  "22086126 76b106d7ae75ad26e8330f3abea3566c Mageiros_etal_APEC_contigs6.tar"
  "22086132 1a697bec9d4306b06c2226d42d59c378 TableS1.xlsx"
)

check_md5 () {   # path expected_md5 -> 0 if match
    local path="$1" want="$2"
    [[ -f "$path" ]] || return 1
    local got
    got="$(md5sum "$path" | awk '{print $1}')"
    [[ "$got" == "$want" ]]
}

echo "=== downloading to $RAW_DIR ==="
fail=0
for entry in "${FILES[@]}"; do
    read -r fid md5 name <<< "$entry"
    dest="$RAW_DIR/$name"

    if check_md5 "$dest" "$md5"; then
        echo "[ok, cached]  $name"
        continue
    fi

    echo "[fetching]    $name"
    # -c resumes a partial file; retries cover a flaky connection.
    if ! wget -c --tries=5 --timeout=60 --progress=dot:giga \
              -O "$dest" "$BASE/$fid"; then
        echo "  !! download failed: $name (re-run to resume)" >&2
        fail=1
        continue
    fi

    if check_md5 "$dest" "$md5"; then
        echo "[md5 ok]      $name"
    else
        echo "  !! md5 MISMATCH for $name" >&2
        echo "     expected $md5" >&2
        echo "     got      $(md5sum "$dest" | awk '{print $1}')" >&2
        echo "     delete the file and re-run" >&2
        fail=1
    fi
done

if [[ "$fail" -ne 0 ]]; then
    echo
    echo "Some files are missing or corrupt - not extracting. Re-run." >&2
    exit 1
fi

echo
echo "=== extracting to $OUT_DIR ==="
for entry in "${FILES[@]}"; do
    read -r fid md5 name <<< "$entry"
    [[ "$name" == *.tar ]] || continue
    echo "[extracting]  $name"
    # The archives are flat .fas files. --no-same-owner because the tars
    # record www-data; -k so a re-run does not clobber existing files.
    tar -xf "$RAW_DIR/$name" -C "$OUT_DIR" --no-same-owner -k 2>/dev/null
done

n_fas="$(find "$OUT_DIR" -maxdepth 1 -name '*.fas' | wc -l)"
echo
echo "=== done ==="
echo "assemblies in $OUT_DIR: $n_fas"
echo "expected ~568 (the full collection; the cohort filter comes next)"
du -sh "$OUT_DIR" "$RAW_DIR" 2>/dev/null

cat <<'EOF'

Next:
  python scripts/experiment_5/01d_build_manifest.py

Disk hint: once the manifest reports a good match rate, the tars in
data/raw/avian/figshare/ are no longer needed:
  rm data/raw/avian/figshare/*.tar
EOF
