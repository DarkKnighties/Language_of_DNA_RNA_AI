# Setup — rebuilding the data on a new machine

Everything lives on `main` in this repo (no experiment branches any more). Run every command
from the repository root. Genomes are **not** in Git (~505 MB E. coli + ~2.8 GB avian), so a fresh
clone can read every committed result but needs the downloads below to re-run the models.

> Windows users: run inside WSL Ubuntu. Smart App Control blocks the pandas/Biopython DLLs on native Windows.

## 0. Environment

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
pip install torch --index-url https://download.pytorch.org/whl/cu128   # or plain `pip install torch` for CPU
python -c "import torch; print(torch.cuda.is_available())"
```

Optional tools (only to re-run lineage steps): `mash` 2.x, `ezclermont==0.7.0`, `ncbi-datasets-cli` — see `requirements.txt`.

## What Git already gives you — do NOT regenerate

These are the reference copies. Re-running the scripts that made them could silently change them.

| File(s) | Made by (don't re-run) | Part |
|---|---|---|
| `data/metadata/ecoli/ecoli_100_manifest.csv`, `ecoli_hp_50.csv`, `ecoli_nhp_50.csv`, `genome_manifest.csv` | `01_data/select_ecoli.py` | 1 |
| `data/metadata/ecoli/assembly_accessions.txt`, `genbank_fallback.csv` | `02_download/prepare_ecoli_download.py` | 1 |
| `data/metadata/ecoli/experiment_1/{train,test}_manifest.csv` | `experiment_1/01_split_ecoli_train_test.py` | 1 |
| `data/metadata/ecoli/experiment_1/cv_folds.csv` | `experiment_1/04_create_cv_folds.py` | 1 |
| `data/processed/experiment_1/{train,test}/window_inventory_by_*.csv` | `experiment_1/02_window_inventory.py` | 1 |
| `analysis/experiment_2/lineage/phylogroups.csv`, `mash_distance_matrix.csv`, `lineage_table.csv` | `experiment_2/03_lineage_audit.py` | 2 |
| `data/metadata/avian/avian_manifest*.csv` | `experiment_5/01d_build_manifest.py` | 5 |

The window inventories store `fasta_path` relative to the repo root, so genomes must land in exactly the folders below.

## 1. E. coli genomes (Parts 1–4)

```bash
# 1a. 92 NCBI assemblies
mkdir -p data/genomes/ecoli/assemblies
datasets download genome accession \
    --inputfile data/metadata/ecoli/assembly_accessions.txt \
    --include genome --filename data/genomes/ecoli/ecoli_assemblies.zip
unzip -o data/genomes/ecoli/ecoli_assemblies.zip -d data/genomes/ecoli/assemblies
rm data/genomes/ecoli/ecoli_assemblies.zip

# 1b. 8 GenBank fallback genomes
export NCBI_EMAIL="you@example.com"
python scripts/02_download/download_ecoli_fallback.py

# 1c. check: expect "100/100 genomes found"
python - <<'EOF'
import pandas as pd, os
paths = pd.concat(pd.read_csv(f"data/processed/experiment_1/{s}/window_inventory_by_genome.csv")
                  for s in ["train", "test"])["fasta_path"]
missing = [p for p in paths if not os.path.exists(p)]
print(f"{len(paths) - len(missing)}/{len(paths)} genomes found")
EOF
```

## 2. BacSPaD table (only `01_data/*`, Part 2 step 05)

Download `Genomes_labeled.csv` from BacSPaD → `data/raw/bacspad/Genomes_labeled.csv`.

## 3. Other-species genomes (Part 4 step 08, Part 3 V5 check)

See `docs/EXPERIMENT_4.md` → "Genomes for step 08". Six NCBI reference genomes into `data/genomes/other/`.

## 4. Avian genomes (Part 5)

```bash
bash scripts/experiment_5/01c_fetch_assemblies.sh     # Figshare, resumable, md5-verified, ~3 GB
```

Supplementary xlsx files go in `data/raw/avian/` (URLs in `docs/EXPERIMENT_5.md`).

## Dependency order between parts

```
Part 1 (genomes, splits, windows, Exp 1 features)
  ├── Part 2 (needs Exp 1 features + manifests)
  ├── Part 3 (needs genomes + Exp 1 split)  ──┐
  │                                           ├── Part 4 (needs Exp 3 ladder data + CNN models + Exp 2 lineage table)
  │                                           └── Part 3's Task 6 checks need Part 4's transformer outputs
  └── Part 5 (reuses Exp 1's extractor via make_avian_extractor.py; own avian data)
```

Each part's guide in `docs/team/` lists the exact run commands for that part.
