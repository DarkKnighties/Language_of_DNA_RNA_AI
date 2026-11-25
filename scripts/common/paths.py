from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]

DATA = PROJECT_ROOT / "data"
RAW = DATA / "raw"
GENOMES = DATA / "genomes"
METADATA = DATA / "metadata"
PROCESSED = DATA / "processed"

ECOLI_GENOMES = GENOMES / "ecoli"
ECOLI_METADATA = METADATA / "ecoli"

ANALYSIS = PROJECT_ROOT / "analysis"
ECOLI_ANALYSIS = ANALYSIS / "ecoli"