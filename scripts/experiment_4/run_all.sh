#!/usr/bin/env bash
# Experiment 4: run every step in order from the repository root. Stops at the first error.
# Usage: bash scripts/experiment_4/run_all.sh            (step 08 runs only if data/genomes/other/*.fna exist)
set -euo pipefail
S=scripts/experiment_4
mkdir -p analysis/experiment_4
LOG=analysis/experiment_4/run_all.log
echo "Experiment 4 run started $(date)" | tee "$LOG"
python $S/lang_common.py --selftest 2>&1 | tee -a "$LOG"
for step in 01_build_corpus 02_word_statistics 03_embeddings 04_transformer 05_representation_grid \
            06_visualize_space 07_interpret; do
  echo "=== $step  $(date +%H:%M:%S)" | tee -a "$LOG"
  python $S/$step.py 2>&1 | tee -a "$LOG"
done
if ls data/genomes/other/*.fna >/dev/null 2>&1; then
  echo "=== 08_unseen_genomes  $(date +%H:%M:%S)" | tee -a "$LOG"
  python $S/08_unseen_genomes.py --fasta data/genomes/other/*.fna 2>&1 | tee -a "$LOG"
else
  echo "=== 08 skipped: no FASTA files in data/genomes/other/ (see docs/EXPERIMENT_4.md)" | tee -a "$LOG"
fi
python $S/09_ai_prompt.py 2>&1 | tee -a "$LOG"
echo "Finished $(date). Reports: analysis/experiment_4/*/report.md" | tee -a "$LOG"
