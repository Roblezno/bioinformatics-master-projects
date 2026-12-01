#!/usr/bin/env bash
# Step 07: compare our obelisk metrics with the ones published by Zheludev et al. (2024).
#
# scripts/compare_paper.py puts the obelisk metrics of ObP1 (mean +- SD per
# preparation, step 05) next to the published values, with the ratio
# ours / published.
#
# Output:
#   results/compare/metrics_vs_paper.tsv   our obelisk metrics against the paper
#
# Usage (inside the obelisk-sk36 environment):
#   bash scripts/07_compare.sh
set -euo pipefail
cd "$(dirname "$0")/.."

echo "Comparison with Zheludev et al. (2024)"
python scripts/compare_paper.py
echo "Done"
