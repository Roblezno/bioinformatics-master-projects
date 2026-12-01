#!/usr/bin/env bash
# Step 06: differential expression ObP1 vs ObN1 with DESeq2.
#
# scripts/deseq2.R takes the featureCounts table of step 05, removes the 12
# rRNA genes, adds up the obelisk sense and antisense rows, and runs DESeq2
# (~ strain, ObN1 as the reference) once per RNA preparation (total RNA,
# rRNA-depleted, RNaseR), with the 6 ObP1 and ObN1 runs of that preparation.
# Significant = adjusted p-value < 0.05. It also draws a PCA and a volcano
# plot, one panel per preparation. See the R script for the details.
#
# Outputs:
#   results/de/<prep>.tsv     all genes, sorted by adjusted p-value
#   results/de/summary.tsv    per preparation: tested genes, DE genes, obelisk row
#   results/de/pca.png        PCA, one panel per preparation
#   results/de/volcano.png    volcano plot, one panel per preparation
#
# Usage (inside the obelisk-sk36 environment):
#   bash scripts/06_de.sh
set -euo pipefail
cd "$(dirname "$0")/.."

echo "DESeq2 per RNA preparation"
Rscript scripts/deseq2.R
echo "Done"
