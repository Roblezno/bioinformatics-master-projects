#!/usr/bin/env bash
# Step 05: count the fragments of each gene and measure the obelisk.
#
# 1. featureCounts counts, in the 27 BAM files of step 04, the fragments that
#    fall in each feature of annotation.saf (host genes + obelisk sense and
#    antisense):
#      -p --countReadPairs   paired-end library: count fragments (read pairs),
#                            not single reads
#      -s 1                  stranded: read 1 lies on the strand of the feature
#                            (infer_experiment.py, step 04)
#    Everything else is left at the default: multi-mapping fragments (such as
#    rRNA, with 4 identical operons) and fragments that overlap two features
#    are not counted.
# 2. MultiQC plots the featureCounts summary, with each run renamed as
#    "<prep> <sample>" (e.g. "totalRNA ObP1-A") so the bars show the RNA
#    preparation. Note: in this summary a multi-mapping fragment counts once
#    per alignment, so the multi-mapping share of the plot is inflated.
# 3. scripts/obelisk_metrics.py (pysam) measures, per run, the % of obelisk
#    and rRNA fragments and the antisense % of the obelisk, and draws the
#    obelisk coverage per strand in ObP1 (see the script for the details).
#
# Outputs:
#   results/counts/featureCounts.txt            fragments per feature and run
#   results/counts/featureCounts.txt.summary    assigned / unassigned groups per run
#   results/counts/sample_names.tsv             run -> "<prep> <sample>" for MultiQC
#   results/counts/multiqc_counts.html          summary as a plot
#   results/obelisk/metrics.tsv                 obelisk and rRNA metrics per run
#   results/obelisk/coverage.tsv, coverage.png  obelisk coverage per strand (ObP1)
#
# Usage (inside the obelisk-sk36 environment):
#   THREADS=8 bash scripts/05_count.sh
set -euo pipefail
cd "$(dirname "$0")/.."

THREADS="${THREADS:-8}"
OUT="results/counts"

mkdir -p "$OUT"

# BAM files in the order of the sample sheet.
bams=$(tail -n +2 config/samples_A.tsv | cut -f1 | sed 's|^\(.*\)$|data/bam/\1.bam|')

echo "featureCounts on the 27 BAM files"
featureCounts -F SAF -a data/ref/annotation.saf -p --countReadPairs -s 1 -T "$THREADS" \
    -o "$OUT/featureCounts.txt" $bams

# Sample sheet columns: 1 run, 2 sample (e.g. ObP1-A_totalRNA), 5 prep.
tail -n +2 config/samples_A.tsv | awk -F'\t' '{split($2, s, "_"); print $1 "\t" $5 " " s[1]}' > "$OUT/sample_names.tsv"
multiqc --force --quiet --export --filename multiqc_counts --outdir "$OUT" \
    --replace-names "$OUT/sample_names.tsv" "$OUT/featureCounts.txt.summary"

echo "Obelisk metrics and coverage"
python scripts/obelisk_metrics.py
echo "Done"
