#!/usr/bin/env bash
# Step 04: map the trimmed reads with HISAT2 and check the library strandedness.
#
# 1. hisat2-build indexes the reference (SK36 genome + extended obelisk).
# 2. HISAT2 maps every read pair:
#      --no-spliced-alignment   bacteria have no introns, so a spliced
#                               alignment could only be a false junction
#      --new-summary            alignment summary in the format MultiQC reads
#    The alignments are sorted by position and indexed with samtools.
# 3. RSeQC infer_experiment.py compares, on a sample of 200 000 reads, the
#    strand of each read with the strand of the host gene it falls in
#    (host_genes.bed). Only ObP1/ObN1: the media controls have too few reads.
# 4. MultiQC summarises the HISAT2 summaries and the RSeQC results.
#
# Outputs:
#   data/ref/hisat2/sk36_obelisk.*.ht2      HISAT2 index
#   data/bam/<run>.bam, <run>.bam.bai       sorted alignments
#   results/mapping/hisat2/<run>.log        HISAT2 alignment summary
#   results/mapping/rseqc/<run>.txt         infer_experiment.py result
#   results/mapping/multiqc_mapping.html    summary of both
#
# Usage (inside the obelisk-sk36 environment):
#   THREADS=8 bash scripts/04_map.sh
set -euo pipefail
cd "$(dirname "$0")/.."

THREADS="${THREADS:-8}"
REF="data/ref/sk36_obelisk.fa"
INDEX="data/ref/hisat2/sk36_obelisk"
TRIMMED="data/trimmed"
BAM="data/bam"
OUT="results/mapping"

mkdir -p data/ref/hisat2 "$BAM" "$OUT/hisat2" "$OUT/rseqc"

echo "Building the HISAT2 index"
hisat2-build --quiet -p "$THREADS" "$REF" "$INDEX"

for run in $(tail -n +2 config/samples_A.tsv | cut -f1); do
    echo "HISAT2 on $run"
    hisat2 --no-spliced-alignment --new-summary --summary-file "$OUT/hisat2/$run.log" \
        -p "$THREADS" -x "$INDEX" \
        -1 "$TRIMMED/${run}_1.fastq.gz" -2 "$TRIMMED/${run}_2.fastq.gz" \
        | samtools sort -@ "$THREADS" -o "$BAM/$run.bam"
    samtools index "$BAM/$run.bam"
done

# Column 3 of the sample sheet is the strain.
for run in $(tail -n +2 config/samples_A.tsv | awk '$3 != "media_control" {print $1}'); do
    echo "infer_experiment.py on $run"
    infer_experiment.py -r data/ref/host_genes.bed -i "$BAM/$run.bam" > "$OUT/rseqc/$run.txt"
done

multiqc --force --quiet --export --filename multiqc_mapping --outdir "$OUT" "$OUT/hisat2" "$OUT/rseqc"
echo "Done"
