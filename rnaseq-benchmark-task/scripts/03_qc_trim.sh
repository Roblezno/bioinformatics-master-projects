#!/usr/bin/env bash
# Step 03: quality control and trimming of the reads.
#
# 1. FastQC on the raw reads, summarised with MultiQC.
# 2. Cutadapt on every read pair. The options were chosen from the raw FastQC
#    report (SMART-Seq Total RNA Mid Input library, MiSeq):
#      -u 3                    remove the first 3 nt of read 1: the GGG added by
#                              template switching
#      -a/-A AGATCGGAAGAGC     Illumina adapter at the 3' end of read 1 / read 2
#      -q 20                   trim 3' ends with Phred quality < 20 (both reads)
#      --minimum-length 20     discard the pair if either read ends up < 20 nt
# 3. FastQC on the trimmed reads, summarised with MultiQC together with the
#    Cutadapt logs.
#
# Outputs:
#   data/trimmed/<run>_{1,2}.fastq.gz    trimmed reads
#   results/qc/multiqc_raw.html          FastQC of the raw reads
#   results/qc/multiqc_trimmed.html      FastQC of the trimmed reads + Cutadapt
#   results/qc/multiqc_*_plots/          the MultiQC plots as PNG, SVG and PDF (--export)
#
# Usage (inside the obelisk-sk36 environment):
#   THREADS=8 bash scripts/03_qc_trim.sh
set -euo pipefail
cd "$(dirname "$0")/.."

THREADS="${THREADS:-8}"
RAW="data/raw"
TRIMMED="data/trimmed"
QC="results/qc"

mkdir -p "$TRIMMED" "$QC/fastqc_raw" "$QC/fastqc_trimmed" "$QC/cutadapt"

echo "FastQC on the raw reads"
fastqc --quiet --threads "$THREADS" --outdir "$QC/fastqc_raw" "$RAW"/*.fastq.gz
multiqc --force --quiet --export --filename multiqc_raw --outdir "$QC" "$QC/fastqc_raw"

for run in $(tail -n +2 config/samples_A.tsv | cut -f1); do
    echo "Cutadapt on $run"
    cutadapt -u 3 -a AGATCGGAAGAGC -A AGATCGGAAGAGC -q 20 --minimum-length 20 \
        --cores "$THREADS" \
        -o "$TRIMMED/${run}_1.fastq.gz" -p "$TRIMMED/${run}_2.fastq.gz" \
        "$RAW/${run}_1.fastq.gz" "$RAW/${run}_2.fastq.gz" \
        > "$QC/cutadapt/$run.log"
done

echo "FastQC on the trimmed reads"
fastqc --quiet --threads "$THREADS" --outdir "$QC/fastqc_trimmed" "$TRIMMED"/*.fastq.gz
multiqc --force --quiet --export --filename multiqc_trimmed --outdir "$QC" "$QC/fastqc_trimmed" "$QC/cutadapt"
echo "Done"
