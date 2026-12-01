#!/usr/bin/env bash
# Step 02: download the 27 RNA-seq runs of PRJNA1129866 from NCBI SRA.
#
# For each run of config/samples_A.tsv:
#   prefetch       downloads the run in SRA format (data/sra/<run>/<run>.sra)
#   fasterq-dump   converts it into two FASTQ files, one per read of the pair
#   gzip           compresses them (data/raw/<run>_1.fastq.gz, <run>_2.fastq.gz)
# A run whose read 2 file already exists is skipped, so the script can be
# re-run if the download stops.
#
# Usage (inside the obelisk-sk36 environment):
#   THREADS=8 bash scripts/02_download.sh
set -euo pipefail
cd "$(dirname "$0")/.."

THREADS="${THREADS:-8}"
SRADIR="data/sra"
OUTDIR="data/raw"

mkdir -p "$SRADIR" "$OUTDIR"

for run in $(tail -n +2 config/samples_A.tsv | cut -f1); do
    if [[ -f "$OUTDIR/${run}_2.fastq.gz" ]]; then
        echo "$run already downloaded"
        continue
    fi
    echo "Downloading $run"
    prefetch --output-directory "$SRADIR" "$run"
    fasterq-dump --split-3 --force --threads "$THREADS" --outdir "$OUTDIR" "$SRADIR/$run/$run.sra"
    gzip -f "$OUTDIR/${run}_1.fastq" "$OUTDIR/${run}_2.fastq"
done
echo "Done"
