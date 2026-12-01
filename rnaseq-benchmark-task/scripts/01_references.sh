#!/usr/bin/env bash
# Step 01: reference files for the SK36 genome + Obelisk-S.s.
#
# Downloads the S. sanguinis SK36 genome (GenBank CP000387.1, sequence and
# annotation) from NCBI, builds the reference files in data/ref/ with
# scripts/build_references.py and indexes the FASTA with samtools.
#
# Usage (inside the obelisk-sk36 environment):
#   bash scripts/01_references.sh
set -euo pipefail
cd "$(dirname "$0")/.."

ACCESSION="CP000387.1"
EXTENSION=30   # nt of the obelisk start appended to its end, as in Zheludev et al. (2024)
OUTDIR="data/ref"

mkdir -p "$OUTDIR"

echo "Downloading $ACCESSION from NCBI"
curl -fsSL -o "$OUTDIR/$ACCESSION.gb" \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$ACCESSION&rettype=gbwithparts&retmode=text"

echo "Building reference files"
python scripts/build_references.py "$OUTDIR/$ACCESSION.gb" resources/obelisk_000003.fasta "$EXTENSION" "$OUTDIR"

# The .fai index lists every contig with its length (samtools and IGV use it).
samtools faidx "$OUTDIR/sk36_obelisk.fa"
cat "$OUTDIR/sk36_obelisk.fa.fai"
