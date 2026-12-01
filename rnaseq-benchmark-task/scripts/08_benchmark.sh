#!/usr/bin/env bash
# Step 08: mapper benchmark on every run of config/samples_A.tsv (27 runs).
#
# The obelisk is circular, but mappers work on linear sequences. Four ways of
# writing it in the reference, always next to the SK36 genome (so host reads
# have their own place to go), built with scripts/build_references.py:
#   R0   linear obelisk, 1137 nt (no extension)
#   R1   + its first 30 nt appended (1167 nt; main analysis and Zheludev et al.)
#   R2   + 77 nt (1214 nt): any trimmed read (<= 78 nt) crossing the circle
#        junction fits in one piece
#   R3   dimer, two copies in a row (2274 nt)
#
# Five mappers on each reference (default settings unless stated):
#   bwa_mem         BWA-MEM
#   bowtie2_e2e     Bowtie2, end-to-end (the read must align from end to end)
#   bowtie2_local   Bowtie2 --local (the read ends may be soft-clipped)
#   hisat2          HISAT2 --no-spliced-alignment (as in step 04)
#   kallisto        kallisto quant --fr-stranded, on transcripts.fa (one
#                   sequence per gene + obelisk sense and antisense)
# GNU time records the run time and the peak memory of each mapper (not of
# samtools sort).
#
# Outputs:
#   data/benchmark/ref/<R>/                     reference files and indexes
#   data/benchmark/bam/<run>/<R>_<mapper>.bam   sorted alignments (+ .bai)
#   results/benchmark/kallisto/<run>/<R>/       kallisto abundance.tsv
#   results/benchmark/logs/                     index logs
#   results/benchmark/logs/<run>/               mapper logs
#   results/benchmark/time.tsv                  run, reference, mapper, seconds, peak memory (KB)
#   results/benchmark/summary.tsv               obelisk and junction fragments, time and memory
#   results/benchmark/obelisk_table.tsv         ObP1: mean obelisk fragments and % of the run maximum
#   results/benchmark/time.png                  run time per mapper (boxplot)
#   results/benchmark/memory.png                peak memory per mapper (bars)
#   results/benchmark/junction.png              % of obelisk fragments crossing the junction (bars)
# The metrics come from scripts/benchmark_metrics.py (see the script for the details).
#
# Usage (inside the obelisk-sk36 environment):
#   THREADS=8 bash scripts/08_benchmark.sh
set -euo pipefail
cd "$(dirname "$0")/.."

THREADS="${THREADS:-8}"
RUNS=$(tail -n +2 config/samples_A.tsv | cut -f1)
DATA="data/benchmark"
OUT="results/benchmark"
declare -A EXTENSION=([R0]=0 [R1]=30 [R2]=77 [R3]=1137)

mkdir -p "$DATA/bam" "$OUT/logs" "$OUT/kallisto"

# Runs a mapper under GNU time and appends "run reference mapper seconds KB" to time.tsv.
timed() {
    local run=$1 ref=$2 mapper=$3
    shift 3
    env time -q -f "$run\t$ref\t$mapper\t%e\t%M" -a -o "$OUT/time.tsv" "$@"
}

# --- 1. References and indexes ---------------------------------------------------------
for ref in R0 R1 R2 R3; do
    dir="$DATA/ref/$ref"
    echo "Reference $ref (extension ${EXTENSION[$ref]} nt)"
    python scripts/build_references.py data/ref/CP000387.1.gb resources/obelisk_000003.fasta \
        "${EXTENSION[$ref]}" "$dir"
    bwa index "$dir/sk36_obelisk.fa" 2> "$OUT/logs/${ref}_bwa_index.log"
    bowtie2-build -q --threads "$THREADS" "$dir/sk36_obelisk.fa" "$dir/bowtie2"
    hisat2-build -q -p "$THREADS" "$dir/sk36_obelisk.fa" "$dir/hisat2"
    kallisto index -i "$dir/kallisto.idx" "$dir/transcripts.fa" 2> "$OUT/logs/${ref}_kallisto_index.log"
done

# --- 2. Mapping ------------------------------------------------------------------------
printf "run\treference\tmapper\tseconds\tmax_rss_kb\n" > "$OUT/time.tsv"
for run in $RUNS; do
    read1="data/trimmed/${run}_1.fastq.gz"
    read2="data/trimmed/${run}_2.fastq.gz"
    mkdir -p "$DATA/bam/$run" "$OUT/logs/$run" "$OUT/kallisto/$run"

    for ref in R0 R1 R2 R3; do
        dir="$DATA/ref/$ref"
        bam="$DATA/bam/$run/$ref"
        log="$OUT/logs/$run/$ref"

        echo "Mapping $run on $ref"
        timed "$run" "$ref" bwa_mem bwa mem -t "$THREADS" "$dir/sk36_obelisk.fa" "$read1" "$read2" \
            2> "${log}_bwa_mem.log" | samtools sort -@ "$THREADS" -o "${bam}_bwa_mem.bam"
        timed "$run" "$ref" bowtie2_e2e bowtie2 -p "$THREADS" -x "$dir/bowtie2" -1 "$read1" -2 "$read2" \
            2> "${log}_bowtie2_e2e.log" | samtools sort -@ "$THREADS" -o "${bam}_bowtie2_e2e.bam"
        timed "$run" "$ref" bowtie2_local bowtie2 --local -p "$THREADS" -x "$dir/bowtie2" -1 "$read1" -2 "$read2" \
            2> "${log}_bowtie2_local.log" | samtools sort -@ "$THREADS" -o "${bam}_bowtie2_local.bam"
        timed "$run" "$ref" hisat2 hisat2 --no-spliced-alignment -p "$THREADS" -x "$dir/hisat2" -1 "$read1" -2 "$read2" \
            2> "${log}_hisat2.log" | samtools sort -@ "$THREADS" -o "${bam}_hisat2.bam"
        # kallisto exits with 1 when no read pseudoaligns (media controls), but still
        # writes abundance.tsv; any other error stops the script.
        timed "$run" "$ref" kallisto kallisto quant --fr-stranded -t "$THREADS" -i "$dir/kallisto.idx" \
            -o "$OUT/kallisto/$run/$ref" "$read1" "$read2" 2> "${log}_kallisto.log" \
            || grep -q "no reads pseudoaligned" "${log}_kallisto.log"
    done
done

for bam in "$DATA"/bam/*/*.bam; do
    samtools index "$bam"
done

# --- 3. Metrics ------------------------------------------------------------------------
echo "Benchmark metrics"
python scripts/benchmark_metrics.py
echo "Done"
