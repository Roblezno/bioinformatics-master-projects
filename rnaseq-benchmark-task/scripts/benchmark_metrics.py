#!/usr/bin/env python3
"""Metrics of the mapper benchmark (step 08).

For each run, reference (R0-R3) and mapper:
  obelisk_fragments    fragments on the obelisk. Alignment mappers: read 1,
                       primary alignment, on the obelisk contig (as in step 05).
                       kallisto: est_counts of the obelisk sense + antisense.
  junction_fragments   fragments with a read whose primary alignment crosses
                       the circle junction, i.e. covers positions 1137 and 1138
                       of the obelisk contig. 0 by construction in R0 (the
                       contig ends at 1137); not available for kallisto.
  seconds, max_rss_mb  run time and peak memory of the mapper (time.tsv).

Obelisk table: the ObP1 runs only (ObN1 and the media controls have almost no
obelisk). The runs differ in depth and obelisk abundance, so each count is
also given as a % of the maximum of its run (the highest count of its 20
reference x mapper combinations); both are the mean of the three replicates
of each RNA prep. This is the table of the report (tbl-combinaciones).

Time figure: run time of each mapper in the ObP1 and ObN1 runs (the media
controls have almost no reads), with the four references together.

Memory figure: peak memory of each mapper in the same runs (median of its 72
executions, written on each bar).

Junction figure: junction fragments as a % of the obelisk fragments of each
ObP1 run; bars = mean of the 9 runs, error bars = range (min-max). kallisto
is left out (no alignments).

Outputs:
  results/benchmark/summary.tsv        one row per run, reference and mapper
  results/benchmark/obelisk_table.tsv  ObP1: mean obelisk fragments and % of the run maximum,
                                       per prep, reference and mapper
  results/benchmark/time.png           run time per mapper (boxplot)
  results/benchmark/memory.png         peak memory per mapper (bar chart)
  results/benchmark/junction.png       % of obelisk fragments crossing the junction (bar chart)

Usage (called by scripts/08_benchmark.sh):
    python scripts/benchmark_metrics.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import pysam

SAMPLES = "config/samples_A.tsv"
REFERENCES = ["R0", "R1", "R2", "R3"]
MAPPERS = ["bwa_mem", "bowtie2_e2e", "bowtie2_local", "hisat2"]
PREPS = ["totalRNA", "rRNAdep", "RNaseR"]
BAM = "data/benchmark/bam/{}/{}_{}.bam"
KALLISTO = "results/benchmark/kallisto/{}/{}/abundance.tsv"
OUTDIR = Path("results/benchmark")
OBELISK = "Obelisk_000003"
OBELISK_LENGTH = 1137  # the circle junction lies between positions 1137 and 1138


def count_bam(path):
    """Obelisk fragments and junction fragments in one BAM."""
    obelisk = 0
    junction = set()  # read names, so each fragment counts once
    with pysam.AlignmentFile(path) as bam:
        for read in bam.fetch(OBELISK):
            # fetch() also returns unmapped reads placed next to their mapped mate.
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.is_read1:
                obelisk += 1
            # 0-based: covers 1137 (index 1136) and 1138 (index 1137).
            if read.reference_start < OBELISK_LENGTH and read.reference_end > OBELISK_LENGTH:
                junction.add(read.query_name)
    return obelisk, len(junction)


samples = pd.read_csv(SAMPLES, sep="\t")
rows = []
for run in samples["run"]:
    print("Metrics of", run)
    for ref in REFERENCES:
        for mapper in MAPPERS:
            obelisk, junction = count_bam(BAM.format(run, ref, mapper))
            rows.append({"run": run, "reference": ref, "mapper": mapper,
                         "obelisk_fragments": obelisk, "junction_fragments": junction})

        kallisto = pd.read_csv(KALLISTO.format(run, ref), sep="\t").set_index("target_id")
        obelisk = kallisto.loc[[OBELISK, OBELISK + "_antisense"], "est_counts"].sum()
        rows.append({"run": run, "reference": ref, "mapper": "kallisto",
                     "obelisk_fragments": round(obelisk), "junction_fragments": None})

summary = samples[["run", "sample", "strain", "prep"]].merge(pd.DataFrame(rows), on="run")
time = pd.read_csv(OUTDIR / "time.tsv", sep="\t")
summary = summary.merge(time, on=["run", "reference", "mapper"])
summary["max_rss_mb"] = (summary["max_rss_kb"] / 1024).round()
summary = summary.drop(columns="max_rss_kb")
summary["junction_fragments"] = summary["junction_fragments"].astype("Int64")
summary.to_csv(OUTDIR / "summary.tsv", sep="\t", index=False)

# Obelisk table: ObP1 runs, % of the maximum of each run, mean of the 3 replicates.
obp1 = summary[summary["strain"] == "ObP1"].copy()
run_max = obp1.groupby("run")["obelisk_fragments"].transform("max")
obp1["pct_of_max"] = 100 * obp1["obelisk_fragments"] / run_max
table = obp1.groupby(["prep", "reference", "mapper"])[["obelisk_fragments", "pct_of_max"]].mean().reset_index()
table["obelisk_fragments"] = table["obelisk_fragments"].round().astype(int)
table["pct_of_max"] = table["pct_of_max"].round(1)
table.to_csv(OUTDIR / "obelisk_table.tsv", sep="\t", index=False)
for prep in PREPS:
    print("\n" + prep, "(ObP1, mean obelisk fragments and % of the run maximum)")
    print(table[table["prep"] == prep].pivot(index="reference", columns="mapper",
                                             values=["obelisk_fragments", "pct_of_max"]).to_string())

# Time figure: ObP1 and ObN1 runs, the four references together.
order = ["kallisto", "hisat2", "bwa_mem", "bowtie2_e2e", "bowtie2_local"]
labels = ["kallisto", "HISAT2", "BWA-MEM", "Bowtie2\nend-to-end", "Bowtie2\n--local"]
runs = summary[summary["strain"] != "media_control"]
plt.figure(figsize=(6, 4))
plt.boxplot([runs.loc[runs["mapper"] == m, "seconds"] for m in order], tick_labels=labels)
plt.ylabel("Run time (s)")
plt.title("18 runs (ObP1, ObN1) × 4 referencias, 8 hilos")
plt.tight_layout()
plt.savefig(OUTDIR / "time.png", dpi=150)

# Memory figure: same runs, median peak memory of each mapper.
memory = runs.groupby("mapper")["max_rss_mb"].median()[order]
print("\nPeak memory (MB, 18 runs x 4 references): median, min, max")
print(runs.groupby("mapper")["max_rss_mb"].agg(["median", "min", "max"]).loc[order].to_string())
plt.figure(figsize=(5, 3.5))
bars = plt.bar(labels, memory)
plt.bar_label(bars, fmt="%.0f MB")
plt.ylim(0, memory.max() * 1.15)  # room for the label of the tallest bar
plt.ylabel("Memoria máxima (MB)")
plt.title("18 runs (ObP1, ObN1) × 4 referencias")
plt.tight_layout()
plt.savefig(OUTDIR / "memory.png", dpi=150)

# Junction figure: ObP1 runs, % of the obelisk fragments of each run, mean and range of the 9 runs.
junction = obp1[obp1["mapper"] != "kallisto"].copy()
junction["pct_junction"] = (100 * junction["junction_fragments"] / junction["obelisk_fragments"]).astype(float)
stats = junction.groupby(["reference", "mapper"])["pct_junction"].agg(["mean", "min", "max"])
print("\nJunction fragments (% of the obelisk fragments, 9 ObP1 runs)")
print(stats.round(1).to_string())
mean = stats["mean"].unstack()[MAPPERS]
low = (stats["mean"] - stats["min"]).unstack()[MAPPERS]
high = (stats["max"] - stats["mean"]).unstack()[MAPPERS]
errors = [[low[m], high[m]] for m in MAPPERS]  # one (below, above) pair per mapper
mean.columns = ["BWA-MEM", "Bowtie2 end-to-end", "Bowtie2 --local", "HISAT2"]
ax = mean.plot.bar(yerr=errors, capsize=3, rot=0, figsize=(6, 4))
ax.set_xlabel("Referencia")
ax.set_ylabel("Fragmentos que cruzan la unión (%)")
ax.set_title("9 runs de ObP1 (media y rango)")
ax.set_ylim(0, 20)  # room for the legend above the bars
ax.legend(fontsize="small")
plt.tight_layout()
plt.savefig(OUTDIR / "junction.png", dpi=150)
