#!/usr/bin/env python3
"""Obelisk metrics and coverage from the BAM files of step 04 (pysam).

Each fragment (read pair) is counted once, through the primary alignment of
its read 1. Multi-mapping fragments (such as rRNA) are counted too, at the
place HISAT2 chose as primary.

1. Metrics per run -> results/obelisk/metrics.tsv
     pct_obelisk    fragments on the obelisk / mapped fragments
     pct_rrna       fragments on the 12 rRNA genes / mapped fragments
     pct_antisense  antisense obelisk fragments / obelisk fragments
   Strand (stranded library, read 1 on the RNA strand, step 04): read 1 on
   the + strand = sense (the Oblin-1 strand), on the - strand = antisense.

2. Coverage of the obelisk contig in the 9 ObP1 runs, per strand: number of
   reads (both mates) covering each position.
     results/obelisk/coverage.tsv   one column per run and strand
     results/obelisk/coverage.png   one panel per preparation, the 3 replicates
                                    added up, log scale

Usage (called by scripts/05_count.sh):
    python scripts/obelisk_metrics.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pysam

SAMPLES = "config/samples_A.tsv"
GENES = "data/ref/genes.tsv"
BAM = "data/bam/{}.bam"
OUTDIR = Path("results/obelisk")
OBELISK = "Obelisk_000003"
OBELISK_LENGTH = 1167  # 1137 nt + the 30 nt extension

OUTDIR.mkdir(parents=True, exist_ok=True)
samples = pd.read_csv(SAMPLES, sep="\t")
genes = pd.read_csv(GENES, sep="\t")
rrna = genes[genes["biotype"] == "rRNA"]
rrna = list(zip(rrna["start"] - 1, rrna["end"]))  # 0-based, end excluded


def on_rrna(read):
    return any(read.reference_start < end and read.reference_end > start for start, end in rrna)


# --- 1. Metrics per run ---------------------------------------------------------
rows = []
for run in samples["run"]:
    print("Metrics of", run)
    fragments = mapped = sense = antisense = rrna_fragments = 0
    with pysam.AlignmentFile(BAM.format(run)) as bam:
        for read in bam.fetch(until_eof=True):
            if not read.is_read1 or read.is_secondary or read.is_supplementary:
                continue
            fragments += 1
            if read.is_unmapped:
                continue
            mapped += 1
            if read.reference_name == OBELISK:
                if read.is_reverse:
                    antisense += 1
                else:
                    sense += 1
            elif on_rrna(read):
                rrna_fragments += 1
    rows.append({"run": run, "fragments": fragments, "mapped": mapped,
                 "obelisk_sense": sense, "obelisk_antisense": antisense, "rrna": rrna_fragments})

metrics = samples[["run", "sample", "strain", "prep"]].merge(pd.DataFrame(rows), on="run")
obelisk = metrics["obelisk_sense"] + metrics["obelisk_antisense"]
metrics["pct_obelisk"] = (100 * obelisk / metrics["mapped"]).round(3)
metrics["pct_rrna"] = (100 * metrics["rrna"] / metrics["mapped"]).round(2)
metrics["pct_antisense"] = (100 * metrics["obelisk_antisense"] / obelisk).round(2)
metrics.to_csv(OUTDIR / "metrics.tsv", sep="\t", index=False)

# --- 2. Coverage of the obelisk in ObP1 -------------------------------------------
# Read 1 on the - strand or read 2 on the + strand -> antisense fragment.
coverage = pd.DataFrame({"position": np.arange(1, OBELISK_LENGTH + 1)})
for run in samples.loc[samples["strain"] == "ObP1", "run"]:
    print("Coverage of", run)
    depth = {"sense": np.zeros(OBELISK_LENGTH, int), "antisense": np.zeros(OBELISK_LENGTH, int)}
    with pysam.AlignmentFile(BAM.format(run)) as bam:
        for read in bam.fetch(OBELISK):
            if read.is_secondary or read.is_supplementary:
                continue
            strand = "antisense" if read.is_reverse == read.is_read1 else "sense"
            for start, end in read.get_blocks():
                depth[strand][start:end] += 1
    coverage[run + "_sense"] = depth["sense"]
    coverage[run + "_antisense"] = depth["antisense"]
coverage.to_csv(OUTDIR / "coverage.tsv", sep="\t", index=False)

preps = ["totalRNA", "rRNAdep", "RNaseR"]
fig, axes = plt.subplots(len(preps), 1, figsize=(8, 8), sharex=True)
for ax, prep in zip(axes, preps):
    runs = samples.loc[(samples["strain"] == "ObP1") & (samples["prep"] == prep), "run"]
    for strand in ["antisense", "sense"]:
        ax.plot(coverage["position"], coverage[[r + "_" + strand for r in runs]].sum(axis=1), label=strand)
    ax.set_yscale("log")
    ax.set_title("ObP1, " + prep)
    ax.set_ylabel("Reads")
    ax.legend()
axes[-1].set_xlabel("Position on the obelisk contig (nt)")
fig.tight_layout()
fig.savefig(OUTDIR / "coverage.png", dpi=150)

print(metrics.to_string())
