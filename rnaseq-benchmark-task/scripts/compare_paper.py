#!/usr/bin/env python3
"""Compare our obelisk metrics with the ones published by Zheludev et al. (2024).

Mean +- SD of the 3 ObP1 replicates of each preparation
(results/obelisk/metrics.tsv, step 05) next to the published values
(resources/zheludev2024_values.tsv), with the ratio ours / published.
  -> results/compare/metrics_vs_paper.tsv

Usage (called by scripts/07_compare.sh):
    python scripts/compare_paper.py
"""

from pathlib import Path

import pandas as pd

METRICS = "results/obelisk/metrics.tsv"
PUBLISHED = "resources/zheludev2024_values.tsv"
PREPS = ["totalRNA", "rRNAdep", "RNaseR"]
OUTDIR = Path("results/compare")

OUTDIR.mkdir(parents=True, exist_ok=True)

metrics = pd.read_csv(METRICS, sep="\t")
obp1 = metrics[metrics["strain"] == "ObP1"]
rows = []
for prep in PREPS:
    for metric in ["pct_obelisk", "pct_rrna", "pct_antisense"]:
        values = obp1.loc[obp1["prep"] == prep, metric]
        rows.append({"prep": prep, "metric": metric,
                     "mean": values.mean(), "sd": values.std()})  # sample SD (n - 1)
ours = pd.DataFrame(rows)

published = pd.read_csv(PUBLISHED, sep="\t")[["prep", "metric", "mean", "sd"]]
table = ours.merge(published, on=["prep", "metric"], suffixes=("_ours", "_paper"))
table["ratio"] = table["mean_ours"] / table["mean_paper"]
table = table.round(2)
table.to_csv(OUTDIR / "metrics_vs_paper.tsv", sep="\t", index=False)
print(table.to_string(index=False))
