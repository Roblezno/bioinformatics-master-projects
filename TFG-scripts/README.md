# TFG scripts: miPEPs and miRNAs in tomato

Scripts from my BSc in Biology final project (*Trabajo Fin de Grado*). The project studied
how treating tomato plants (cultivars Micro-Tom and MoneyMaker) with miPEPs, short peptides
encoded in primary miRNA transcripts, affects miRNA levels, growth and flowering.

The code is written in Spanish and is kept as it was during the project: these are
exploratory scripts, meant to be run interactively, not a packaged pipeline.

## Contents

### Python: sequence toolkit

A small DNA/RNA toolkit written from scratch, used to find candidate miPEP open reading
frames in miRNA precursor sequences.

| File | Description |
|---|---|
| [`bio_seq.py`](./bio_seq.py) | `bio_seq` class: sequence validation, nucleotide frequency, transcription, reverse complement, translation, restriction sites and search for ORFs between a promoter and the miRNA sequence |
| [`bio_structs.py`](./bio_structs.py) | DNA and RNA codon tables and restriction enzyme sites |
| [`main.py`](./main.py) | Example: finds the first candidate miPEP ORF in a hard-coded sequence |

### R: statistical analysis

Linear and linear mixed models (replicate as random effect) of the experimental
measurements, with checks of the model assumptions and plots.

| File | Description |
|---|---|
| [`MM156a.R`](./MM156a.R) | sly-miR156a levels by treatment in MoneyMaker. Template for the other analyses of this kind |
| [`microtom.R`](./microtom.R) | Exploration of mixed models (random intercepts, random slopes, both) for sly-miR156a and sly-miR171a in Micro-Tom |
| [`moneymakerRaizTallo.R`](./moneymakerRaizTallo.R) | Root and stem length by treatment in MoneyMaker |
| [`estadisticafloracion.R`](./estadisticafloracion.R) | Number of flowers by treatment |

## How to run

**Python** (standard library only):

```bash
python main.py
```

**R**: install the packages and run the scripts interactively, for example in RStudio:

```r
install.packages(c("readxl", "lme4", "lmerTest", "car", "tidyverse", "flexplot"))
```

## Data

The experimental data (Excel files with miRNA levels and growth and flowering measurements)
are not included in this repository.

## Notes

- Some scripts use helpers from an R Commander session (`editDataset`, `normalityTest`) and
  local file paths, so they need small changes to run elsewhere.
