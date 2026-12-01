# Biostatistics (Bioinformática Estadística)

Coursework for *Bioinformática Estadística* (MSc in Bioinformatics, Universitat de València).
It covers the statistical analysis of gene expression data from two public studies, one
microarray and one RNA-seq, from raw data to differential expression and gene-set analysis.

The notebooks are Quarto documents written in Spanish.

## Projects

| Project | Dataset | Contents |
|---|---|---|
| [Microarray statistics](./microarray-stats/) | GEO [GSE30335](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30335) | ExpressionSet, QC, RMA normalisation, t-tests and limma |
| [RNA-seq statistics](./rnaseq-stats/) | SRA PRJNA1451864 / GEO GSE327684 | STAR alignment, SummarizedExperiment, edgeR, ORA and gene-set tests |

## Course tasks

The notebooks follow the course assignments. Later tasks load the objects saved by earlier
ones, so run them in this order:

| Task | Notebook | Topic |
|---|---|---|
| 1 | [`microarray-stats/data-prep-QC-gse30335.qmd`](./microarray-stats/data-prep-QC-gse30335.qmd) | Build, QC and annotate an `ExpressionSet` |
| 2 | [`rnaseq-stats/data-prep-QC-prjna1451864.qmd`](./rnaseq-stats/data-prep-QC-prjna1451864.qmd) | Align reads and build an annotated `SummarizedExperiment` |
| 3 | [`microarray-stats/gse30335-differential-expression.qmd`](./microarray-stats/gse30335-differential-expression.qmd) | Differential expression in microarrays |
| 4 | [`rnaseq-stats/diffexp-edgeR.qmd`](./rnaseq-stats/diffexp-edgeR.qmd) | Differential expression in RNA-seq with edgeR |
| 5 | [`rnaseq-stats/gene-groups-ORA.qmd`](./rnaseq-stats/gene-groups-ORA.qmd) | Over-representation and gene-set tests on both datasets |

## Environment

There are two ways to set up R and Bioconductor:

- **`environment.yml`**: a conda environment (`bioest`) with R 4.5 and the core
  Bioconductor packages.

  ```bash
  conda env create -f environment.yml
  conda activate bioest
  ```

- **[`environment-installation-guide.qmd`](./environment-installation-guide.qmd)** (Spanish):
  a step-by-step guide that installs the full package set used across the course.

The notebooks also need [STAR](https://github.com/alexdobin/STAR) for the alignment step
in task 2, [Quarto](https://quarto.org/) to render them, and `tami`, the course's companion
R package.

## Data

Data are not versioned. The notebooks download them from GEO and SRA and read and write
intermediate objects in local folders next to the projects:

```text
biostatistics/
├── datasets/          # Downloaded data and saved R objects (.rda / .rds / .csv)
│   ├── GSE30335/
│   ├── PRJNA1451864/
│   └── hsa_go.rda     # GO gene sets for Homo sapiens, used in task 5
└── outputs/           # QC reports, figures and HTML reports
```
