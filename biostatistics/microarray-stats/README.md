# Microarray statistics: GSE30335

Statistical workflow for a microarray gene expression study, from the raw CEL files to a
differential expression report. Part of the course
*Bioinformática Estadística* ([course folder](../)). The notebooks are written in Spanish.

## Objective

Compare whole-blood gene expression between two occupational groups and identify
differentially expressed genes.

## Data

**GEO [GSE30335](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30335)**:
*Genomic Signatures for Pesticide Exposure in Latino Farmworkers* (Satterwhite *et al.*).
Whole-blood expression of male Latino farmworkers, who are chronically exposed to
pesticides, compared with age- and gender-matched Latino manual workers. Platform:
Affymetrix Human Genome U133 Plus 2.0.

| Group in GEO | Level used in the analysis |
|---|---|
| Manual Worker | `control` |
| Farmworker | `treatment` |

The raw data are downloaded by the first notebook with `GEOquery` and are not versioned.

## Methods

### 1. Data preparation and QC ([`data-prep-QC-gse30335.qmd`](./data-prep-QC-gse30335.qmd))

- Download the CEL files (`getGEOSuppFiles`) and read them with `affy::ReadAffy`.
- Quality control with `arrayQualityMetrics`.
- Background correction and normalisation with RMA, checked with density plots and boxplots.
- Phenotype data from the processed GEO series (`getGEO`), renamed to a `type` factor.
- Probe annotation (ENTREZID, SYMBOL, GENENAME, ENSEMBL) with `hgu133plus2.db`,
  handling probes with multiple matches.
- Experiment metadata (MIAME) and the final `ExpressionSet` saved as `.rds`.

### 2. Differential expression ([`gse30335-differential-expression.qmd`](./gse30335-differential-expression.qmd))

- Per-gene t-tests with equal variances (`genefilter::rowttests`).
- Multiple-testing correction with Bonferroni and Benjamini-Hochberg.
- Moderated t-test with `limma` (`lmFit` + `eBayes`).
- Result tables that join the probe annotation with the test results.
- HTML report with `ReportingTools`, with links to NCBI Gene, Ensembl and GeneCards.
- Results and the gene universe saved for the gene-set analysis
  ([task 5](../rnaseq-stats/gene-groups-ORA.qmd)).

## How to run

1. Set up the R environment as described in the [course README](../README.md#environment).
2. Run the notebooks in order: data preparation first, then differential expression.
   The data-preparation notebook does not evaluate its code on render (`eval: false`),
   so run its chunks interactively once to download and build the `ExpressionSet`.
3. Render the write-ups with Quarto:

   ```bash
   quarto render gse30335-differential-expression.qmd
   ```

## Outputs

- `arrayQualityMetrics` QC report, RMA density plot and boxplot.
- Annotated, normalised `ExpressionSet` (`.rds`).
- Differential expression tables per probe and the Entrez gene universe (`.csv`, `.rds`).
- HTML differential expression report with database links.

## Tools

R, Bioconductor (`GEOquery`, `affy`, `arrayQualityMetrics`, `geneplotter`, `limma`,
`genefilter`, `AnnotationDbi`, `hgu133plus2.db`, `ReportingTools`), Quarto.
