# RNA-seq statistics: PRJNA1451864

Statistical workflow for an RNA-seq study: from SRA reads to a count matrix, differential
expression with edgeR and gene-set analysis. Part of the course
*Bioinformática Estadística* ([course folder](../)). The notebooks are written in Spanish.

## Objective

Build an annotated count matrix for a public human RNA-seq experiment, test which genes
change between induced and uninduced samples, and find which biological processes and
pathways those genes belong to.

## Data

**SRA BioProject PRJNA1451864**, GEO series
[GSE327684](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327684). Human samples for
several target genes (for example ASH1L, CHD8 and KMT5B), each in *Induced* and *Uninduced*
conditions with three replicates.

Phenotype variables used in the analysis:

| Variable | Levels |
|---|---|
| `type` | `control` (uninduced), `treatment` (induced) |
| `target_gene` | Target gene of each sample group |
| `replicate` | R1, R2, R3 |

Only the first sequencing run of each GSM sample is kept, to drop technical replicates.
NRXN1 is removed because it has no uninduced controls.

Reads, BAM files and R objects are not versioned. The first notebook downloads and
processes them.

## Methods

### 1. Data preparation ([`data-prep-QC-prjna1451864.qmd`](./data-prep-QC-prjna1451864.qmd))

- Bash pipeline that downloads the GRCh38 genome and annotation (Ensembl release 110),
  builds a STAR index and processes each sample:
  `prefetch` → `fastq-dump` → STAR → `samtools sort`.
- Count matrix with `GenomicAlignments::summarizeOverlaps` over exons grouped by gene.
- Phenotype data from the SraRunTable and the GEO sample titles.
- Gene annotation (SYMBOL, ENTREZID) with `org.Hs.eg.db`.
- Final `SummarizedExperiment` saved as `.rda`.

### 2. Differential expression ([`diffexp-edgeR.qmd`](./diffexp-edgeR.qmd))

- `DGEList`, filtering of lowly expressed genes by CPM and estimation of a common dispersion.
- Classic analysis: `exactTest` of `treatment` vs `control`.
- GLM with `type`, `target_gene` and `replicate` as covariates, tested with `glmLRT`.
- Statistical and biological interpretation of each contrast.
- Results and the gene universe saved for task 5.

### 3. Gene-set analysis ([`gene-groups-ORA.qmd`](./gene-groups-ORA.qmd))

Uses the results of this project **and** of the
[microarray project](../microarray-stats/).

- GO and KEGG gene-set collections for *Homo sapiens* (KEGG via `EnrichmentBrowser`).
- Over-representation analysis with `tami::overRepresentation()`.
- Self-contained and competitive gene-set tests with `tami::GeneSetTest()`.
- Tables of the significant groups with links to GO and KEGG.

## How to run

1. Set up the R environment as described in the [course README](../README.md#environment).
   The alignment step also needs STAR and the SRA Toolkit.
2. Run the data-preparation notebook interactively. The download and alignment steps are
   not evaluated on render (`eval: false`), and they need a lot of disk space and RAM for
   the STAR index.
3. Render the analysis notebooks in order with Quarto:

   ```bash
   quarto render diffexp-edgeR.qmd
   quarto render gene-groups-ORA.qmd
   ```

   `gene-groups-ORA.qmd` also needs the outputs of the
   [microarray differential expression](../microarray-stats/gse30335-differential-expression.qmd).

## Outputs

- Annotated `SummarizedExperiment` with counts, phenotype and gene data (`.rda`).
- Differential expression tables for `type`, `target_gene` and `replicate`, and the gene
  universe (`.csv`, `.rds`).
- HTML reports with ORA and gene-set test results for both datasets.

## Tools

Bash, SRA Toolkit, STAR, samtools, R, Bioconductor (`Rsamtools`, `GenomicAlignments`,
`SummarizedExperiment`, `GEOquery`, `org.Hs.eg.db`, `edgeR`, `EnrichmentBrowser`), `tami`,
Quarto.
