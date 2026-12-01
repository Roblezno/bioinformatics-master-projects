# In Silico Studies in Biomedicine Task: RNAseq and Benchmarking

What did I do? Well, just 2 basic projects: an RNA-seq analysis, just to get the hang of it with circular
sequences and a fairly new bio-entity, and a simple benchmarking on the same RNA-seq samples for checking
different tools in the same context.

Pipeline built with plain scripting, no framework or pipeline
manager was used. I've been using Nextflow for several months but I wanted to see how to handle
a pipeline using the most basic structure. It is not bulletproof, and I have not tested it much, the scripts
worked and I don't expect them to be doing so perfectly in other systems without some tinkering.

- **A. Reanalysis of Zheludev et al. (2024)** (BioProject PRJNA1129866, 27 runs): ObP1 (with the
  obelisk), ObN1 (without it) and medium-only controls, three replicates each, in three RNA
  preparations (total RNA, rRNA-depleted, RNaseR-treated). Do the obelisk abundance, its antisense
  strand bias and "only the obelisk is differentially expressed" hold with a different pipeline?
- **B. Mapper benchmark**: four ways of writing the circular obelisk in the reference (R0–R3) ×
  five mapping configurations (BWA-MEM, Bowtie2 end-to-end, Bowtie2 `--local`, HISAT2 and
  kallisto), on the same 27 runs.

## Environment

```bash
mamba env create -f environment.yml
mamba activate obelisk-sk36
```

## Layout

```
config/      sample sheet: samples_A.tsv (run, sample, strain, replicate, prep, read count)
resources/   obelisk sequence, values published by Zheludev et al., IGV screenshots
scripts/     numbered scripts are the steps, in order; the others are helpers
data/        downloaded reads, references, BAM files (about 28 GB, can be regenerated)
results/     tables and figures
docs/        plan, lab notebook and answered doubts (in Spanish)
```

- `resources/obelisk_000003.fasta` is Obelisk_000003 (1137 nt), taken from the supplementary
  table `mmc2.xlsx` of Zheludev et al. (2024). Its Oblin-1 ORF lies on the + strand, which
  defines the obelisk _sense_ strand.
- `resources/zheludev2024_values.tsv` holds the obelisk metrics published by Zheludev et al.
  (2024), with the figure or page each value comes from (used by step 07).
- `resources/igv/` has IGV screenshots of the obelisk contig: the ObP1-A run of each preparation
  and one ObN1 run as a negative control.

## Steps

Run the steps in order, from the project root, inside the `obelisk-sk36` environment, e.g.
`THREADS=8 bash scripts/04_map.sh`. Each step reads the outputs of the previous ones. `THREADS`
(default 8) sets the threads of steps 02–05 and 08.

| Step | Script             | What it does                                                                         | Main outputs                                                                                      |
| ---- | ------------------ | ------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------- |
| 01   | `01_references.sh` | SK36 genome (CP000387.1) + obelisk extended by 30 nt: reference and annotation files | `data/ref/`                                                                                       |
| 02   | `02_download.sh`   | download the 27 runs from SRA                                                        | `data/raw/<run>_{1,2}.fastq.gz`                                                                   |
| 03   | `03_qc_trim.sh`    | FastQC, Cutadapt, FastQC again, MultiQC                                              | `data/trimmed/`, `results/qc/multiqc_*.html`                                                      |
| 04   | `04_map.sh`        | HISAT2 mapping and library strandedness (RSeQC)                                      | `data/bam/`, `results/mapping/multiqc_mapping.html`                                               |
| 05   | `05_count.sh`      | featureCounts, obelisk metrics and coverage (pysam)                                  | `results/counts/featureCounts.txt`, `results/obelisk/metrics.tsv`, `results/obelisk/coverage.png` |
| 06   | `06_de.sh`         | differential expression ObP1 vs ObN1, one analysis per preparation (DESeq2)          | `results/de/summary.tsv`, `results/de/<prep>.tsv`, `results/de/volcano.png`                       |
| 07   | `07_compare.sh`    | our obelisk metrics next to the published ones                                       | `results/compare/metrics_vs_paper.tsv`                                                            |
| 08   | `08_benchmark.sh`  | mapper benchmark: 4 references × 5 mappers × 27 runs                                 | `results/benchmark/summary.tsv`, `results/benchmark/obelisk_table.tsv`, `results/benchmark/*.png` |

Each script starts with a comment that explains its options and lists all its outputs.

## Helper scripts

| Script                 | Called by | What it does                                                                                                                                                                              |
| ---------------------- | --------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `build_references.py`  | 01, 08    | genome + obelisk FASTA, featureCounts and RSeQC annotation, kallisto transcripts and a gene table; the obelisk extension is an argument (R0 0 nt, R1 30 nt, R2 77 nt, R3 dimer = 1137 nt) |
| `obelisk_metrics.py`   | 05        | % obelisk, % rRNA and % antisense per run; obelisk coverage per strand in the ObP1 runs                                                                                                   |
| `deseq2.R`             | 06        | DESeq2 `~ strain` per preparation, volcano plot and a control PCA                                                                                                                         |
| `compare_paper.py`     | 07        | mean ± SD of the 3 ObP1 replicates next to the published values                                                                                                                           |
| `benchmark_metrics.py` | 08        | obelisk and junction-crossing fragments, run time and peak memory; table and figures                                                                                                      |
