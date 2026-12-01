# Master's Degree in Bioinformatics Projects 🧬

> Code, analyses and reports from my MSc in Bioinformatics at Universitat de València.

![Last commit](https://img.shields.io/github/last-commit/Roblezno/bioinformatics-master-projects)
![License](https://img.shields.io/github/license/Roblezno/bioinformatics-master-projects)
![Repo size](https://img.shields.io/github/repo-size/Roblezno/bioinformatics-master-projects)

---

## Table of contents

- [About](#about)
- [Projects](#projects)
- [Repository structure](#repository-structure)
- [Getting started](#getting-started)
- [Project conventions](#project-conventions)
- [Data](#data)
- [Tools and technologies](#tools-and-technologies)
- [Adding a new project](#adding-a-new-project)
- [License](#license)

---

## About

Hi there! I'm Pablo, a biologist and software dev trying to fit into the bioinformatics world. This is a
personal repository where I'll be uploading the different projects I build while studying my Master's degree
in Bioinformatics at the Universitat de València (Valencia, Spain).

Projects are either in Spanish or English, depending on the task and subject. I'm not thinking of adding
a translation or unifying the language to English, but feel free to ask me if you are interested in anything
in particular. Even though the projects in this repository should be taken as university projects and ideas
and are not perfect, my point is to share my learning process and have my main tasks all together.

Projects include RNA-seq, structural bioinformatics, statistics and NGS analysis.

|                 |                                                  |
| --------------- | ------------------------------------------------ |
| **Programme**   | MSc in Bioinformatics (Máster en Bioinformática) |
| **Institution** | Universitat de València                          |
| **Author**      | Pablo Gimeno Sorribes                            |

---

## Projects

Each project lives in its own folder with its own `README.md`, code and
environment. Click a project name to open it.

**Status:** ✅ Complete · 🚧 In progress · 📝 Planned

### MSc in Bioinformatics

| #   | Project                                                    | Course                                                               | Summary                                                                                                                                     | Main tools                                                                                             | Status |
| --- | ---------------------------------------------------------- | -------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------ | ------ |
| 01  | [RNASeq statistics](./biostatistics/rnaseq-stats/)         | Biostatistics (Bioinformática Estadística)                           | Workflow for a statistical analysis of RNASeq studies                                                                                       | R (Base, Bioconductor and a few more bio-related packages)                                             | ✅     |
| 02  | [Microarray statistics](./biostatistics/microarray-stats/) | Biostatistics (Bioinformática Estadística)                           | Workflow for a statistical analysis of Microarrays studies                                                                                  | R (Base, Bioconductor and a few more bio-related packages)                                             | ✅     |
| 03  | [Structural animation](./structural-animation/)            | Structural Bioinformatics (Bioinformática Estructural)               | Simple Protein animation of conformational changes from PDB structure/chains                                                                | Python (Pymol, Biopython - Bio.PDB, pandas, matplotlib, scipy, py3dmol, jupyter), PDB                  | ✅     |
| 04  | [In silico Final Task](./rnaseq-benchmark-task/)           | In Silico Studies in Biomedicine (Estudios In Sílico en Biomedicina) | Diving into RNA-seq with a reanalysis of Obelisk-S.s in _Streptococcus sanguinis_ SK36 and benchmark of read mappers for its quantification | Bash, Python, R (SRA Toolkit, FastQC, cutadapt, HISAT2, Bowtie2, BWA, kallisto, featureCounts, DESeq2) | 🚧     |

### Master's thesis

_Currently in development, information not available until the project gets graded and published due to privacy policies_

### Before the master

| #   | Project                                 | Course                                | Summary                                                                 | Main tools   | Status |
| --- | --------------------------------------- | ------------------------------------- | ----------------------------------------------------------------------- | ------------ | ------ |
| 05  | [Biology Final Project](./TFG-scripts/) | BSc in Biology (Trabajo Fin de Grado) | Scripts and analysis conducted in my final project of my Biology Degree | R and Python | ✅     |

---

## Repository structure

```text
bioinformatics-master-projects/
├── README.md                ← you are here
├── LICENSE                  # MIT
├── biostatistics/           # Bioinformática Estadística (course folder)
│   ├── README.md
│   ├── environment.yml      # Shared conda environment for both projects
│   ├── environment-installation-guide.qmd
│   ├── microarray-stats/    # 02 · GSE30335: QC, RMA and limma
│   └── rnaseq-stats/        # 01 · PRJNA1451864: STAR, edgeR and gene-set analysis
├── rnaseq-benchmark-task/   # 04 · Obelisk-S.s RNA-seq reanalysis and mapper benchmark
│   ├── README.md
│   ├── environment.yml
│   ├── config/              # Sample sheet
│   ├── resources/           # Obelisk sequence, published values, IGV screenshots
│   ├── scripts/             # Numbered pipeline steps and helpers
│   ├── docs/                # Plan, lab notebook and answered doubts (Spanish)
│   ├── data/                # Downloaded data (not versioned)
│   └── results/             # Generated results (not versioned)
├── structural-animation/    # 03 · PyMOL animation of conformational changes
│   ├── README.md
│   └── ...
└── TFG-scripts/             # 05 · BSc in Biology final project scripts
    ├── README.md
    └── ...
```

The numbers match the [Projects](#projects) table. Each project has its own
`README.md` with its data, methods and how to run it.

---

## Getting started

Clone the repository:

```bash
git clone https://github.com/Roblezno/bioinformatics-master-projects.git
cd bioinformatics-master-projects
```

Projects are **self-contained**: each one has its own dependencies and
instructions. Go into the project folder and follow its `README.md`.

Most projects ship an environment file (conda since that's what I work with), for example:

```bash
# Conda / Mamba
conda env create -f [project-folder]/environment.yml
```

---

## Data

Raw and large data files are **not** stored in this repository. Each project's
`README.md` explains where its data comes from and how to obtain it
(e.g. accession numbers from [GEO](https://www.ncbi.nlm.nih.gov/geo/),
[SRA](https://www.ncbi.nlm.nih.gov/sra), [ENA](https://www.ebi.ac.uk/ena/browser/),
[PDB](https://www.rcsb.org/), or course-provided datasets).

- Only small example or processed files are committed.
- No patient or otherwise sensitive data is ever committed.

---

## Tools and technologies

| Category                            | Tools                                                                                                                                                          |
| ----------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Languages                           | R, Python, Bash                                                                                                                                                |
| Reads, alignment and quantification | SRA Toolkit, FastQC, MultiQC, cutadapt, seqtk, STAR, HISAT2, Bowtie2, BWA, kallisto, featureCounts (Subread), RSeQC, samtools                                  |
| Expression analysis (Bioconductor)  | limma, edgeR, DESeq2, tximport, affy, arrayQualityMetrics, GEOquery, SummarizedExperiment, GenomicAlignments, AnnotationDbi, EnrichmentBrowser, ReportingTools |
| Statistics                          | tami, genefilter, lme4, lmerTest, car, flexplot                                                                                                                |
| Structural bioinformatics           | PyMOL, Biopython (Bio.PDB), py3Dmol                                                                                                                            |
| Python libraries                    | pandas, NumPy, SciPy, pysam, Biopython                                                                                                                         |
| Visualization                       | ggplot2, matplotlib, geneplotter, IGV                                                                                                                          |
| Data sources                        | GEO, SRA / ENA, Ensembl, NCBI GenBank, RCSB PDB, GO, KEGG                                                                                                      |
| Environments and reports            | Conda / Mamba, Quarto, Jupyter                                                                                                                                 |

---

## Adding a new project

1. Create a kebab-case folder following the [project conventions](#project-conventions)
   (inside its course folder if the course has several projects).
2. Add its `README.md` and an environment file.
3. Check that no raw, large or sensitive data is staged.
4. Add a row to the [Projects](#projects) table and update the
   [repository structure](#repository-structure).

---

## License

The code in this repository is released under the [MIT License](./LICENSE).

> **Note:** This work was produced as part of a Master's degree in Bioinformatics at Universitat de València and is
> shared as a portfolio. If you are currently taking these courses, please follow
> your institution's academic integrity policy.

Third-party datasets and course materials keep their original licenses.
