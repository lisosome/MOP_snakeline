# MOP-Snakeline

A Snakemake workflow for cohort-scale structural variant (SV) calling, wrapping [MOPline](https://github.com/stat-lab/MOPline) to orchestrate nine complementary SV callers, followed by joint genotyping, SMC-based re-genotyping, and population-frequency annotation.

Designed to run on a SLURM HPC cluster using Singularity/Apptainer containers, HPC environment modules, and conda environments.

---

## Table of Contents

- [Overview](#overview)
- [SV Calling Tools](#sv-calling-tools)
- [Pipeline Modes](#pipeline-modes)
- [Prerequisites](#prerequisites)
- [Repository Layout](#repository-layout)
- [Setup](#setup)
  - [1. Clone the repository](#1-clone-the-repository)
  - [2. Prepare the Singularity image](#2-prepare-the-singularity-image)
  - [3. Prepare the sample manifest](#3-prepare-the-sample-manifest)
  - [4. Edit the configuration file](#4-edit-the-configuration-file)
- [Configuration Reference](#configuration-reference)
- [Running the Pipeline](#running-the-pipeline)
  - [BATCH mode — per-sample SV calling](#batch-mode--per-sample-sv-calling)
  - [JOINT mode — joint calling and annotation](#joint-mode--joint-calling-and-annotation)
- [Output Structure](#output-structure)
- [Resource Requirements](#resource-requirements)
- [References](#references)

---

## Overview

MOP-Snakeline operates in two sequential modes:

```
BAM / CRAM files
      │
      ▼
┌─────────────┐
│  BATCH mode │  ← run once per cohort, processes samples in parallel
│  (9 tools)  │
└──────┬──────┘
       │  per-sample VCFs
       ▼
┌──────────────┐
│  JOINT mode  │  ← run after all BATCH jobs complete
│  HC or LC    │
└──────┬───────┘
       │
       ├── Merge + coverage annotation
       ├── Joint calling (MOPline)
       ├── SMC re-genotyping
       └── Annotation (MOPline + SVAFotate + CADD-SV)
```

The two modes are controlled by `pipe_mode` in the config file (`BATCH` or `JOINT`). They must be run separately.

---

## SV Calling Tools

BATCH mode runs all nine callers on every sample in parallel. Each caller targets different SV classes and evidence types, improving sensitivity when results are later merged.

| Tool | SV types | Evidence |
|---|---|---|
| [DELLY](https://github.com/dellytools/delly) | DEL, DUP, INV | Paired-end, split-read |
| [Manta](https://github.com/Illumina/manta) | DEL, DUP, INS, INV, BND | Paired-end, split-read |
| [Lumpy](https://github.com/arq5x/lumpy-sv) | DEL, DUP, INV | Paired-end, split-read |
| [CNVnator](https://github.com/abyzovlab/CNVnator) | DEL, DUP | Read depth |
| [inGAP-sv](http://ingap.sourceforge.net) | DEL, INS, INV | Paired-end |
| [MATCHCLIPS](https://github.com/stat-lab/MOPline) | DEL, INS | Soft-clip |
| [Whamg](https://github.com/zeeev/wham) | DEL, DUP, INV, INS | Paired-end |
| [SoftSV](https://sourceforge.net/projects/softsv/) | DEL, DUP, INV, INS | Soft-clip, paired-end |
| [MELT](https://melt.igs.umaryland.edu) | MEI (ALU, LINE1, SVA, HERVK) | Mobile element |

---

## Pipeline Modes

### BATCH mode (`pipe_mode: "BATCH"`)

Processes each sample independently:

1. **BAM preparation** — converts CRAM→BAM if needed, applies `fixmate`, coordinate-sorts, and indexes.
2. **Chromosome splitting** — splits the processed BAM by chromosome (chr1–22, X, Y) for tools that require it.
3. **SV calling** — runs all nine tools in parallel. Per-chromosome outputs are concatenated into a single per-sample VCF per tool.

### JOINT mode (`pipe_mode: "JOINT"`)

Requires all BATCH jobs to have completed first. Two sub-modes are available via `cov_mode`:

| `cov_mode` | MOPline merge command | Intended use |
|---|---|---|
| `HC` | `merge_9tools` | Standard (≥15×) coverage |
| `LC` | `merge_9tools_lc` | Low-coverage data |

Steps:

1. **Coverage profiling** — generates per-sample read-depth profiles.
2. **Merging** — MOPline merges the nine per-tool VCFs into a consensus call set per sample.
3. **Coverage annotation** — adds coverage information to merged calls.
4. **Joint calling** — MOPline produces a cohort-level VCF.
5. **SMC re-genotyping** — refines genotype calls across all samples.
6. **Annotation**:
   - VCF tag fixing and allele frequency computation (bcftools)
   - Quality filtering (MOPline)
   - Functional annotation (MOPline)
   - Population frequency annotation ([SVAFotate](https://github.com/fakedrtom/SVAFotate))
   - Pathogenicity scoring ([CADD-SV](https://github.com/kircherlab/CADD-SV))

---

## Prerequisites

| Requirement | Version | Notes |
|---|---|---|
| Snakemake | ≥ 8.0.0 | |
| Singularity / Apptainer | ≥ 3.10 | For containerised callers |
| conda / mamba | any | For Manta config, Lumpy, SMC environments |
| Python | ≥ 3.8 | pandas must be available in the Snakemake environment |
| SLURM | any | `partition`, `mem_mb`, `cpus_per_task` resources are SLURM-specific |

**HPC environment modules used (loaded per-rule):**

- `samtools/1.21`
- `bcftools/1.21`
- `singularity/4.3.1`
- `java/21.0.2`
- `bedtools2/2.21.0`

**External software bundled or pre-installed in the MOPline Singularity image:**

MOPline, CNVnator, MATCHCLIP, SoftSV, Whamg binaries, and all conversion/run scripts are expected to reside inside the container or at paths referenced in `config.yaml`.

---

## Repository Layout

```
MOP-Snakeline/
├── Snakefile                  Main workflow entry point
├── config/
│   └── config.yaml            All user-configurable parameters
├── rules/
│   ├── functions.py           Shared helper functions
│   ├── bam_converter.smk      BAM/CRAM preparation and chromosome splitting
│   ├── delly.smk
│   ├── Manta.smk
│   ├── lumpy.smk
│   ├── CNVpytor.smk           CNVnator wrapper
│   ├── inGAP.smk
│   ├── matchclips.smk
│   ├── Whamg.smk
│   ├── softsv.smk
│   ├── MELT.smk
│   ├── joint_call.smk         JOINT mode, HC coverage
│   ├── joint_call_lc.smk      JOINT mode, low coverage
│   ├── smc_genotype.smk
│   ├── annotate.smk
│   └── caddSV.smk
├── scripts/
│   ├── lumpy_preprocess.py    Insert-size statistics for Lumpy
│   ├── lumpy-sv/              git submodule — arq5x/lumpy-sv (helper scripts used by lumpy.smk)
│   └── MOPline/               MOPline scripts submodule / copy
└── envs/
    ├── lumpy.yaml
    ├── manta.yaml
    ├── smc.yaml
    └── svafotate.yaml
```

---

## Setup

### 1. Clone the repository

```bash
git clone https://github.com/<your-org>/MOP-Snakeline.git
cd MOP-Snakeline
git submodule update --init
```

The `--init` flag populates `scripts/lumpy-sv/`, which is tracked as a git submodule.

### 2. Prepare the Singularity image

The pipeline expects two Singularity images:

| Config key | Purpose |
|---|---|
| `paths.sif` | Main MOPline image (`mopline.sif`) — used by most SV callers |
| `paths.sif_sand` | MOPline sandbox image (`mopline_sand`) — used for joint calling, coverage, and merging steps |

Build or pull these images according to the [MOPline documentation](https://github.com/stat-lab/MOPline) and update the paths in `config.yaml`.

### 3. Prepare the sample manifest

The manifest is a **space-separated** text file with a header row. Every sample in your cohort must have one row.

```
SAMPLE_ID BAM SEX
SAMPLE001 /path/to/SAMPLE001.bam 1
SAMPLE002 /path/to/SAMPLE002.cram 2
SAMPLE003 /path/to/SAMPLE003.bam 1
```

| Column | Description |
|---|---|
| `SAMPLE_ID` | Unique sample identifier. Must match the filename prefix of the BAM/CRAM. |
| `BAM` | Absolute path to the input BAM or CRAM file. CRAM files are automatically converted. |
| `SEX` | Biological sex used for sex-aware joint calling: `1` = male, `2` = female. |

Set `paths.samples` in `config.yaml` to the absolute path of this file.

### 4. Edit the configuration file

Copy and edit `config/config.yaml`:

```bash
cp config/config.yaml config/my_project.yaml
# edit all paths to match your HPC environment
```

Pass the config at runtime:

```bash
snakemake --configfile config/my_project.yaml ...
```

---

## Configuration Reference

All parameters live in `config/config.yaml`. The table below describes every key.

### Top-level

| Key | Example | Description |
|---|---|---|
| `proj_name` | `"COHORT_2024"` | Project identifier. Used as a prefix for output VCF filenames. |
| `pipe_mode` | `"BATCH"` or `"JOINT"` | Selects which stage of the pipeline to run. |
| `cov_mode` | `"HC"` or `"LC"` | Coverage mode for JOINT stage. `HC` = standard; `LC` = low coverage. Ignored in BATCH mode. |

### `paths`

| Key | Description |
|---|---|
| `samples` | Absolute path to the sample manifest (see above). |
| `baseout` | Root output directory. All results are written under this path. |
| `log_dir` | Directory for rule-level log files. |
| `bench_dir` | Directory for Snakemake benchmark files. |
| `reference` | Absolute path to the GRCh38 reference FASTA (`.fna` / `.fa`). |
| `ref_dir` | Directory containing the reference FASTA. Used by tools that require the directory rather than the file. |
| `alt_ref` | Alternative reference FASTA (e.g., `Homo_sapiens_assembly38.fasta`). Used where required. |
| `contigs` | BED.gz of callable contigs for Manta. |
| `sif` | Absolute path to the MOPline Singularity image (`.sif`). |
| `sif_sand` | Absolute path to the MOPline sandbox Singularity image. |
| `svafotate_bed` | BED.gz of population SV allele frequencies for SVAFotate. |
| `tmp_dir` | Scratch directory for temporary files (`mktemp` targets). Must be writable on compute nodes. |
| `bind_path` | Filesystem root to bind into containers (e.g., `/orfeo`). Passed to `--singularity-args`. See [Running the Pipeline](#running-the-pipeline). |

### `algorithms`

Each sub-key corresponds to one caller. Paths point to Perl conversion scripts, run scripts, or binaries — either on the host (accessible via the Singularity bind) or inside the container.

| Section | Key | Description |
|---|---|---|
| `inGAP` | `jar` | Path to `inGAP.jar` inside the container. |
| | `run` | Path to `run_inGAP.pl`. |
| | `script` | Path to `convert_inGAP_vcf.pl`. |
| `cnvpytor` | `cnvnator_bin` | Path to the `cnvnator` binary inside the container. |
| | `root_dir` | Path to the CERN ROOT installation inside the container. |
| | `script` | Path to `convert_CNVnator_vcf.pl`. |
| | `cnvnator_chrom` | Space-separated list of chromosomes to process. |
| `manta` | `manta_env` | Relative path to the Manta conda environment YAML. |
| | `script` | Path to `convert_Manta_vcf.pl`. |
| `matchclips` | `bin` | Path to the `matchclips` binary inside the container. |
| | `run` | Path to `run_MATCHCLIP.pl`. |
| | `script` | Path to `convert_MATCHCLIP_vcf.pl`. |
| `melt` | `script` | Path to `run_MELT.pl` (accessible inside the container via bind). |
| | `jar` | Path to `MELT.jar`. |
| | `lib` | Path to the MELT mobile element reference library directory. |
| | `gene` | Path to the Hg38 gene BED file for MELT. |
| | `bowtie2` | Path to the Bowtie2 installation directory (passed as `-bp` to MELT). |
| `whamg` | `sing_path` | Path to the `whamg` binary inside the container. |
| | `script` | Path to `convert_Wham_vcf.pl`. |
| `delly` | `script` | Path to `convert_DELLY_vcf.pl`. |
| `lumpy` | `lumpy_scripts` | Path to the Lumpy scripts directory (contains `extractSplitReads_BwaMem`, `pairend_distro.py`). |
| | `convert_script` | Path to `convert_Lumpy_vcf.pl`. |
| `softsv` | `bin` | Path to the `SoftSV` binary inside the container. |
| | `convert_script` | Path to `convert_SoftSV_vcf.pl`. |

### `joint_call`

| Key | Description |
|---|---|
| `mopline` | Path to the `mopline` executable. |
| `multiLR` | Path to the `multiLR.R` script used by the SMC genotyping step. |
| `create_cov_script` | Path to `create_coverage_file_bam_single.pl`. |

### `cadd_config`

| Key | Description |
|---|---|
| `snakefile` | Path to the CADD-SV `Snakefile` (included as a Snakemake module). |
| `dataset` | List of dataset names as expected by CADD-SV. |

---

## Running the Pipeline

All runs require:

- `--use-singularity` — enables the Snakemake `singularity:` directive.
- `--singularity-args "-B <bind_path>"` — bind-mounts the storage filesystem into every container. Set `<bind_path>` to the value of `paths.bind_path` in your config. If your reference files are on a separate filesystem (e.g., `/fast`), add it as an additional bind: `"-B /orfeo -B /fast"`.
- `--use-envmodules` — enables HPC environment module loading.
- `--use-conda` — enables conda environment activation for rules that declare a `conda:` directive.

### BATCH mode — per-sample SV calling

Set `pipe_mode: "BATCH"` in your config, then:

```bash
snakemake \
  --snakefile Snakefile \
  --configfile config/my_project.yaml \
  --use-singularity \
  --singularity-args "-B /orfeo -B /fast" \
  --use-envmodules \
  --use-conda \
  --executor slurm \
  --jobs 50 \
  --rerun-incomplete
```

A dry-run first is strongly recommended:

```bash
snakemake \
  --snakefile Snakefile \
  --configfile config/my_project.yaml \
  --use-singularity \
  --singularity-args "-B /orfeo -B /fast" \
  --use-envmodules \
  --use-conda \
  --dry-run
```

BATCH mode processes all samples in parallel (up to `--jobs` concurrent jobs). On a large cohort, plan for many concurrent SLURM submissions.

### JOINT mode — joint calling and annotation

Wait until **all** BATCH jobs have completed and all per-tool VCFs exist for every sample. Change `pipe_mode` to `"JOINT"` in your config (or pass it on the command line), select the appropriate `cov_mode`, then run:

```bash
snakemake \
  --snakefile Snakefile \
  --configfile config/my_project.yaml \
  --config pipe_mode=JOINT cov_mode=HC \
  --use-singularity \
  --singularity-args "-B /orfeo -B /fast" \
  --use-envmodules \
  --use-conda \
  --executor slurm \
  --jobs 20 \
  --rerun-incomplete
```

At startup, the workflow checks that the samples listed in the manifest match the directories found under `baseout/1.SV_CALLING/`. A mismatch prints a warning — verify the manifest and directory before proceeding.

Use `cov_mode: "LC"` for low-coverage cohorts; this switches MOPline to the `merge_9tools_lc` merge strategy.

---

## Output Structure

```
<baseout>/
├── 0.BAM/
│   └── <sample>/
│       ├── <sample>.sorted.fixedmate.bam       Prepared BAM (coordinate-sorted, fixmated)
│       ├── <sample>.sorted.fixedmate.bam.bai
│       └── chr_split/
│           └── <chr>/
│               ├── <sample>.<chr>.bam           Per-chromosome BAM
│               └── <sample>.<chr>.bam.bai
│
├── 1.SV_CALLING/
│   └── <sample>/
│       ├── DELLY/        DELLY.<sample>.vcf
│       ├── Manta/        Manta.<sample>.vcf
│       ├── Lumpy/        Lumpy.<sample>.vcf
│       ├── CNVnator/     CNVnator.<sample>.vcf
│       ├── inGAP/        inGAP.<sample>.vcf
│       ├── MATCHCLIP/    MATCHCLIP.<sample>.vcf
│       ├── Wham/         Wham.<sample>.vcf
│       ├── SoftSV/       SoftSV.<sample>.vcf
│       ├── MELT/         MELT.<sample>.vcf
│       │
│       ├── MERGING/      <sample>.Merge.ALL.vcf        (JOINT only)
│       ├── ADD_COV/      <sample>.Merge.ALL.vcf        (JOINT only, with depth)
│       └── Cov/          Coverage profile token        (JOINT only)
│
├── 2.JOINT_CALL/
│   └── <proj_name>.All-samples.vcf                    Cohort joint-call VCF
│
├── 3.SMC/
│   └── <proj_name>.vcf                                SMC re-genotyped VCF
│
└── 4.ANNOTATION/
    ├── <proj_name>.fixed.tags.vcf                     Tag-fixed, AC-filtered VCF
    ├── <proj_name>.fixed.freq.vcf
    ├── <proj_name>.filtered.vcf                       Quality-filtered VCF
    ├── <proj_name>.annot.vcf                          MOPline-annotated VCF
    ├── <proj_name>.AS.annot.vcf                       Allele-specific annotation
    ├── <proj_name>.complete.annotation.vcf.gz         SVAFotate population frequencies added
    ├── <proj_name>.complete.annotation.vcf.gz.tbi
    └── CADDSV/
        ├── id_<proj_name>.bed                          Input BED for CADD-SV
        └── <proj_name>.caddSV.annotated.tab            CADD-SV pathogenicity scores
```

Log files are written to `log_dir` and benchmark TSVs to `bench_dir`, mirroring the same directory hierarchy.

---

## Resource Requirements

Rules declare SLURM-aware resources (`partition`, `mem_mb`, `cpus_per_task`, `runtime`). Typical per-rule allocations:

| Stage | Typical memory | Typical CPUs | Partition |
|---|---|---|---|
| BAM preparation | 100 GB | 20 | THIN |
| Chromosome splitting | 72 GB | 12 | THIN |
| DELLY | 48 GB | 8 | THIN |
| Manta calling | 48 GB | 8 | THIN |
| Lumpy | 72 GB | 12 | THIN |
| CNVnator | 80 GB | 4 | THIN |
| inGAP | 105 GB | 5 | THIN |
| MATCHCLIP | 60 GB | 10 | THIN |
| Whamg | 48 GB | 8 | THIN |
| SoftSV | 48 GB | 8 | THIN |
| MELT | 48 GB | 8 | THIN |
| Merging / joint calling | 48 GB | 8 | THIN |
| SMC genotyping | 96 GB | 16 | THIN |
| MOPline annotation | 120 GB | 12 | EPYC |
| SVAFotate | 192 GB | 24 | EPYC |

`runtime` is set to 5760 minutes (4 days) for all rules. Adjust these values in the individual `.smk` files if your cluster enforces tighter limits.

---

## References

- **MOPline**: Yoshida, K. et al. *MOPline: a lightweight and scalable pipeline for efficient structural variation detection in human genomes*. [github.com/stat-lab/MOPline](https://github.com/stat-lab/MOPline)
- **DELLY**: Rausch, T. et al. *DELLY: structural variant discovery by integrated paired-end and split-read analysis*. Bioinformatics, 2012.
- **Manta**: Chen, X. et al. *Manta: rapid detection of structural variants and indels for germline and cancer sequencing applications*. Bioinformatics, 2016.
- **Lumpy**: Layer, R.M. et al. *LUMPY: a probabilistic framework for structural variant discovery*. Genome Biology, 2014.
- **CNVnator**: Abyzov, A. et al. *CNVnator: An approach to discover, genotype, and characterize typical and atypical CNVs from family and population genome sequencing*. Genome Research, 2011.
- **MELT**: Gardner, E.J. et al. *The Mobile Element Locator Tool (MELT): Population-scale mobile element discovery and biology*. Genome Research, 2017.
- **SVAFotate**: Belyeu, J.R. et al. *SVAFotate: a tool to annotate SVs with population allele frequencies*. [github.com/fakedrtom/SVAFotate](https://github.com/fakedrtom/SVAFotate)
- **CADD-SV**: Rentzsch, P. et al. *CADD-SV — a framework to score the effects of structural variants in health and disease*. Nucleic Acids Research, 2023.
