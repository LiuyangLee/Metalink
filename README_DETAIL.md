# Metalink — Detailed Documentation

[![License](https://img.shields.io/badge/license-Mixed-blue.svg)](LICENSE)

> **Metalink**: Joint taxonomic and functional profiling of metagenomes and metatranscriptomes across resolution scales.

## Overview

Metalink combines joint taxonomic–functional analysis with an integrated, scalable workflow for metagenomic and metatranscriptomic sequencing.

**Innovative functional and taxonomic frameworks**

1. **LCFH (Last Common Function-based functional Hierarchy)**: Reorganizes ~424 million KO annotations into a seven-level tree-structured functional classification, enabling k-mer-based classifiers to perform fast functional assignment with LCA-like resolution.
2. **Unified Taxonomic Framework**: Integrates GTDB (prokaryotes), ICTV (viruses), and NCBI (microeukaryotes) into a single, version-traceable taxonomy, ensuring consistent classification across reads, contigs, and MAGs.

**Multi-level and taxonomic–functional integration**

1. **Multi-Level Integration**: Combines MAG, contig, and read-level analyses with overlap-based deduplication, balancing the accuracy of assembly-based methods with the completeness of read-level profiling.
2. **Joint Taxonomic–Functional Output**: Per-sequence co-annotation directly answers which species contribute to which functions, moving analysis beyond cataloging species and functions toward mechanistic inference of species–function–environment triadic associations.

**Reproducible, traceable, and efficient workflow**

1. **Comprehensive & Scalable Workflow**: Fourteen analysis modes (b to vmcr) cover assembly, binning, taxonomy, functional profiling, and metabolic pathway completeness, with support for short reads (single-end / paired-end), long reads (PacBio / Nanopore), and metatranscriptomes. Built on Snakemake, the workflow supports robust dependency tracking, dry-run previews (`-n`), resuming incomplete runs (`--ri`/`--rerun-incomplete`), and execution on HPC clusters (e.g., Slurm).
2. **Optimized Binning & MAG Refinement**: Nine binners support single-sample binning, multi-sample cross-mapping binning, and contig-concatenated binning. Multi-sample binning uses fast strobealign `aemb` quantification without generating BAM files. Binette consolidates and dereplicates bins from any number of binning configurations into a higher-quality, non-redundant MAG set, while GUNC removes chimeric bins to reduce contamination.

---

## Table of Contents

- [Overview](#overview)
- [Installation & Setup](#installation--setup)
  - [Metalink CLI Installation](#metalink-cli-installation)
    - [Option 1: PyPI Installation](#option-1-pypi-installation)
    - [Option 2: Manual Installation](#option-2-manual-installation)
    - [Option 3: Bioconda Installation](#option-3-bioconda-installation)
    - [Verify installation](#verify-installation)
  - [Workflow Environment Setup](#workflow-environment-setup)
    - [Environment overview](#environment-overview)
    - [Minimal setup (read-only mode `r`)](#minimal-setup-read-only-mode-r)
    - [Full setup (all analysis modes)](#full-setup-all-analysis-modes)
  - [Database Setup](#database-setup)
    - [Default path (recommended)](#default-path-recommended)
    - [Custom paths](#custom-paths)
    - [Default path layout](#default-path-layout)
    - [Which databases do I need?](#which-databases-do-i-need)
    - [Quick setup](#quick-setup)
    - [Manual download of Metalink-built databases](#manual-download-of-metalink-built-databases)
- [Input File Formats](#input-file-formats)
  - [Paired-end Format](#paired-end-format)
  - [Single-end Format (short single-end or long read)](#single-end-format-short-single-end-or-long-read)
  - [Advanced Format (pre-computed contigs and/or MAGs)](#advanced-format-pre-computed-contigs-andor-mags)
- [Analysis Modes](#analysis-modes)
  - [Mode Hierarchy](#mode-hierarchy)
  - [Mode Details](#mode-details)
    - [`b` — Base Analysis](#b--base-analysis)
    - [`c` — Contig Analysis](#c--contig-analysis)
    - [`cr` — Contig-Read Analysis](#cr--contig-read-analysis)
    - [`r` — Read Analysis](#r--read-analysis)
    - [`m` — mMAG Analysis](#m--mmag-analysis)
    - [`mc` / `mcr` — Integrated MAG Modes](#mc--mcr--integrated-mag-modes)
    - [`v` — vMAG Analysis](#v--vmag-analysis)
    - [`vm` — vMAG + mMAG Integrated Analysis](#vm--vmag--mmag-integrated-analysis)
    - [`vc` / `vcr` / `vmc` / `vmcr` — Integrated vMAG Modes](#vc--vcr--vmc--vmcr--integrated-vmag-modes)
    - [`pmr` — Project-Level MAG + Read Analysis](#pmr--project-level-mag--read-analysis)
- [Usage](#usage)
  - [Choosing a Mode](#choosing-a-mode)
    - [Mapping rate as a guide for mode selection](#mapping-rate-as-a-guide-for-mode-selection)
    - [Progressive Workflow (Optional)](#progressive-workflow-optional)
  - [Mode-Specific Differences and Special Cases](#mode-specific-differences-and-special-cases)
    - [`r`: Read-Only Profiling](#r-read-only-profiling)
    - [`c`: Contig-Only Profiling](#c-contig-only-profiling)
    - [Standalone Taxonomy and Function Classification](#standalone-taxonomy-and-function-classification)
    - [`v` vs `vm`: iPHoP Host Prediction Strategies](#v-vs-vm-iphop-host-prediction-strategies)
    - [`pmr`: Project-Level Pooled MAGs + Reads](#pmr-project-level-pooled-mags--reads)
      - [End-to-end example: metagenomic MAGs to metatranscriptomic read mapping](#end-to-end-example-metagenomic-mags-to-metatranscriptomic-read-mapping)
  - [Skip-Level: Reusing Pre-Computed Results](#skip-level-reusing-pre-computed-results)
    - [Advanced skip-level use cases](#advanced-skip-level-use-cases)
  - [Read Type](#read-type)
    - [Read Type Behavior](#read-type-behavior)
    - [Paired-End Data](#paired-end-data)
    - [Single-End Data](#single-end-data)
    - [Long-Read Data](#long-read-data)
    - [Metatranscriptomic Data](#metatranscriptomic-data)
  - [Configuration & Parameters](#configuration--parameters)
    - [How the Config Is Built](#how-the-config-is-built)
    - [Reusing an Existing Config (`-c/--configfile`)](#reusing-an-existing-config--c--configfile)
    - [Key Global Parameters](#key-global-parameters)
    - [Parameter Help](#parameter-help)
    - [Customizing Tool Parameters with --extra-args](#customizing-tool-parameters-with---extra-args)
  - [Binning and Bin Refinement](#binning-and-bin-refinement)
  - [Workflow Management](#workflow-management)
    - [Common Snakemake flags](#common-snakemake-flags)
    - [Generating a DAG](#generating-a-dag)
    - [Resuming, unlocking, and cleaning up](#resuming-unlocking-and-cleaning-up)
    - [Deleting large intermediate files](#deleting-large-intermediate-files)
    - [Limiting kraken2 taxonomy concurrency](#limiting-kraken2-taxonomy-concurrency)
  - [How to Tell if a Run Completed Successfully](#how-to-tell-if-a-run-completed-successfully)
    - [1. Exit Code](#1-exit-code)
    - [2. Target File Presence](#2-target-file-presence)
    - [3. Snakemake Summary](#3-snakemake-summary)
    - [4. Log Inspection](#4-log-inspection)
- [Output File Formats](#output-file-formats)
  - [Working Directory Structure (Generated at Runtime)](#working-directory-structure-generated-at-runtime)
  - [Results by Mode and Scope](#results-by-mode-and-scope)
  - [Sample-level Outputs](#sample-level-outputs)
    - [Base mode (`b`) sample layout](#base-mode-b-sample-layout)
    - [Contig mode (`c`) sample layout (extends `b`)](#contig-mode-c-sample-layout-extends-b)
    - [Read mode (`r`) sample layout](#read-mode-r-sample-layout)
    - [MAG mode (`m`) sample layout](#mag-mode-m-sample-layout)
    - [Sample-level visualization files](#sample-level-visualization-files)
    - [Virus mode (`v`) sample layout](#virus-mode-v-sample-layout)
    - [Integrated modes: merge-level fallback and the `mode` flag](#integrated-modes-merge-level-fallback-and-the-mode-flag)
  - [Project-level Outputs (when `--run-project`)](#project-level-outputs-when---run-project)
    - [Base mode (`b`) project summaries](#base-mode-b-project-summaries)
    - [MAG modes (`m`, `vm`) project summaries](#mag-modes-m-vm-project-summaries)
    - [Virus modes (`v` / `vm`) project summaries](#virus-modes-v--vm-project-summaries)
    - [pmr mode (`--mags m` / `v` / `vm`) layouts](#pmr-mode---mags-m--v--vm-layouts)
    - [Taxonomy and Function Outputs](#taxonomy-and-function-outputs)
      - [Long-format table columns](#long-format-table-columns)
      - [ReadCount interpretation for 2nd-generation vs. 3rd-generation reads](#readcount-interpretation-for-2nd-generation-vs-3rd-generation-reads)
      - [Wide-format tables](#wide-format-tables)
      - [CAMI-format taxonomic profile](#cami-format-taxonomic-profile)
  - [Joint Taxonomy–Function Outputs](#joint-taxonomyfunction-outputs)
    - [Merge taxonomy and function tables](#merge-taxonomy-and-function-tables)
      - [Columns of `detail_for_each_seq.tsv.gz`](#columns-of-detail_for_each_seqtsvgz)
      - [Key columns of the other merge tables](#key-columns-of-the-other-merge-tables)
    - [Metabolic pathway/module abundance tables (mclink outputs)](#metabolic-pathwaymodule-abundance-tables-mclink-outputs)
  - [Other Summary Tables (mMAGs and vMAGs)](#other-summary-tables-mmags-and-vmags)
    - [`mMAG_summary_info.tsv` — mMAG summary](#mmag_summary_infotsv--mmag-summary)
    - [`vMAG_summary_info.tsv` — vMAG summary](#vmag_summary_infotsv--vmag-summary)
    - [Cross-sample species abundance matrices](#cross-sample-species-abundance-matrices)
  - [Visualization Outputs](#visualization-outputs)
- [Optimizations & Patches to Third-Party Tools](#optimizations--patches-to-third-party-tools)
  - [MetaWRAP](#metawrap)
  - [ViWrap](#viwrap)
- [FAQ & Troubleshooting](#faq--troubleshooting)
  - [Q: Can I use pre-trimmed reads, pre-assembled contigs, or pre-binned MAGs?](#q-can-i-use-pre-trimmed-reads-pre-assembled-contigs-or-pre-binned-mags)
  - [Q: How do I choose the kraken2 confidence thresholds for taxonomic and functional classification?](#q-how-do-i-choose-the-kraken2-confidence-thresholds-for-taxonomic-and-functional-classification)
  - [Q: How should I interpret abundance and relative abundance — are they cell counts or molecule counts?](#q-how-should-i-interpret-abundance-and-relative-abundance--are-they-cell-counts-or-molecule-counts)
  - [Q: Can I mix paired-end and single-end samples in one run?](#q-can-i-mix-paired-end-and-single-end-samples-in-one-run)
  - [Q: How much memory does Metalink need?](#q-how-much-memory-does-metalink-need)
  - [Q: What if my run fails on the cluster?](#q-what-if-my-run-fails-on-the-cluster)
  - [Q: How often is the Metalink database updated?](#q-how-often-is-the-metalink-database-updated)
  - [Q: Where can I get help?](#q-where-can-i-get-help)
- [Citation](#citation)
  - [Workflow Engine](#workflow-engine)
  - [Read Preprocessing & Assembly](#read-preprocessing--assembly)
  - [Read Mapping & Abundance Estimation](#read-mapping--abundance-estimation)
  - [MAG Binning](#mag-binning)
  - [MAG Bin Refinement & Quality Assessment](#mag-bin-refinement--quality-assessment)
  - [Taxonomic Classification](#taxonomic-classification)
  - [Functional Annotation](#functional-annotation)
  - [Viral Analysis](#viral-analysis)
  - [MAG Dereplication & Coverage](#mag-dereplication--coverage)
  - [ORF Prediction](#orf-prediction)
  - [Metalink Custom Tools](#metalink-custom-tools)
- [License](#license)

---

## Installation & Setup

Setting up Metalink involves three steps: installing the Metalink CLI, creating the workflow tool environments, and downloading the databases.

### Metalink CLI Installation

Metalink can be installed via three methods. The core Metalink CLI (Python package + Snakemake wrapper) is separate from the workflow-specific tool environments, which must be created independently.

---

#### Option 1: PyPI Installation

The fastest way to get the Metalink CLI:

```bash
# 1. Create a Python environment
conda create -n metalink-0.5.5
conda activate metalink-0.5.5
mamba install -c conda-forge -c bioconda python=3.11 snakemake=7.32.4 setproctitle click rich-click ruamel.yaml graphviz

# 2. Install Metalink from PyPI
pip install metalink
```

> [!NOTE]
> The PyPI package contains **only** the Metalink CLI and its core Python dependencies. The workflow-specific tool environments (e.g., `metalink-main-0.5` with `kraken2`, `mclink`) are **not** bundled in the PyPI package and must be created separately via the provided YAML files. See [Workflow Environment Setup](#workflow-environment-setup) below.

---

#### Option 2: Manual Installation

Metalink is compatible with a range of Snakemake versions. Tested combinations:

  | Snakemake | Python |
  |-----------|--------|
  | 7.32.4 | 3.11 |
  | 8.24.1 | 3.12 |
  | 9.25.2 | 3.14 |

```bash
# 1. Clone the repository
git clone https://github.com/LiuyangLee/Metalink.git
cd Metalink

# 2. Create a Python environment for the Metalink CLI
conda create -n metalink-0.5.5
conda activate metalink-0.5.5
mamba install -c conda-forge -c bioconda python=3.11 snakemake=7.32.4 setproctitle click rich-click ruamel.yaml graphviz

# 3. Install Metalink in editable mode
pip install -e .
```

---

#### Option 3: Bioconda Installation

```bash
conda create -n metalink-0.5.5
conda activate metalink-0.5.5
mamba install -c bioconda metalink
```

> [!NOTE]
> Bioconda availability is pending approval. Until the package is accepted into the Bioconda channel, use Option 1 (PyPI) or Option 2 (manual).


#### Verify installation

```bash
conda activate metalink-0.5.5
metalink --help
metalink b --help
```

---

### Workflow Environment Setup

Metalink workflow is built based on a Snakemake and includes dozens of third-party bioinformatics tools. To avoid dependency conflicts, these tools are partitioned into **separate conda environments**. After installing the Metalink CLI, you **must** create the workflow environments before running any analysis.

The environment YAML files are bundled inside the installed `metalink` package. Export them once with the built-in `get-envs` command:

```bash
metalink get-envs -o ./metalink_envs
```

#### Environment overview

| Environment | Purpose | Required for modes |
|-------------|---------|-------------------|
| `metalink-main-0.5` | QC (`fastp`/`fastplong`), assembly (MEGAHIT/SPAdes/Flye), mapping (bwa/bwa-mem2/minibwa/strobealign), coverage (CoverM), read-level taxonomy/function (kraken2/bracken/FragGeneScanRs/prodigal), R + `mclink` reporting | **All modes** (read-only `r` needs only this, unless `reads_function_classify_method` is set to `emapper`) |
| `metalink-checkm2-1.1.0-r2` | CheckM2 MAG quality assessment and Binette bin refinement | `b`, `m`, `mc`, `mcr`, `vm`, `vmc`, `vmcr`, `pmr --mags m`/`vm` |
| `metalink-binning-0.3` | CheckM MAG quality assessment and MetaWRAP bin refinement | Required only when `06_bin_refinement.method = metawrap`. Independent binners and the default Binette + CheckM2 route do not require this environment |
| `metalink-gunc-1.1.1` | GUNC chimerism detection | `b`, `m`, `mc`, `mcr`, `vm`, `vmc`, `vmcr`, `pmr --mags m`/`vm` (default enabled; skip with `--bin-gunc-skip`) |
| `metalink-metabat2-2.18` | Independent MetaBAT2 single-/multi-sample binning | When `s-metabat2` or `m-metabat2` is selected |
| `metalink-maxbin2-2.2.7` | Independent MaxBin2 single-/multi-sample binning | When `s-maxbin2` or `m-maxbin2` is selected |
| `metalink-concoct-1.1.0` | Independent CONCOCT single-/multi-sample binning | When `s-concoct` or `m-concoct` is selected |
| `metalink-metabinner-1.4.4` | Independent MetaBinner single-/multi-sample binning | When `s-metabinner` or `m-metabinner` is selected |
| `metalink-comebin-1.1.0` | Independent COMEBin single-/multi-sample binning | When `s-comebin` or `m-comebin` is selected |
| `metalink-semibin-2.6.1` | Independent SemiBin2 single-/multi-sample binning | When `s-semibin2`, `m-semibin2`, or `c-semibin2` is selected |
| `metalink-vamb-5.0.4` | Independent VAMB single-/multi-sample binning | When `s-vamb`, `m-vamb`, or `c-vamb` is selected |
| `metalink-metadecoder-1.2.2` | Independent MetaDecoder single-/multi-sample binning | When `s-metadecoder` or `m-metadecoder` is selected |
| `metalink-metacat-1.0.6` | Independent MetaCAT single-/multi-sample binning | When `s-metacat` or `m-metacat` is selected |
| `metalink-annotation-0.3.1` | eggNOG-mapper, dRep, CheckV, CAT/BAT | `m`, `mc`, `mcr`, `pmr`, `vm`, `vmc`, `vmcr` (MAG dRep always runs; MAG function defaults to `emapper`); `v`, `vc`, `vcr`, and `pmr --mags v`/`vm` (CheckV and viral CAT_pack/BAT always run); `c`, `cr` only with `CAT_pack` taxonomy or `emapper` function; `r` only with `emapper` function |
| `metalink-gtdbtk-2.4.1` | GTDB-Tk taxonomy classification | `m`, `mc`, `mcr`, `vm`, `vmc`, `vmcr`, `pmr --mags m`/`vm` when `MAGs_taxonomy_classify_method = gtdbtk` (default; not needed with `BAT`); also `v`/`vm` when custom-host iPHoP (`07_iPHoP.custom_MAGs_dir`) is configured |
| `metalink-genomad-1.12.0` | geNomad viral identification | `v`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`, and `pmr --mags v`/`vm` with `identify_method = genomad` (default) or `genomad_vs_vb` |
| `metalink-vclust-1.3.1` | vClust viral clustering | `v`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`, and `pmr --mags v`/`vm` |
| `metalink-vibrant-1.2.1` | VIBRANT viral identification/annotation | `v`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`, and `pmr --mags v`/`vm` (used under every `identify_method`) |
| `metalink-virsorter-2.2.4` | VirSorter2 viral identification | `v`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`, and `pmr --mags v`/`vm` with `identify_method = vs_vb` or `genomad_vs_vb` |
| `metalink-vrhyme-1.1.0` | vRhyme viral binning | `v`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`, and `pmr --mags v`/`vm` |
| `metalink-iphop-1.4.1` | iPHoP host prediction | All virus modes: `v`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`, and `pmr --mags v`/`vm` (sample-level iPHoP runs in every v-containing mode; the project-level `custom_MAGs_dir` host strategy is available in `v`, `vm`, `pmr --mags v`/`vm`, with `auto_drep99`/`auto_drep95` only in `vm` and `pmr --mags vm`) |

> [!IMPORTANT]
> Keep the environment **names** exactly as defined in the YAML files (e.g. `metalink-main-0.5`, `metalink-gtdbtk-2.4.1`, ...). These names are referenced by the workflow rules and scripts via the `conda_envs` mapping in the config. If you use custom names, you must manually edit the generated **config.\<mode\>.yaml** file (under `out_dir/config/`) to update each tool's entry under the `conda_envs` section.
> Naming convention: multi-tool bundle environments carry the Metalink major.minor version (e.g. `metalink-main-0.5`), while single-tool environments carry the tool version (e.g. `metalink-gtdbtk-2.4.1`). This lets multiple Metalink versions coexist on the same machine without conda environment name clashes, while still sharing environments whose contents have not changed.

#### Minimal setup (read-only mode `r`)

If you only need read-level taxonomic and functional profiling (`metalink r`),
create only the `metalink-main-0.5` environment:

```bash
mamba env create -f ./metalink_envs/metalink-main.yaml
```

This covers the default `r` configuration (`reads_function_classify_method = kraken2`).
If you set `reads_function_classify_method = emapper`, the `metalink-annotation-0.3.1` environment is additionally required.


> [!IMPORTANT]
> Conda-forge availability of `r-mclink` is pending approval. Until the package is accepted, install it manually after creating the environment:
> ```bash
> conda activate metalink-main-0.5
> R
> install.packages("mclink")
> ```

#### Full setup (all analysis modes)

```bash
# Base environment (required for all modes)
mamba env create -f ./metalink_envs/metalink-main.yaml

# Optional independent single-/multi-sample binners (install only the binners you select)
for tool in metabat2 maxbin2 concoct metabinner comebin semibin2 vamb metadecoder metacat; do
    mamba env create -f "./metalink_envs/metalink-${tool}.yaml"
done

# bin refinement
## Default Binette + CheckM2 route
mamba env create -f ./metalink_envs/metalink-checkm2.yaml
## GUNC chimerism detection (default enabled)
mamba env create -f ./metalink_envs/metalink-gunc.yaml
## Optional MetaWRAP
mamba env create -f ./metalink_envs/metalink-binning.yaml

# MAG annotation
mamba env create -f ./metalink_envs/metalink-gtdbtk.yaml
mamba env create -f ./metalink_envs/metalink-annotation.yaml

# Viral analysis
mamba env create -f ./metalink_envs/metalink-genomad.yaml
mamba env create -f ./metalink_envs/metalink-vclust.yaml
mamba env create -f ./metalink_envs/metalink-vibrant.yaml
mamba env create -f ./metalink_envs/metalink-virsorter.yaml
mamba env create -f ./metalink_envs/metalink-vrhyme.yaml
mamba env create -f ./metalink_envs/metalink-iphop.yaml
```

### Database Setup

By default, Metalink requires two categories of databases under a common **DBDIR**:

1. **Metalink-built databases** — provided by the Metalink authors:
   - Metalink kraken2 taxonomy DB
   - Metalink kraken2 function DB (LCFH)
   - Metalink-customized CAT_pack DB
2. **Third-party tool databases** — downloaded from official sources (optional):
   - eggNOG-mapper, GTDB-Tk, CheckM2, geNomad, VirSorter2, VIBRANT, CheckV, iPHoP

> [!NOTE]
> **Unified taxonomy ranks**: when the Metalink-built databases merge the three source taxonomies (GTDB for prokaryotes, ICTV for viruses, NCBI for microeukaryotes), only the seven canonical ranks are kept — Domain, Phylum, Class, Order, Family, Genus, Species (`D/P/C/O/F/G/S`). Here Domain (`D`) covers Bacteria, Archaea, Eukaryota, and Viruses as the top level. Intermediate ranks present in NCBI and ICTV (e.g. subclade) are omitted so that the three taxonomic systems remain mutually compatible within a single hierarchy.

#### Default path (recommended)

By default, all database paths in `out_dir/config/config.<mode>.yaml` point to a unified **DBDIR**. To set this up, run:

```bash
metalink download-database -d db_dir
```

> [!IMPORTANT]
> `metalink download-database` verifies the required conda environments **before** downloading anything: the `metalink-main-0.5` environment (plus the environment of each selected database's tool) must already exist, otherwise the command exits with an error listing the missing environments. Create the workflow environments first (see [Workflow Environment Setup](#workflow-environment-setup)).

This downloads all databases into a fixed layout under **DBDIR**. No manual path editing is needed unless you want to override specific databases.

#### Custom paths

If you already have a compatible version of any database stored elsewhere (e.g., a team-shared location or a previous download), you can override its path by setting the **absolute path** directly in `config.<mode>.yaml`. **Once an absolute path is explicitly specified in the config, Metalink will use that path directly and ignore the default DBDIR location for that database.** You do not need to run `metalink download-database` for databases with custom paths.

> [!NOTE]
> If you override only some databases, the remaining ones will still be resolved relative to the default **DBDIR**. Ensure those databases exist at the default location, or override their paths as well.

#### Default path layout
The default DBDIR layout (used by `out_dir/config/config.<mode>.yaml`) is shown below. You can use a different layout, but then you must update the paths in the config accordingly.

During and after `metalink download-database`, the following directories are created under **DBDIR**:

```text
DBDIR/
├── kraken2_taxonomy_db/          # Metalink kraken2 taxonomy DB
│   └── v20250930/                # Build version
│       ├── kraken2_raw/          # Default
│       ├── kraken2_16GB/         # Optional
│       ├── kraken2_64GB/         # Optional
│       ├── kraken2_256GB/        # Optional
│       └── lineage/              # Metalink custom unified-taxonomy lineage only
├── kraken2_function_db/          # Metalink kraken2 function DB (LCFH)
│   └── v20250930/                # Build version
│       ├── kraken2_raw/          # Default
│       ├── kraken2_16GB/         # Optional
│       └── lineage/              # Metalink custom LCFH lineage only
├── cat_pack_db/                  # Metalink-customized CAT DB
│   └── v20250930/                # Build version
│       ├── cat_pack_gtdb_ncbi_ictv/
│       │   ├── db/
│       │   └── tax/
│       └── cat_pack_ictv/
│           ├── db/
│           └── tax/
├── eggnog_db/                    # eggNOG-mapper data
│   └── v5.0.2/
│       ├── eggnog_proteins.dmnd
│       └── mmseqs/
├── gtdbtk_db/                    # GTDB-Tk reference data
│   └── R226/
├── checkm2_db/                   # CheckM2 database
│   └── v1.1.0/
│       └── uniref100.KO.1.dmnd
├── checkm_db/                    # CheckM database (only used with quality_method = checkm_checkm2)
│   └── checkm_data_2015_01_16/
├── checkv_db/                    # CheckV database
│   └── checkv-db-v1.5/
├── genomad_db/                   # geNomad database
│   └── genomad_db_v1.9/
├── gunc_db/                      # GUNC database
│   └── gunc_db_progenomes3.dmnd
├── virsorter2_db/                # VirSorter2 database
│   └── v2.2.4/
├── vibrant_db/                   # VIBRANT database
│   └── v1.2.1/
│       ├── databases/
│       └── files/
├── iphop_db/                     # iPHoP database
│   └── Jun_2025_pub_rw/
├── downloads/                    # Downloaded archives (kept unless --delete-archives)
├── logs/                         # Download and setup logs
├── markers/                      # Completion flags
├── config/                       # config.download.yaml used for the run
├── .metalink_db_sizes.yaml       # Downloaded kraken2 size variants used for auto-detection
└── .metalink_db_bundle.yaml      # Installed bundle version
```

#### Which databases do I need?

- **Base mode (`b`)**: CheckM2 is required for bin quality control; GUNC is optional and enabled by default.
- **Kraken2 databases**: `r`, `c`, `cr`, `mc`, `mcr`, `vc`, `vcr`, `vmc`, and `vmcr` need the full databases by default. Default `m`, `v`, `vm`, and `pmr` workflows need only the Metalink custom `kraken2_lineage` files.
- **Table labels**: **Default** marks the standard workflow; **Conditional** marks a resource needed only when the stated method or analysis is enabled.

| Database / download option | Version / variant | Default / conditional usage | Disk space | Approx. RAM |
|------------------------------------------|-------------------|----------------------------|------------|-------------|
| CheckM2<br>`checkm2_db` | v1.1.0 | **Default:** `b`, `m`, `mc`, `mcr`, `vm`, `vmc`, `vmcr`, `pmr --mags m`/`vm` | ~2.9 GB | — |
| CheckM<br>`checkm_db` | 2015_01_16 | **Conditional:** `--bin-quality-method checkm_checkm2` | ~1.4 GB | — |
| GUNC<br>`gunc_db` | progenomes_3 | **Default:** same modes as CheckM2, unless disabled with `--bin-gunc-skip` | ~46 GB | — |
| GTDB-Tk<br>`gtdbtk_db` | R226 | **Default:** mMAG taxonomy in `m`, `mc`, `mcr`, `vm`, `vmc`, `vmcr`, `pmr --mags m`/`vm`<br>**Conditional:** adding custom mMAGs to an iPHoP host database | ~139 GB | — |
| Metalink-customized Kraken2 + Bracken taxonomy DB<br>`kraken2_taxonomy_db` | v20250930 / `kraken2_16GB`<br>v20250930 / `kraken2_64GB`<br>v20250930 / `kraken2_256GB`<br>v20250930 / `kraken2_raw` (default) | **Default:** full DB for taxonomy classification in `r`, `c`, `cr`, `mc`, `mcr`, `vc`, `vcr`, `vmc`, `vmcr`<br>**Conditional:** `m`, `v`, `vm`, `pmr --mags m`/`v`/`vm` use only the Metalink custom taxonomy lineage file instead of the full DB | ~35 GB<br>~79 GB<br>~256 GB<br>~652 GB | ~15 GB<br>~60 GB<br>~240 GB<br>~640 GB |
| Metalink-customized Kraken2 function DB (LCFH)<br>`kraken2_function_db` | v20250930 / `kraken2_16GB`<br>v20250930 / `kraken2_raw` (default) | **Default:** full DB for function classification in `r`, `c`, `cr`, `mc`, `mcr`, `vc`, `vcr`, `vmc`, `vmcr`<br>**Conditional:** `m`, `vm`, `pmr --mags m`/`vm` need the full DB with `MAGs_function_classify_method = kraken2`; with `emapper`, only the Metalink custom LCFH lineage file is needed | ~29 GB<br>~74 GB | ~15 GB<br>~60 GB |
| **Metalink-customized lineage files** (unified taxonomy + LCFH)<br>`kraken2_lineage` | v20250930 | **Default:** lineage-only files for `m`, `v`, `vm`, `pmr --mags m`/`v`/`vm`<br> | ~70 MB | — |
| Metalink-customized CAT/BAT databases<br>`cat_pack_db` | v20250930 | **Default:** virus taxonomy in `v`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`, `pmr --mags v`/`vm`<br>**Conditional:** contig taxonomy with `CAT_pack`; mMAG taxonomy with `BAT` | ~198 GB | — |
| eggNOG-mapper<br>`eggnog_db` | v5.0.2 | **Default:** mMAG function in `m`, `mc`, `mcr`, `vm`, `vmc`, `vmcr`, `pmr --mags m`/`vm`<br>**Conditional:** read/contig function with `emapper` | ~59 GB | — |
| geNomad<br>`genomad_db` | v1.9 | **Default:** virus identification with `genomad`<br>**Conditional:** `genomad_vs_vb`; adding custom mMAGs to an iPHoP host database | ~1.4 GB | — |
| CheckV<br>`checkv_db` | v1.5 | **Default:** `v`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`, `pmr --mags v`/`vm` | ~6.4 GB | — |
| VirSorter2<br>`virsorter2_db` | v2.2.4 | **Conditional:** virus identification with `vs_vb` or `genomad_vs_vb` | ~12 GB | — |
| VIBRANT<br>`vibrant_db` | v1.2.1 | **Default:** virus modes under every identification method, including annotation, AMG summaries, and visualization | ~8.0 GB | — |
| iPHoP<br>`iphop_db` | Jun_2025_pub_rw | **Default:** sample-level host prediction in virus modes<br>**Conditional:** project-level iPHoP with `--run-project` | ~294 GB | — |


#### Quick setup

**1. Download the databases**

Download all Metalink-built and third-party databases:

```bash
# -n for dry run
metalink download-database -d db_dir
```

Or download only selected databases by listing comma-separated names:

```bash
metalink download-database -d db_dir --databases kraken2_taxonomy,kraken2_function,cat_pack_db
```

For `m`, `v`, `vm`, and `pmr` under default settings, download the lightweight alternative (**Metalink custom unified-taxonomy and LCFH lineage files**) instead of the full Kraken2 archives:

```bash
metalink download-database -d db_dir --databases kraken2_lineage
```

**2. Choose Kraken2 database sizes (optional)**

The default size is `kraken2_raw`. Available sizes: taxonomy `kraken2_16GB` / `kraken2_64GB` / `kraken2_256GB` / `kraken2_raw`; function `kraken2_16GB` / `kraken2_raw`.

> [!NOTE]
> The reduced kraken2 variants (`kraken2_16GB` / `64GB` / `256GB`) are built with `kraken2-build --max-db-size`, so their coverage is lower than that of the full database (`kraken2_raw`).

To download or switch to a smaller variant, run:

```bash
metalink download-database -d DBDIR \
    --databases kraken2_taxonomy,kraken2_function \
    --kraken2-taxonomy-db-size kraken2_16GB \
    --kraken2-function-db-size kraken2_16GB
```

This updates `.metalink_db_sizes.yaml`. Generate a new analysis config to use the selected size:

```bash
metalink c -i sample.tsv -d DBDIR -w out_dir --generate-config
```

**3. Customize the download configuration (optional)**

`download-database` writes its options to `db_dir/config/config.download.yaml`. To change the database selection, size variants, or conda environment names:

```bash
metalink download-database --generate-config -d db_dir
# edit db_dir/config/config.download.yaml, then:
metalink download-database -c db_dir/config/config.download.yaml
```

**4. Use the databases in analysis (optional)**

You can manually edit `out_dir/config/config.<mode>.yaml` so that all `Directory.database.*` paths point to your DBDIR.

#### Manual download of Metalink-built databases


If you prefer to download the Metalink-built archives yourself, place each archive at its expected path under `DBDIR/downloads/` together with its `.md5` checksum file, then run `metalink download-database` as usual: archives that are already present are **not re-downloaded** — they are checksum-verified and extracted into the [default layout](#default-path-layout). Archives are **kept** in `downloads/` by default (or you can pass `--delete-archives` to remove them after successful extraction).

> [!TIP]
> The Metalink-built databases are hosted on an institutional mirror in mainland China. Users in mainland China typically get full speed with a single-connection download (`wget`); users in other regions are advised to install **aria2c** and download with multiple concurrent connections (e.g., `-x 4 -s 4`), which is considerably faster over long-distance links.

Example (kraken2 function DB, `kraken2_16GB` variant):

```bash
# 1. Download the archive and its .md5 checksum into DBDIR/downloads/
conda activate metalink-main-0.5
mkdir -p db_dir/downloads/kraken2_function_db/v20250930

# With wget (single connection; typically full speed in mainland China):
wget -c -O db_dir/downloads/kraken2_function_db/v20250930/kraken2_16GB.tar.gz \
    "https://dme3lab1metalink.sjtu.edu.cn/v20250930/kraken2_function_db/kraken2_16GB.tar.gz"
wget -q -O db_dir/downloads/kraken2_function_db/v20250930/kraken2_16GB.tar.gz.md5 \
    "https://dme3lab1metalink.sjtu.edu.cn/v20250930/kraken2_function_db/kraken2_16GB.tar.gz.md5"

# Or with aria2c (multiple connections; recommended outside mainland China):
aria2c -x 4 -s 4 -k 4M --file-allocation=none --max-tries=10 --retry-wait=5 -c \
    -d db_dir/downloads/kraken2_function_db/v20250930 -o kraken2_16GB.tar.gz \
    "https://dme3lab1metalink.sjtu.edu.cn/v20250930/kraken2_function_db/kraken2_16GB.tar.gz"
aria2c -c \
    -d db_dir/downloads/kraken2_function_db/v20250930 -o kraken2_16GB.tar.gz.md5 \
    "https://dme3lab1metalink.sjtu.edu.cn/v20250930/kraken2_function_db/kraken2_16GB.tar.gz.md5"

# 2. Let Metalink verify, extract and register the database (download is skipped).
#    First do a dry run (-n; -p prints the shell commands): the job list must
#    contain ONLY setup_kraken2_function. If download_kraken2_function appears,
#    the archive is not at the expected path — fix that before the real run.
conda activate metalink-0.5.5
metalink download-database -d db_dir --databases kraken2_function --kraken2-function-db-size kraken2_16GB -pn # dry run
metalink download-database -d db_dir --databases kraken2_function --kraken2-function-db-size kraken2_16GB
```

Download URLs of the Metalink-built databases (bundle v20250930); append `.md5` to any URL for its checksum file:

| Database | Variant | URL | Path under `DBDIR/downloads/` |
|----------|---------|-----|-------------------------------|
| kraken2 taxonomy DB | `kraken2_raw` (default) | `https://dme3lab1metalink.sjtu.edu.cn/v20250930/kraken2_taxonomy_db/kraken2_raw.tar.gz` | `kraken2_taxonomy_db/v20250930/kraken2_raw.tar.gz` |
| kraken2 taxonomy DB | `kraken2_16GB` | `https://dme3lab1metalink.sjtu.edu.cn/v20250930/kraken2_taxonomy_db/kraken2_16GB.tar.gz` | `kraken2_taxonomy_db/v20250930/kraken2_16GB.tar.gz` |
| kraken2 taxonomy DB | `kraken2_64GB` | `https://dme3lab1metalink.sjtu.edu.cn/v20250930/kraken2_taxonomy_db/kraken2_64GB.tar.gz` | `kraken2_taxonomy_db/v20250930/kraken2_64GB.tar.gz` |
| kraken2 taxonomy DB | `kraken2_256GB` | `https://dme3lab1metalink.sjtu.edu.cn/v20250930/kraken2_taxonomy_db/kraken2_256GB.tar.gz` | `kraken2_taxonomy_db/v20250930/kraken2_256GB.tar.gz` |
| kraken2 function DB (LCFH) | `kraken2_raw` (default) | `https://dme3lab1metalink.sjtu.edu.cn/v20250930/kraken2_function_db/kraken2_raw.tar.gz` | `kraken2_function_db/v20250930/kraken2_raw.tar.gz` |
| kraken2 function DB (LCFH) | `kraken2_16GB` | `https://dme3lab1metalink.sjtu.edu.cn/v20250930/kraken2_function_db/kraken2_16GB.tar.gz` | `kraken2_function_db/v20250930/kraken2_16GB.tar.gz` |
| CAT_pack DB | — | `https://dme3lab1metalink.sjtu.edu.cn/v20250930/cat_pack_db.tar.gz` | `cat_pack_db/v20250930.tar.gz` |

**Already have the databases extracted?** This applies if you extracted an archive by hand, or synced a database directory from another machine (a colleague, a group server, a previous Metalink installation). Do **not** run `metalink download-database` for those databases — their archives are not in `downloads/`, so the workflow would re-download everything. Instead, point the analysis at the existing files via `out_dir/config/config.<mode>.yaml`:

- **Standard DBDIR layout + default size (`kraken2_raw`)**: nothing special to do — set `Directory.database.DBDIR` to the database root and run any analysis mode directly.
- **Standard layout + a non-default kraken2 size** (e.g. `kraken2_16GB`): if `.metalink_db_sizes.yaml` records the downloaded size, Metalink detects it automatically. Otherwise set `Directory.database.kraken2_taxonomy_db_size: kraken2_16GB` (and/or `kraken2_function_db_size`) explicitly. If neither an explicit config value nor a recorded size is available, Metalink falls back to `kraken2_raw`.
- **Any other location**: set the individual database entries as absolute paths (see [Custom paths](#custom-paths)).

When syncing from another machine, prefer copying the **archives** (`.tar.gz`) rather than extracted trees: you can then drop them into `DBDIR/downloads/` and use the manual-download flow above, which gives you md5 verification and correct extraction for free. If you sync extracted files instead, make sure the database versions match the bundle pinned to your Metalink release (v20250930 for Metalink 0.5.5) — databases built for older releases may be silently incompatible.

---


## Input File Formats

Metalink uses an input sample sheet (`sample.tsv`) in TSV (tab-separated values) format to define all samples, supporting both **paired-end** and **single-end** reads. You can download and edit the [sample.tsv](sample.tsv) template, which contains five samples and the columns used by different read types, skip levels, and multi-sample binning.

### Paired-end Format

| sample | read_1 | read_2 |
|--------|--------|--------|
| sample1 | /path/to/sample1_r1.fastq.gz | /path/to/sample1_r2.fastq.gz |
| sample2 | /path/to/sample2_R1.fastq.gz | /path/to/sample2_R2.fastq.gz |
| sample3 | /path/to/sample3_read1.fq.gz | /path/to/sample3_read2.fq.gz |

### Single-end Format (short single-end or long read)

| sample | read_s |
|--------|--------|
| sample1 | /path/to/sample1.fastq.gz |
| sample2 | /path/to/sample2.fastq.gz |

### Advanced Format (pre-computed contigs and/or MAGs)
For skip-level ≥ 2, you can provide pre-computed contigs and/or MAGs. See [Skip-Level: Reusing Pre-Computed Results](#skip-level-reusing-pre-computed-results)

| sample | read_1 | read_2 | contig_file | mMAG_dir |
|--------|--------|--------|-------------|----------|
| sample1 | /path/to/sample1_r1.fastq.gz | /path/to/sample1_r2.fastq.gz | /path/to/sample1.contigs.fa | /path/to/sample1_mags_dir/ |
| sample2 | /path/to/sample2_r1.fastq.gz | /path/to/sample2_r2.fastq.gz | /path/to/sample2.contigs.fa | /path/to/sample2_mags_dir/ |

For single-end or long-read samples, use a `read_s` column instead of `read_1`/`read_2` (same `contig_file` and `mMAG_dir` columns apply).

> [!IMPORTANT]
>- Supports `.fastq.gz` and `.fq.gz` extensions.
>- The input sample sheet (`sample.tsv`) is validated when the workflow starts: it must be tab-separated, contain a `sample` column plus the columns required by your read type and skip-level (`read_1`/`read_2` for paired, `read_s` for single-end/long reads, `contig_file` for skip-level ≥ 2, `mMAG_dir` for skip-level ≥ 3), and required columns must not be empty. At skip-level 3, `pmr --mags m` does not require `contig_file`, and v-only modes do not require `mMAG_dir`.
>- Sample names, and headers of all FASTA files (contigs, MAGs), must **not** contain `---` (reserved as the internal `sample---contig` / `genome---ORF` delimiter);.
>- MAG directories should contain `.fa` files.
>- For skip-level 3, contig IDs in MAG files must match those in the original contigs file. Custom mMAG collections in `pmr` are exempt from this matching requirement (see [Custom mMAG collections in pmr](#advanced-skip-level-use-cases)), but contig IDs of MAGs must be unique both within each `mMAG_dir` and across all `mMAG_dir`s used in the project.

---


## Analysis Modes

Metalink supports 14 analysis modes. The hierarchy reflects analytical level inclusion and viral scope:

### Mode Hierarchy

```
b (base)
├── r (read)            → read-based direct analysis
├── c (contig)          → contig taxonomy/function
│   └── cr              → c + unmapped read analysis
├── m (mMAG)            → mMAG quality/taxonomy/function/drep/coverage
│   ├── mc              → m + contig analysis
│   └── mcr             → m + contig + read analysis
├── v (vMAG)            → viral identification/clustering/host/coverage
│   ├── vc              → v + contig taxonomy/function
│   ├── vcr             → v + contig + read analysis
│   ├── vm              → v + m + vMAG–mMAG integration
│   ├── vmc             → vm + contig analysis
│   └── vmcr            → vm + contig + read analysis (full integration)
└── pmr                 → project-level pooled MAG reference + read analysis
    ├── --mags m        → pooled mMAGs (dRep ANI 95%) + reads
    ├── --mags v        → pooled vMAGs (vClust ANI 95%) + reads
    └── --mags vm       → pooled mMAGs + vMAGs (deduplicated) + reads
```

### Mode Details

All modes except read-only (`r`) depend on the base workflow (`b`) for contig assembly, and binning-related modes (`m`, `mc`, `mcr`, `pmr --mags m`/`vm`, `vm`, `vmc`, `vmcr`) additionally run the base mMAG binning workflow. All virus-related modes additionally depend on the virus mode (`v`) for viral prediction and viral binning workflows.

#### `b` — Base Analysis

Steps:
1. Raw read statistics (seqkit)
2. Trimming and QC (automatically selected by `--read-type`):
   - **Paired-end / single-end DNA short reads** (`paired`, `single`): fastp
   - **Paired-end / single-end RNA short reads** (`paired-rna`, `single-rna`): fastp
   - **Long reads** (`pacbio-raw`, `pacbio-corr`, `pacbio-hifi`, `nano-raw`, `nano-corr`, `nano-hq`): fastplong
3. Assembly (automatically selected by `--read-type`; validated against `--assembly-method`):
   - **Paired-end short reads**: MEGAHIT (default runs `meta-sensitive`), spades (default runs `metaSPAdes` for metagenomes and `rnaSPAdes` for metatranscriptomes)
   - **Single-end short reads**: MEGAHIT
   - **Long reads (PacBio / Nanopore)**: metaFlye (supports `pacbio-raw`, `pacbio-corr`, `pacbio-hifi`, `nano-raw`, `nano-corr`, `nano-hq`)
4. Contig length filtering
5. Read mapping (minibwa / bwa-mem2 / bwa mem / strobealign)
6. BAM summary (SAMtools)
7. Binning with any combination of 20 binning configuration IDs: nine `s-` single-sample binners, nine `m-` multi-sample binners using cross-mapping coverage, and `c-semibin2`/`c-vamb` for contig-concatenated multi-sample binning
8. Bin refinement (Binette by default; MetaWRAP optionally)
9. MAG quality assessment in the base chain, selected with `--bin-quality-method checkm2|checkm_checkm2`, corresponding to `Params_b_sample.06_bin_checkm.quality_method` in the config:
   - `checkm2` (default): required by Binette and also supported for MetaWRAP; used for external MAG assessment, dRep genome information, and downstream quality gates.
   - `checkm_checkm2`: available only with MetaWRAP refinement; CheckM controls refinement, completeness/contamination thresholds, and dRep genome information, while CheckM2 reports are additionally produced for manual verification.
10. GUNC chimerism detection (default enabled): runs after CheckM2 in both `b-binning` and `b-pass_binning` chains. Bins not pass GUNC are excluded from downstream MAG analysis. Disable with `--bin-gunc-skip` or `Params_b_sample.06_bin_gunc.enable: false`.
11. Depth estimation with CoverM for the base workflow and BAM-backed binning; strobealign AEMB is also available for supported multi-sample binners
12. Pyrodigal gene prediction on contigs and bins

#### `c` — Contig Analysis

Additional steps:
- Contig taxonomy classification (CAT_pack or kraken2)
- Contig function classification (eggNOG-Mapper or kraken2 against LCFH)
- Merge taxonomy + function + depth
- Taxonomic visualization (stacked barplots)
- Functional visualization

#### `cr` — Contig-Read Analysis

Additional steps:
- Extract unmapped reads from BAM
- Trim and merge unmapped reads (fastp with `--merge`)
- ORF prediction on unmapped reads (FragGeneScanRs)
- Taxonomy classification (kraken2)
- Function classification (kraken2 against LCFH or eggNOG-Mapper)
- Merge contig + read results

#### `r` — Read Analysis

Steps:
- Optional read downsampling (seqkit sample)
- Trim and merge reads (if paired-end) (fastp)
- ORF prediction (FragGeneScanRs)
- Taxonomy classification (kraken2 + Bracken)
- Function classification (kraken2 against LCFH or eggNOG-Mapper)
- Merge results

#### `m` — mMAG Analysis

Additional steps:
- Reuse the base-chain CheckM2 report (or CheckM + CheckM2 reports with `--bin-quality-method checkm_checkm2`)
- Taxonomy (GTDB-Tk or CAT_pack BAT mode)
- Sample-level dereplication (dRep at 99% and 95% ANI)
- Coverage estimation (CoverM: `trimmed_mean` or `mean`)
- Function annotation (eggNOG-Mapper or kraken2 against LCFH)
- Merge taxonomy + function + coverage

#### `mc` / `mcr` — Integrated MAG Modes

These extend `m` with contig and/or read analysis at sample level. The mcr mode implements the pipeline: clean reads → contigs → mMAGs → read mapping → unassembled reads → overlap-based deduplication → unified taxonomic-functional profiles.

#### `v` — vMAG Analysis

Additional steps:
- Viral identification (geNomad by default; VirSorter2 + CheckV + VIBRANT or union available as options)
- Prophage prediction (Modified ViWrap scripts)
- Viral contig taxonomy (CAT_pack)
- Viral read mapping and coverage (minibwa / bwa-mem2 / bwa mem / strobealign + SAMtools)
- Viral binning (vRhyme)
- CheckV quality assessment
- Sample-level viral clustering (vClust)
- Host prediction (iPHoP)
- vMAG taxonomy (CAT_pack BAT)
- vMAG coverage (CoverM)

#### `vm` — vMAG + mMAG Integrated Analysis

`vm` runs the **complete** `v` and `m` workflows and adds a dedicated vMAG–mMAG integration layer:

- All `m` steps: CheckM2 and/or CheckM quality assessment, GTDB-Tk/BAT taxonomy, within-sample dRep (99% and 95% ANI), CoverM/AEMB coverage, mMAG function annotation.
- All `v` steps: viral identification, vRhyme binning, CheckV, vClust, iPHoP, vMAG taxonomy and coverage.
- **Joint vMAG–mMAG profiling**: mMAGs passing the selected quality-method completeness/contamination filter and vMAGs passing the CheckV quality filter are merged into unified taxonomic–functional profiles (`05_merge_tax_fun_depth/`), including a vMAG/mMAG–contig taxonomy consistency check (`MAG_contig_consistency/`).
- **Workflow-derived host prediction**: unlike `v`, `vm` can supply iPHoP with the dereplicated mMAGs produced by the workflow itself (`--virus-iphop-custom-mags-dir-project auto_drep95`, the default in `vm`; see [`v` vs `vm`: iPHoP Host Prediction Strategies](#v-vs-vm-iphop-host-prediction-strategies)).
- **Robust to missing MAGs**: pure `m` runs with no recovered mMAGs write empty outputs and a `no_mags` status. `vm` falls back to `m` when vMAGs are absent and to `v` when mMAGs are absent; if both are absent, it writes empty outputs and `no_mags` without failing. Other integrated modes fall back to available contig/read evidence, recorded in `{sample}.mode.tsv`.


#### `vc` / `vcr` / `vmc` / `vmcr` — Integrated vMAG Modes

These extend `v` with contig, read, mMAG, or full integration analysis. The `vmcr` mode implements the complete pipeline: clean reads → contigs → mMAGs + vMAGs → read mapping → unassembled reads → overlap-based deduplication → unified taxonomic-functional profiles.


#### `pmr` — Project-Level MAG + Read Analysis

- Constructs a **project-level non-redundant MAG reference** pooled from ALL samples (structurally different from the per-sample MAG modes), maps every sample's reads against it in a single pass, and integrates taxonomy × function × depth into project-level abundance matrices.
- The `--mags m|v|vm` option selects the MAG source: mMAGs (default), vMAGs, or both combined into one deduplicated reference.
- Variant details, outputs, and usage: [`pmr`: Project-Level Pooled MAGs + Reads](#pmr-project-level-pooled-mags--reads).

> [!NOTE]
> Metabolic completeness analysis (mclink R package) is implemented in 12 modes (`r`, `c`, `cr`, `m`, `mc`, `mcr`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`, `pmr`).
---


## Usage

Metalink is designed around **analysis goals** rather than individual parameters. The CLI provides extensive `--help` output for every mode; this section focuses on **which mode to choose for which analysis goal** and how to construct practical command lines.


### Choosing a Mode

Metalink modes form a progressive hierarchy. Because the workflow is built on Snakemake, **you do not need to run the base mode first**: starting from any mode (e.g. `mcr` or `vmcr`) will automatically build the full dependency graph and execute all required upstream steps (`b`, assembly, mapping, binning, etc.) in the same working directory (`-w`). Completed steps are cached, so you can also run modes sequentially into the same directory if you prefer to inspect intermediate results.

#### Mapping rate as a guide for mode selection

After running `metalink b -i sample.tsv --run-project`, the project-level mapping summary (one row per sample) and summary figure are written to `results/b-project/04_bam_summary/{project}.bam_mapping_summary.tsv` and `.pdf`, respectively. For `metalink pmr --mags m --pmr-depth-source bam -i sample.tsv --run-project`, the corresponding files are `results/pmr_m-project/04_bam_summary/{project}.bam_mapping_summary.tsv` and `.pdf`.

If you are not yet familiar with your data, the `mapping_rate` column offers a suggested reference (not a strict rule) for how to continue:

- **Mapping rate ≥ 95%**: most reads are assembled into contigs — contig-based modes (`c`, `mc`, `vc`) are usually sufficient.
- **Mapping rate 50–95%**: a substantial fraction of reads may be unassembled — read-inclusive modes (`r`, `cr`, `mcr`, `vcr`, `vmcr`) are recommended so that unassembled reads are also profiled.
- **Mapping rate < 50%**: most reads are unassembled — read-inclusive modes are strongly recommended.

The summary PDF shows the sorted per-sample mapping-rate curve and the number of samples in the `<50 / 50–80 / 80–95 / ≥95` bins, so you can judge at a glance how many samples meet the threshold.

#### Progressive Workflow (Optional)

**Microbial analysis paths**

```bash
# Path A: contig-focused (no MAGs)
metalink c  -i sample.tsv -d db_dir -w out_dir -j 4 --run-project
metalink cr -i sample.tsv -d db_dir -w out_dir -j 4 --run-project

# Path B: MAG-focused
metalink m   -i sample.tsv -d db_dir -w out_dir -j 4 --run-project
metalink mc  -i sample.tsv -d db_dir -w out_dir -j 4 --run-project
metalink mcr -i sample.tsv -d db_dir -w out_dir -j 4 --run-project

# Path C: MAG + reads
metalink pmr -i sample.tsv -d db_dir -w out_dir -j 4 --run-project
# Need a virus abundance matrix?            → metalink pmr --mags v  ...
# Joint mMAG + vMAG quantification in one mapping pass → metalink pmr --mags vm ...
```

**Virus-related analysis paths**

```bash
# Path D: viral contig-focused (no MAGs)
metalink v   -i sample.tsv -d db_dir -w out_dir -j 4 --run-project  # optional
metalink vc  -i sample.tsv -d db_dir -w out_dir -j 4 --run-project
metalink vcr -i sample.tsv -d db_dir -w out_dir -j 4 --run-project

# Path E: viral MAG-focused
metalink vm   -i sample.tsv -d db_dir -w out_dir -j 4 --run-project
metalink vmc  -i sample.tsv -d db_dir -w out_dir -j 4 --run-project
metalink vmcr -i sample.tsv -d db_dir -w out_dir -j 4 --run-project
```
> [!IMPORTANT]
> Snakemake resolves the entire DAG for the requested mode. If upstream outputs (e.g. trimmed reads, contigs, MAGs) already exist in the working directory, they are reused; otherwise they are generated automatically.

### Mode-Specific Differences and Special Cases


#### `r`: Read-Only Profiling

The `r` mode is independent of assembly and binning. It performs direct taxonomic and functional profiling on reads without any assembly- or binning-level steps. This makes it ideal for:

- **Metatranscriptomes** (after rRNA removal).
- **Quick profiling** when assembly is not needed or not feasible
- **Low-biomass samples** where assembly yields few contigs

```bash
# r mode: direct read profiling (no assembly, no binning)
metalink r -i sample.tsv -d db_dir -w out_dir -j 4 --run-project

# r mode with target stage control (taxonomy only, function only, or both)
metalink r -i sample.tsv -d db_dir -w out_dir -j 4 --run-project --target-stage taxonomy               # Taxonomy only
metalink r -i sample.tsv -d db_dir -w out_dir -j 4 --run-project --target-stage function               # Function only
metalink r -i sample.tsv -d db_dir -w out_dir -j 4 --run-project --target-stage taxonomy_and_function  # Taxonomy and function (not merge)
metalink r -i sample.tsv -d db_dir -w out_dir -j 4 --run-project --target-stage all                    # Taxonomy and function (merge)
```

#### `c`: Contig-Only Profiling

Like `r` mode, `c` mode supports `--target-stage` to stop after a classification stage:

```bash
# c mode with target stage control (taxonomy only, function only, or both)
metalink c -i sample.tsv -d db_dir -w out_dir -j 4 --run-project --target-stage taxonomy               # Taxonomy only
metalink c -i sample.tsv -d db_dir -w out_dir -j 4 --run-project --target-stage function               # Function only
metalink c -i sample.tsv -d db_dir -w out_dir -j 4 --run-project --target-stage taxonomy_and_function  # Taxonomy and function (not merge)
metalink c -i sample.tsv -d db_dir -w out_dir -j 4 --run-project --target-stage all                    # Taxonomy and function (merge)
```

Each non-`all` stage merges its classification results with contig depth to produce abundance profiles. See [Contig mode (`c`) sample layout](#contig-mode-c-sample-layout-extends-b) for the full file layout of these stage-specific outputs.

#### Standalone Taxonomy and Function Classification

For read- or contig-level profiling with `--target-stage taxonomy`, only the taxonomy Kraken2 database and its lineage file are required. With `--target-stage function`, only the function Kraken2 database and its lineage file are required. Third-party databases such as GTDB-Tk, CheckM2, eggNOG, and the virus tools are not required for these `r`/`c` profiling endpoints; use the commands shown in the preceding `r` and `c` sections.

To annotate your own sequences without calculating abundance profiles, call Kraken2 directly as follows.

**Taxonomy-only classification**

```bash
kraken2 --threads 40 \
    --db db_dir/kraken2_taxonomy_db/v20250930/kraken2_raw/ \
    --use-names \
    --confidence 0.7 \
    --report tax.report.tsv \
    contigs.fna > tax.annotations.tsv
```

`tax.report.tsv` is the summary report. `tax.annotations.tsv` contains per-sequence classifications: column 2 is the sequence ID, and column 3 is the assigned taxon name with its taxid. The taxid-to-taxonomy mapping is stored in `db_dir/kraken2_taxonomy_db/v20250930/kraken2_raw/taxonomy/taxid_tax_lineage.tsv.gz`.

**Function-only classification**

Predict ORFs with Pyrodigal, then classify their nucleotide sequences against the Metalink LCFH database:

```bash
pyrodigal -i contigs.fna -d genes.ffn -a genes.faa -p meta

kraken2 --threads 40 \
    --db db_dir/kraken2_function_db/v20250930/kraken2_raw/ \
    --use-names \
    --confidence 0.05 \
    --report fun.report.tsv \
    genes.ffn > fun.annotations.tsv
```

`fun.report.tsv` is the summary report. `fun.annotations.tsv` contains per-sequence classifications: column 2 is the sequence ID, and column 3 is the assigned KO with its funid in the LCFH hierarchy, although Kraken2 labels it as taxid. The funid-to-KO mapping is stored in `db_dir/kraken2_function_db/v20250930/kraken2_raw/taxonomy/taxid_fun_lineage.tsv.gz`.

#### `v` vs `vm`: iPHoP Host Prediction Strategies

The most important difference between `v` (viral-only) and `vm` (viral + microbial) modes is **iPHoP host prediction configuration**:

| Mode | iPHoP custom_MAGs_dir Options | Behavior |
|------|------------------------------|----------|
| `v`, `pmr --mags v` | `none` (default) or **user-defined path** only | Host prediction with iphop default database or user-provided genomes |
| `vm`,`pmr --mags vm` | `none`, `auto_drep99`, `auto_drep95` (default), or **user-defined path** | Automatically uses dereplicated microbial MAGs from the workflow for host prediction; `auto_drep99` uses 99% ANI dereplicated mMAGs, `auto_drep95` uses 95% ANI |


```bash
# v mode: host prediction with iphop default database
metalink v -i sample.tsv -d db_dir -w out_dir -j 4 --virus-iphop-custom-mags-dir-project none

# v mode: host prediction with external MAGs (user provides path)
metalink v -i sample.tsv -d db_dir -w out_dir -j 4 --virus-iphop-custom-mags-dir-project /path/to/external/mags/

# vm mode: host prediction with auto-derived microbial MAGs
metalink vm -i sample.tsv -d db_dir -w out_dir -j 4 --virus-iphop-custom-mags-dir-project auto_drep95
```

#### `pmr`: Project-Level Pooled MAGs + Reads

The `pmr` mode is structurally different from all other modes:

- **Other modes** (`m`, `mc`, `mcr`, `vm`, `vmc`, `vmcr`): Perform MAG binning and **sample-level** dereplication. Each sample is analyzed independently; cross-sample comparison occurs only at the project-level aggregation step.
- **pmr mode**: Constructs a **project-level non-redundant MAG reference** pooled from **ALL** samples, maps every sample's reads against this reference, and integrates taxonomy × function × depth into project-level abundance matrices.

**`--mags m|v|vm` selects the MAG source** (default `m`):

| `--mags` | MAG reference | Chains | Output directories | Cross-sample abundance matrix |
|----------|---------------|--------|--------------------|-------------------------------|
| `m` (default) | Project-level dRep mMAGs at the ANI level selected by `--pmr-drep-ani` (default 95%) | b + m-s + m-p + pmr_m | `results/pmr_m-sample/`, `results/pmr_m-project/` | `mMAG_species_abundance_matrix.tsv` |
| `v` | Project-level vClust ANI 95% vMAGs | b + v-s + v-p + pmr_v | `results/pmr_v-sample/`, `results/pmr_v-project/` | `vMAG_species_abundance_matrix.tsv` |
| `vm` | mMAGs and vMAGs combined into one reference | b + v-s + v-p + m-s + m-p + pmr_vm | `results/pmr_vm-sample/`, `results/pmr_vm-project/` | `mMAG_vMAG_species_abundance_matrix.tsv` |

Variant-specific notes:

- `--mags m` (p+mMAG+r, default): pools the project-level dRep ANI 95% mMAGs into one reference and maps every sample's reads against it, producing the cross-sample abundance matrix `mMAG_species_abundance_matrix.tsv`, the full taxonomy × function × depth downstream, mclink module completeness, and project-level visualization.
- `--mags v` (p+vMAG+r): pools the project-level vClust ANI 95% vMAGs into one reference and maps every sample's reads against it, producing the cross-sample abundance matrix `vMAG_species_abundance_matrix.tsv`, the full taxonomy × function × depth downstream, mclink module completeness, and project-level visualization.
- `--mags vm` (p+vMAG+mMAG+r) quantifies mMAGs and vMAGs jointly against one combined reference, followed by one integrated downstream. The combined reference is deduplicated before quantification: proviral regions on mMAG contigs are N-masked and fully-viral contigs in mMAGs are dropped, and host ORFs overlapping viral regions are excluded from the host KO tables. Audit outputs are written under `results/pmr_vm-project/02_quality_gate/` (`{project}.viral_intervals.bed`, `{project}.excluded_ORFs.txt`, `{project}.fully_viral_contigs.txt`).

**Quality gate**: before building the quantification reference, `pmr` runs `02_quality_gate` (config section `Params_pmr_{m,v,vm}_project → 02_quality_gate`). It filters the mMAG and vMAG sets with the thresholds below. For `--mags m`/`v` the passing genomes are linked into a gated directory (`results/pmr_m-project/02_quality_gate/{project}.mMAGs_gated/`, `results/pmr_v-project/02_quality_gate/{project}.vMAGs_gated/`); for `--mags vm` the mMAG gating is applied inside `{project}.mMAGs_masked_genomes` and vMAGs are linked into `{project}.vMAGs_gated/`. The quantification reference, depth output, and downstream taxonomy/function tables are all built from the gated set.

| Option | Description | Default |
|--------|-------------|---------|
| `--mmags-min-completeness1/2` | Minimum CheckM1/CheckM2 completeness (%) for mMAG gating | `0`  (no filtering) |
| `--mmags-max-contamination1/2` | Maximum CheckM1/CheckM2 contamination (%) for mMAG gating | `100`  (no filtering) |
| `--vmags-checkv-quality` | Minimum CheckV tier for vMAG gating, one of `Complete` / `High-quality` / `Medium-quality` / `Low-quality` / `Not-determined` | `Not-determined` (no filtering) |
| `--merge-vmags-checkv-quality` | CheckV tier filter applied when merging taxonomy × function × depth in the `vc`/`vcr`/`vm`/`vmc`/`vmcr` modes | `High-quality` |

In `checkm2` mode only the `CheckM2` thresholds are applied; in `checkm_checkm2` mode a MAG must pass both the CheckM and CheckM2 thresholds.

**`pmr` depth source**: `--pmr-depth-source aemb` is the default for all three `--mags` values. It runs `strobealign --aemb` directly on the existing gated project reference, without a prebuilt index or `pmr` BAM. The same pass yields per-contig mean depth and length-weighted per-MAG mean depth. AEMB distributes a read mapping to *n* locations with weight `1/n`. Use `--pmr-aemb-extra-args` for strobealign arguments and `--pmr-aemb-threads` for its threads. `pmr` depth selection does not alter base or other workflow mapping branches.

With `--gene-depth-source orf`, the AEMB branch additionally builds a project-level ORF FASTA from the final reference and the existing ORF coordinates, then runs a second AEMB pass for per-ORF mean depth.


```bash
# pmr mode: project-level pooled mMAGs + read mapping analysis (default, --mags m)
metalink pmr --mags m -i sample.tsv -d db_dir -w out_dir -j 4 --run-project

# virus abundance matrix: project-level vMAGs + reads
metalink pmr --mags v -i sample.tsv -d db_dir -w out_dir -j 4 --run-project

# joint mMAG + vMAG quantification against one combined reference
metalink pmr --mags vm -i sample.tsv -d db_dir -w out_dir -j 4 --run-project
```

<a id="pmr-metagenomic-metatranscriptomic-example"></a>
##### End-to-end example: metagenomic MAGs to metatranscriptomic read mapping

This example uses `pmr --mags m` in two consecutive runs:

1. Build a project-level non-redundant mMAG reference from all metagenomic samples and map the metagenomic reads to that reference.
2. Reuse the resulting mMAGs as the reference for metatranscriptomic read mapping. With `--skip-level 3`, Metalink skips trimming, assembly, and binning, so provide clean, rRNA-depleted metatranscriptomic reads.

**Step 1: metagenomic analysis and mMAG reference construction**

The tab-separated `sample.MetaG.list` contains the metagenomic samples and their paired-end reads:

```text
sample	read_1	read_2
MetaG_sample1	/path/to/MetaG_sample1_R1.fastq.gz	/path/to/MetaG_sample1_R2.fastq.gz
MetaG_sample2	/path/to/MetaG_sample2_R1.fastq.gz	/path/to/MetaG_sample2_R2.fastq.gz
```

```bash
metalink pmr \
  --mags m \
  --pmr-depth-source bam \
  --gene-depth-source orf \
  --delete-bam \
  --binning-depth-source aemb \
  --binning-tools m-metabat2,m-maxbin2,m-concoct,m-metabinner,m-semibin2,m-vamb \
  --read-type paired \
  -i sample.MetaG.list \
  --db-dir /data/database/metalink_db \
  -w ./MetaG/ \
  --verbose --run-project -p -j 30 --ri -k \
  > Metalink_MetaG.log 2>&1
```

**Step 2: metatranscriptomic read mapping to the metagenomic mMAGs**

In `sample.MetaT.list`, set `read_1` and `read_2` to the clean, rRNA-depleted metatranscriptomic reads, and set `mMAG_dir` to a directory containing the `.fa` mMAG files generated in Step 1. To reuse the default project-level 95% ANI dereplicated reference, use `./MetaG/results/m-project/01_drep_project_95/{project}/dereplicated_genomes/`, replacing `{project}` with the project name; with `--pmr-drep-ani 99`, use `01_drep_project_99` instead. Multiple samples may point to the same mMAG directory. For `pmr --mags m --skip-level 3`, `contig_file` is not required.

```text
sample	read_1	read_2	mMAG_dir
MetaT_sample1	/path/to/MetaT_sample1_R1.fastq.gz	/path/to/MetaT_sample1_R2.fastq.gz	/path/to/metagenomic_mags/
MetaT_sample2	/path/to/MetaT_sample2_R1.fastq.gz	/path/to/MetaT_sample2_R2.fastq.gz	/path/to/metagenomic_mags/
```

```bash
metalink pmr \
  --mags m \
  --skip-level 3 \
  --pmr-depth-source bam \
  --gene-depth-source orf \
  --delete-bam \
  --read-type paired \
  -i sample.MetaT.list \
  --db-dir /data/database/metalink_db \
  -w ./MetaT/ \
  --verbose --run-project -p -j 30 --ri -k \
  > Metalink_MetaT.log 2>&1
```

### Skip-Level: Reusing Pre-Computed Results

Use `--skip-level` (0–3) to skip upstream steps if you already have pre-computed results:

| Skip-level | Skips | Required Inputs | Use Case |
|------------|-------|-----------------|----------|
| `0` (default) | Nothing | Raw FASTQ.GZ | Start from raw reads |
| `1` | Trimming (`fastp` / `fastplong`) | Clean FASTQ.GZ | Pre-trimmed reads available |
| `2` | Trimming + Assembly (`megahit` / `SPAdes` / `metaflye`) | Clean FASTQ.GZ + Contigs | Pre-assembled contigs available |
| `3` | Trimming + Assembly + Binning | Clean FASTQ.GZ + Contigs + mMAGs | Pre-binned mMAGs available |

Here, **clean reads** refers to reads that you consider already trimmed; at `--skip-level 1` or higher, Metalink uses the supplied FASTQ files directly and does not run `fastp` or `fastplong`.

> [!NOTE]
> - The choice of `--read-type` determines both the trimming tool and the allowed assembler at skip-level `0` and `1`.
> - When using externally assembled contigs, the FASTA requirements in [Input File Formats](#input-file-formats) apply: contig IDs must not contain `---` (reserved as internal delimiter), and MAG contig IDs must match the original contigs file when skip-level `3` is used.
> - For `v`/`vc`/`vcr` and `pmr --mags v`, skip-level `3` has the same input requirements as skip-level `2` (these modes do not use mMAGs).
> - Virus prediction and annotation (geNomad, VirSorter2, VIBRANT, CheckV, iPHoP, viral taxonomy/function annotation) are **not** affected by `--skip-level`: they always run, and there is currently no option to supply pre-computed vMAGs.

#### Advanced skip-level use cases

Metalink's built-in assembler (MEGAHIT, SPAdes, and metaFlye) and binner combinations (MetaBAT2, MaxBin2, CONCOCT, MetaBinner, COMEBin, SemiBin2, VAMB, MetaDecoder, and MetaCAT) cover the most common scenarios. For workflows that require tools or parameters not directly exposed by Metalink, use `--skip-level` to inject externally generated results and continue with Metalink's downstream taxonomy, function, and integration analyses.

| Use case | Skip-level | What you provide | Metalink mode | What Metalink does |
|----------|-----------|------------------|---------------|-------------------|
| **Hybrid assembly** (2nd-gen + 3rd-gen mixed) | `2` | Pre-assembled contigs (from external hybrid assembler) + clean reads (paired or long reads) | Any (`c`, `m`, `mc`, `mcr`, etc.) | Skips trimming and assembly; runs mapping, binning, annotation, and MAGs/contigs/reads taxonomy/function annotation and project-level aggregation |
| **Long-read binning** | `3` | Pre-binned MAGs (from external binner) + contigs (from external assembler) + clean reads | Any (`m`, `mc`, `mcr`, etc.) | Skips trimming, assembly, and binning; runs MAGs/contigs/reads taxonomy/function annotation and project-level aggregation |
| **Metatranscriptome read mapping to MAGs** | `3` | Pre-binned mMAGs (from external binner) + metatranscriptome reads | `pmr` | Skips trimming, assembly, and binning; maps reads to provided mMAGs and performs project-level MAG + read analysis |
| **External/custom mMAG collections across samples** | `3` | Reads + custom mMAG directory (shared or per-sample); contigs also required for `vm` virus identification | `pmr --mags m`/`vm` | Analyzes a user-supplied mMAG collection across all samples without base contig mapping or base CoverM (see below) |

**Metatranscriptome read mapping to MAGs:** <a href="#pmr-metagenomic-metatranscriptomic-example">see the end-to-end metagenomic and metatranscriptomic example</a>.

**Custom mMAG collections in `pmr` (`--mags m`/`vm`)**: unlike the other MAG modes, where each sample's `mMAG_dir` should hold mMAGs binned from that sample, `pmr` allows mMAGs from **any source** — e.g. a reference genome collection or a mixed set of mMAGs — placed in one or several directories, even shared by all samples. mMAG abundance in `pmr` comes from mapping reads directly against the project-level mMAG reference, so mMAG contigs do **not** need to originate from the corresponding sample's contigs. The only constraint: **contig IDs must be unique across the mMAGs within one directory** (duplicate IDs would collide when the genomes are concatenated into the mapping reference). At skip-level 3, `pmr --mags m` omits `contig_file`; `pmr --mags v`/`pmr --mags vm` use contigs for virus identification. The mMAGs are quality-controlled (CheckM2 and/or CheckM) and dereplicated (project-level dRep at the ANI level selected by `--pmr-drep-ani`, default 95%) before analysis, so a collection shared across samples is analyzed as one consistent genome set.

> [!Note]
> - This flexibility applies to **mMAGs only**. vMAGs are always produced by Metalink's own viral identification chain (geNomad/VirSorter2/VIBRANT → CheckV → vRhyme → vClust) and cannot be supplied externally on the current version.

> [!TIP]
> - For hybrid assembly, generate contigs with your preferred tool, then supply them in the `contig_file` column of `sample.tsv` and run with `--skip-level 2`.
> - For metatranscriptomes, rRNA should be removed.
> - For `--skip-level 3`, place each sample's MAG directory (with existing MAGs) in the `mMAG_dir` column of `sample.tsv`. (Exception: in `pmr` `--mags m`/`vm` this may instead be a custom mMAG collection from any source — see the paragraph above.)


**Skip-level 1 example** (pre-trimmed reads):

```bash
# Provide clean FASTQ paths in sample.tsv (or reuse from previous Metalink run)
metalink c -i sample.tsv -d db_dir -w out_dir --skip-level 1 -j 4 --run-project
```

**Skip-level 2 example** (pre-assembled contigs):

```bash
# sample.tsv format: sample  read_1  read_2  contig_file
# Column `contig_file` must contain contig paths
metalink c -i sample.tsv -d db_dir -w out_dir --skip-level 2 -j 4 --run-project
```

**Skip-level 2 example** (metatranscriptome contigs assembled externally):

```bash
# Assemble metatranscriptomes externally (e.g., Trinity),
# then supply contigs to Metalink for taxonomy/function annotation.
# sample.tsv: sample  read_1  read_2  contig_file
metalink c -i sample.tsv -d db_dir -w out_dir --skip-level 2 --read-type paired -j 4 --run-project
```

> [!NOTE]
> For metatranscriptome datasets, virus identification with the `vs_vb` or `genomad_vs_vb` method (VirSorter2 + VIBRANT, optionally combined with geNomad) runs VirSorter2 with the `--include-groups dsDNAphage,NCLDV,RNA,ssDNA,lavidaviridae` parameter, so RNA viruses are included in the search space.

**Skip-level 2 example** (hybrid 2nd-gen + 3rd-gen assembly):

```bash
# Assemble mixed short and long reads externally,
# then supply the hybrid contigs to Metalink for downstream analysis.
# sample.tsv: sample  read_1  read_2  contig_file
metalink mc -i sample.tsv -d db_dir -w out_dir --skip-level 2 --read-type paired -j 4 --run-project
```

**Skip-level 3 example** (pre-binned MAGs):

```bash
# sample.tsv format: sample  read_1  read_2  contig_file  mMAG_dir/
# Column `mMAG_dir` must contain paths of MAGs of each sample
metalink vmcr -i sample.tsv -d db_dir -w out_dir --skip-level 3 -j 4 --run-project
```

**Skip-level 3 example** (metatranscriptome reads mapped to pre-existing MAGs):

See the <a href="#pmr-metagenomic-metatranscriptomic-example">end-to-end metagenomic and metatranscriptomic example</a> for the complete two-step workflow, input-file formats, and commands.

### Read Type
#### Read Type Behavior

| `--read-type` | Trimming tool | Assembler (default) | Behavior |
|---------------|---------------|---------------------|------------------------|
| `paired` | fastp | MEGAHIT / metaSPAdes | Paired-end DNA short reads. Uses both `read_1` and `read_2`. |
| `single` | fastp | MEGAHIT | Single-end DNA short reads. Uses `read_s`. |
| `paired-rna` | fastp | rnaSPAdes | Paired-end RNA short reads. Uses both `read_1` and `read_2`. |
| `single-rna` | fastp | rnaSPAdes | Single-end RNA short reads. Uses both `read_1` and `read_2`. |
| `pacbio-raw` | fastplong | metaFlye | PacBio raw CLR long reads. Uses `read_s`. |
| `pacbio-corr` | fastplong | metaFlye | PacBio corrected CLR long reads. Uses `read_s`. |
| `pacbio-hifi` | fastplong | metaFlye | PacBio HiFi long reads. Uses `read_s`. |
| `nano-raw` | fastplong | metaFlye | Oxford Nanopore raw long reads. Uses `read_s`. |
| `nano-corr` | fastplong | metaFlye | Oxford Nanopore corrected long reads. Uses `read_s`. |
| `nano-hq` | fastplong | metaFlye | Oxford Nanopore high-quality (Q20+) long reads. Uses `read_s`. |

> [!IMPORTANT]
> `paired`, `single`, `paired-rna`, and `single-rna` represent 2nd-generation short-read data, while `pacbio-raw`, `pacbio-corr`, `pacbio-hifi`, `nano-raw`, `nano-corr`, and `nano-hq` represent 3rd-generation long-read data. Each long-read `read-type` maps to the corresponding Flye mode:
>  - `pacbio-raw` → `--pacbio-raw`
>  - `pacbio-corr` → `--pacbio-corr`
>  - `pacbio-hifi` → `--pacbio-hifi`
>  - `nano-raw` → `--nano-raw`
>  - `nano-corr` → `--nano-corr`
>  - `nano-hq` → `--nano-hq`

#### Paired-End Data

All modes support paired-end short reads via `--read-type paired`.

```bash
# Paired-end with custom contig length threshold
metalink c -i sample.tsv -d db_dir -w out_dir --read-type paired --contigs-depth-min-contig-length 1000 -j 4 --run-project

# Paired-end read-only profiling
metalink r -i sample.tsv -d db_dir -w out_dir --read-type paired -j 4 --run-project
```

#### Single-End Data

All modes support single-end short reads via `--read-type single`.

```bash
# Single-end with custom contig length threshold
metalink c -i sample.tsv -d db_dir -w out_dir --read-type single --contigs-depth-min-contig-length 1000 -j 4 --run-project

# Single-end read-only profiling
metalink r -i sample.tsv -d db_dir -w out_dir --read-type single -j 4 --run-project
```

#### Long-Read Data

The 3rd-generation long reads (PacBio and Oxford Nanopore) are supported via dedicated `--read-type` values (`pacbio-hifi`, `nano-hq`, etc.):

```bash
# PacBio HiFi assembly + contig analysis
metalink c -i sample.tsv -d db_dir -w out_dir --read-type pacbio-hifi -j 4 --run-project
```

> [!NOTE]
>- Long-read preprocessing uses `fastplong` instead of `fastp`.
>- `--assembly-method` is automatically validated against `--read-type`: long-read types require `metaflye`.

> [!WARNING]
> Metalink does **not** currently ship a gene-calling tool specifically designed for 3rd-generation (PacBio / Oxford Nanopore) raw or corrected long reads. Read-level ORF prediction is performed by **FragGeneScanRs**, which was designed for short-read sequences. It may complete on high-quality 3rd-generation reads such as `pacbio-hifi` or `nano-hq`, but results should be interpreted with caution.


#### Metatranscriptomic Data

Metalink supports metatranscriptomic analysis via the `c`, `cr`, `r`, `v`, `vc`, and `vcr` modes. **rRNA and other non-coding RNA sequences should be removed prior to input** (e.g., with [RiboDetector](https://github.com/hzi-bifo/RiboDetector)).

```bash
# Paired-end metatranscriptome
metalink r -i sample.tsv -d db_dir -w out_dir --read-type paired-rna -j 4

# Single-end metatranscriptome
metalink r -i sample.tsv -d db_dir -w out_dir --read-type single-rna -j 4
```

> [!IMPORTANT]
> Metalink does not include a metatranscriptome binner. For MAG-level analysis, you can run `metalink pmr --skip-level 3` with pre-binned MAGs (e.g., metagenomic bins with metatranscriptomic reads).
>
> When analyzing metatranscriptomes with a virus mode, the `vs_vb`/`genomad_vs_vb` virus identification method runs VirSorter2 with the `--include-groups dsDNAphage,NCLDV,RNA,ssDNA,lavidaviridae` parameter.

`--gene-depth-source` controls how abundance is assigned to each ORF:

- **`orf`** quantifies each ORF independently. BAM-backed workflows use the existing mapping BAM and ORF coordinates. PMR with `--pmr-depth-source aemb` instead performs a second AEMB mapping pass against a project-level ORF reference.
- **`contig`** assigns each ORF the depth of the contig it belongs to.

The default is `orf` for `paired-rna`/`single-rna` and `contig` for other read types. This setting changes only ORF/gene abundance; contig and MAG abundance remain unchanged. It is available in all modes except `r`, including `pmr --mags m/v/vm` and `--skip-level 2`/`3`.


### Configuration & Parameters

#### How the Config Is Built

When you run Metalink without `-c/--configfile`, it builds `{work_dir}/config/config.<mode>.yaml` (`config.pmr_{m,v,vm}.yaml` for `pmr`, keyed by `--mags`) from layered sources. Later layers override earlier ones:

1. `metalink/config/template.config.<mode>.yaml` — defaults (`template.config.pmr_{m,v,vm}.yaml` for `pmr`)
2. CLI overrides — values passed on the command line

Generated runtime configs retain only fields used by the selected branches. Explicitly supplied parameters that require another branch are rejected before execution; the static templates retain the complete option set.

#### Reusing an Existing Config (`-c/--configfile`)

To re-run or continue an analysis from an existing config file:

```bash
cp config/config.c.yaml config/config.c.manually.yaml
metalink c -c config/config.c.manually.yaml
```

When `-c` is used, Metalink loads the existing config directly and does **not** regenerate it from the templates.

**Which parameters can be used with `-c`?**

- **Config-source parameters** (`--read-type`, `--skip-level`, `-i`, `-d`, `-w`) define the run's identity (read type, reuse strategy, input, databases, working directory). They are **mutually exclusive with `-c`**; to change them, edit the config file directly or regenerate it with `-i`.
- **Compatible additive and mode-specific parameters** (e.g. `--taxonomy-rank`, `--run-project` / `--project-name`, `--kraken2-taxonomy-jobs`, `--delete-bam`, `--contigs-depth-min-contig-length`, `--megahit-presets`) override values inside the existing config and **can be used with `-c`**. Branch-selection options such as `--assembly-method`, `--pmr-depth-source`, `--binning-tools`, `--binning-depth-source`, and `--mags` are validated after all overrides are applied; incompatible combinations are rejected. In this case Metalink writes the overrides to a temporary `config/config.{mode}.runtime.*.yaml`; the original `config.{mode}.yaml` remains unchanged:

```bash
metalink c -c config/config.c.manually.yaml --contigs-depth-min-contig-length 1000
```
> [!WARNING]
> With project-level chains, a new `--project-name` places the whole chain under the new project directory, i.e. that part reruns.


#### Key Global Parameters

| Parameter | Description | Typical Value |
|-----------|-------------|---------------|
| `--read-type` | `paired`, `single`, `paired-rna`, `single-rna`, `pacbio-raw`, `pacbio-corr`, `pacbio-hifi`, `nano-raw`, `nano-corr`, `nano-hq` | `paired` (default) |
| `--skip-level` | 0, 1, 2, or 3 | 0 (default) |
| `-i, --input-tsv` | Input sample sheet (`sample.tsv`) | Required unless `-c` is used |
| `-d, --db-dir` | Database root directory | Optional; defaults to the `DBDIR` value from the config template |
| `-w, --working-dir` | Working/output directory | Optional; defaults to `.` (current directory) |
| `--jobs, -j` | Max parallel jobs/cores (local: total concurrent threads; cluster: submitted jobs) | Number of CPU cores |
| `--run-project` | Enable project-level aggregation | Flag |
| `--project-name` | Project name for outputs | Optional |
| `-g, --generate-config` | Generate `config/config.<mode>.yaml` and exit (edit it, then re-run with `-c`) | Flag |
| `--taxonomy-rank` | Comma-separated ranks | Phylum,Class,Order,Family,Genus,Species |
| `--kraken2-taxonomy-jobs` | Cap concurrent kraken2 taxonomy jobs (see [Limiting kraken2 taxonomy concurrency](#limiting-kraken2-taxonomy-concurrency)) | Optional; default unlimited |
| `--silent` | Suppress all Metalink log messages | Flag |

#### Parameter Help

Run `metalink <mode> --help` for the complete list of mode-specific parameters. Parameters are grouped by analytical section (e.g. `base sample-level options`, `vMAG project-level options`, `vMAG-mMAG sample-level options`) for easy navigation.

#### Customizing Tool Parameters with --extra-args

Metalink exposes `extra_args` parameters for key third-party tools, allowing fine-grained control.
> [!IMPORTANT]
> **Always quote `extra_args` values**. Whether you pass a single flag/value or multiple flags, wrap the entire argument in quotes so the shell passes it as one token to Metalink:
> ```bash
> --metaflye-extra-args "--iterations 2"
> --mmags-drep99-sample-extra-args "--completeness_weight 1 --contamination_weight 5"
> ```

**Common use cases**:

```bash
# fastp: limit reads for testing (process all reads = 0)
metalink b -i sample.tsv -d db_dir -w out_dir -j 4 --trim-extra-args "--reads_to_process 0"
# fastplong (long-read trimming): adjust quality threshold
metalink b -i sample.tsv -d db_dir -w out_dir -j 4 --read-type nano-hq --trim-extra-args "--qualified_quality_phred 10"
# MEGAHIT: disable mercy k-mer extension for faster assembly
metalink b -i sample.tsv -d db_dir -w out_dir -j 4 --megahit-extra-args "--no-mercy"
# metaFlye: add iterations
metalink b -i sample.tsv -d db_dir -w out_dir -j 4 --read-type pacbio-hifi --metaflye-extra-args "--iterations 2"
# Mapping: adjust alignment scoring (e.g., minibwa)
metalink b -i sample.tsv -d db_dir -w out_dir -j 4 --mapping-extra-args "-B 8"
# dRep: custom weighting for completeness/contamination
metalink m -i sample.tsv -d db_dir -w out_dir -j 4 --mmags-drep99-sample-extra-args "--completeness_weight 1 --contamination_weight 5" --mmags-drep95-sample-extra-args "--completeness_weight 1 --contamination_weight 5"
# GTDB-Tk: minimum alignment fraction
metalink m -i sample.tsv -d db_dir -w out_dir -j 4 --mmags-taxonomy-gtdbtk-extra-args "--min_af 0.5"
# CAT_pack: block size for DIAMOND
metalink c -i sample.tsv -d db_dir -w out_dir -j 4 --contigs-taxonomy-cat-pack-extra-args "--block_size 12.0"
# eggNOG-Mapper: minimum percent identity
metalink c -i sample.tsv -d db_dir -w out_dir -j 4 --contigs-function-emapper-extra-args "--pident 30"
# vClust: custom prefilter k-mer size
metalink v -i sample.tsv -d db_dir -w out_dir -j 4 --vclust-sample-prefilter-extra-args "-k 25" --vclust-sample-align-extra-args "--mal 11" --vclust-sample-cluster-extra-args "--len_ratio 0"
# CoverM: suppress output for cleaner logs
metalink m -i sample.tsv -d db_dir -w out_dir -j 4 --mmags-coverm-sample-extra-args "--quiet"
```


### Binning and Bin Refinement

If you want multi-sample binning, add a `binning_group` column to define which samples supply coverage profiles to one another (cross-mapping samples within a group).

| sample | read_1 | read_2 | contig_file | binning_group |
|--------|--------|--------|-------------|---------------|
| sample1 | /path/to/sample1_r1.fastq.gz | /path/to/sample1_r2.fastq.gz | /path/to/sample1.contigs.fa | group_a |
| sample2 | /path/to/sample2_r1.fastq.gz | /path/to/sample2_r2.fastq.gz | /path/to/sample2.contigs.fa | group_a |
| sample3 | /path/to/sample3_r1.fastq.gz | /path/to/sample3_r2.fastq.gz | /path/to/sample3.contigs.fa | group_a |
| sample4 | /path/to/sample4_r1.fastq.gz | /path/to/sample4_r2.fastq.gz | /path/to/sample4.contigs.fa | group_a |
| sample5 | /path/to/sample5_r1.fastq.gz | /path/to/sample5_r2.fastq.gz | /path/to/sample5.contigs.fa | group_a |

`--binning-tools` accepts any comma-separated combination of these 20 binning configuration IDs:

| Binner | Single-sample (`s-`) | Multi-sample (`m-`) | Contig-concatenated multi-sample (`c-`) |
|---|---|---|---|
| MetaBAT2 | `s-metabat2`<br>`bam` | `m-metabat2`<br>`bam` / `aemb` | — |
| MaxBin2 | `s-maxbin2`<br>`bam` | `m-maxbin2`<br>`bam` / `aemb` | — |
| CONCOCT | `s-concoct`<br>`bam` | `m-concoct`<br>`bam` / `aemb` | — |
| MetaBinner | `s-metabinner`<br>`bam` | `m-metabinner`<br>`bam` / `aemb` | — |
| SemiBin2 | `s-semibin2`<br>`bam` | `m-semibin2`<br>`bam` / `aemb` | `c-semibin2`<br>`bam` / `aemb` |
| VAMB | `s-vamb`<br>`bam` | `m-vamb`<br>`bam` / `aemb` | `c-vamb`<br>`bam` / `aemb` |
| COMEBin | `s-comebin`<br>`bam` | `m-comebin`<br>`bam` | — |
| MetaDecoder | `s-metadecoder`<br>`bam` | `m-metadecoder`<br>`bam` | — |
| MetaCAT | `s-metacat`<br>`bam` | `m-metacat`<br>`bam` | — |

`s-`, `m-`, and `c-` denote single-sample, multi-sample, and contig-concatenated multi-sample binning; each cell lists the configuration ID and its supported depth source (`--binning-depth-source [bam/aemb]`). `aemb` indicates `strobealign --aemb`.

**Examples**:

```bash
# Six multi-sample binning configurations with Binette and BAM-free AEMB coverage
metalink b -i sample.tsv -d db_dir -w out_dir -j 4 \
    --binning-depth-source aemb \
    --binning-tools m-metabat2,m-maxbin2,m-concoct,m-metabinner,m-semibin2,m-vamb \
    --bin-refinement-method binette

# Any three binning configurations with MetaWRAP across s-/m-/c- modes
metalink b -i sample.tsv -d db_dir -w out_dir -j 4 \
    --binning-depth-source bam \
    --binning-tools s-comebin,m-metacat,c-vamb \
    --bin-refinement-method metawrap \
    --bin-quality-method checkm2

# Independent VAMB extra_args for all three modes (for demonstration purposes only; such usage may not be common)
metalink b -i sample.tsv -d db_dir -w out_dir -j 4 \
    --binning-tools s-vamb,m-vamb,c-vamb \
    --binning-s-vamb-extra-args="-m 1500 --minfasta 100000" \
    --binning-m-vamb-extra-args="-m 1500 --minfasta 200000" \
    --binning-c-vamb-extra-args="-m 1500 --minfasta 300000"
```

> [!IMPORTANT]
> **Binning and refinement requirements**
> - **Grouping**: Add a non-empty `binning_group` column to `sample.tsv` for any `m-/c-` selection. With `m-`, each sample keeps its own assembly, but reads from all samples in the group are mapped to that assembly to build multi-sample coverage profiles. With `c-`, contigs from the group are concatenated before one shared binning run, and the resulting bins are mapped back to individual samples.
> - **Depth sources**: The table above lists which configurations accept `bam` and `aemb`. Supported `m-/c-` configurations default to `strobealign --aemb`, which calculates coverage without BAMs. Selecting `--binning-depth-source bam` instead generates the required cross-mapping BAMs. Only `s-` reuses the existing BAM from base mode results. An `s-`-only run accepts explicit `bam` but rejects `aemb`; in mixed runs, AEMB applies only to eligible `m-/c-` configurations.
> - **CoverM and CONCOCT**: `--binning-depth-method` and the read-level CoverM filters affect only BAM-backed depth. CONCOCT is a special case: BAM uses `samtools bedcov` to calculate fragment-level coverage, while AEMB assigns contig-level depth to those fragments. CONCOCT's BAM-native coverage does not use the CoverM method or read filters.
> - **SemiBin2 group size**: `m-semibin2/c-semibin2` require at least five samples per `binning_group` when using AEMB. Use `bam` for smaller groups.
> - **Refinement and quality**: `binette` is the default, accepts any number of binning configurations, and requires `--bin-quality-method checkm2`. `metawrap` accepts at most three configurations and supports `checkm2` or `checkm_checkm2`.
> - **Intermediate BAMs**: Cross-mapping BAMs are deleted after their last consumer by default to save disk space. Set `--keep-multi-bam` to retain these BAMs if you need.

### Workflow Management

Metalink workflow is built based on Snakemake. Any valid Snakemake CLI argument can be appended after the Metalink options and is passed through to Snakemake unchanged.

- **Dependency tracking**: Only re-runs jobs when inputs or parameters change.
- **Parallel execution**: Scales from single-core laptops to HPC clusters (Slurm, PBS, etc.).
- **Resume**: Interrupted workflows can be safely resumed without losing progress.

> **Snakemake docs**: [https://snakemake.readthedocs.io](https://snakemake.readthedocs.io)

#### Common Snakemake flags

| Flag | Purpose | Example |
| --- | --- | --- |
| `-n`, `--dry-run` | Preview the execution plan without running anything. Highly recommended before a new run. | `metalink c -i sample.tsv -d db_dir -w out_dir -n` |
| `--summary` | Show status of all output files. | `metalink c --configfile config/config.{mode}.yaml --summary` |
| `--forcerun <rule>` | Force re-execution of a rule and all its dependents. | `metalink c ... --forcerun b_sample_02_assembly_megahit` |
| `--ri`/`--rerun-incomplete` | Re-run jobs that produced incomplete output files. | `metalink c ... --rerun-incomplete` |
| `--verbose` | Show Snakemake progress. By default Metalink passes `--quiet` to Snakemake; `--verbose` disables this. | `metalink c ... --verbose` |
| `--dag` / `--rulegraph` | Print the workflow DAG / rule graph in DOT format (pipe to Graphviz). | `metalink c ... --dag \| dot -Tpng > workflow.png` |
| `--profile <dir>` | Submit jobs via a Snakemake profile **directory** (containing a `config.yaml` with scheduler settings such as `cluster: "sbatch ..."`). It is a path, not a scheduler name. | `metalink c ... --profile /path/to/cluster/config --jobs 100` |

For how to write a profile directory (e.g., a `config.yaml` with `cluster: "sbatch ..."` or `qsub` settings), see the [Snakemake profiles documentation](https://snakemake.readthedocs.io/en/stable/executing/cli.html#profiles).

#### Generating a DAG

These commands generate PDF diagrams of the selected mode's processing steps and dependencies. Use `--rulegraph` to display the rules and their dependencies, or `--dag` / `--filegraph` to display file-level dependencies.

In graph mode (`--dag` / `--rulegraph` / `--filegraph`), Metalink suppresses log output so that stdout is pure DOT and can be piped directly to Graphviz:

```bash
metalink b -i sample.tsv -w out_dir --rulegraph | dot -Tpdf > Metalink.b.sample.dag.pdf

metalink m -i sample.tsv -w out_dir --run-project --rulegraph | dot -Tpdf > Metalink.m.project.dag.pdf

metalink vmcr -i sample.tsv -w out_dir --rulegraph | dot -Tpdf > Metalink.vmcr.sample.dag.pdf
```

#### Resuming, unlocking, and cleaning up

Snakemake tracks completion by output file existence and timestamps, so re-running the same command usually resumes safely:

```bash
metalink c -i sample.tsv -d db_dir -w out_dir -j 4
```

For partial outputs (e.g. truncated BAMs or logs), add `--ri`/`--rerun-incomplete`:

```bash
metalink c ... --ri
```

If a run was killed abruptly, Snakemake may leave a lock in `.snakemake/locks/` and subsequent runs fail with `Error: Directory cannot be locked`. Release the lock with:

```bash
metalink <mode> -i sample.tsv -d db_dir -w out_dir --unlock
```

To force a fresh start, remove Snakemake metadata or specific outputs (use with caution):

```bash
# Remove Snakemake metadata (forces full re-run)
rm -r {work_dir}/.snakemake/

# Or remove a specific output
rm {work_dir}/results/b-sample/03_mapping/s/minibwa/sample1.bam
rm {work_dir}/markers/b-sample/03_mapping/s/minibwa/sample1.mk
```

> [!NOTE]
> **Why delete both?** Metalink rules do not all declare their outputs the same way: some rules track completion only through a marker file (`markers/.../{sample}.mk`), some only through the result file(s) in `results/`, and some declare both. Snakemake considers a step finished when **all** of its declared outputs exist, so delete both the marker and the result files for the step, or check which files a step actually tracks with `metalink <mode> --configfile {work_dir}/config/config.{mode}.yaml --summary`.


#### Deleting large intermediate files

Large intermediate files are deleted per category. The six CLI flags are the quick way to control this (`--delete-bam` deletes mapping BAMs; `--keep-multi-bam`, `--keep-assembly-intermediate`, `--keep-binning-intermediate`, `--keep-drep-data`, `--keep-vs2-iter0` keep the respective category). They work both when generating a new config and with `-c` (runtime override for that run). **Running several modes sequentially into the same working directory is safe by default**: the BAMs are kept, so later modes reuse the existing mapping instead of re-running it. If disk space matters, simply add `--delete-bam` to the *last* mode you run into that directory.

Under the hood the flags write the `keep_intermediate` mapping in `config/config.{mode}.yaml` (each key independently controls whether that category is kept), which you can also edit directly for persistent defaults. Each deletion happens only after the last consuming step, so results are never removed before they are needed:

> | Category key | What is deleted when `false` | Default | Why |
> |---|---|---|---|
> | `bam` | Mapping BAMs — the `b-sample/03_mapping` BAMs (after binning/CoverM), the `*cr` unmapped-read BAMs (after extraction), the virus sample-level BAMs under `v-sample` (after CoverM), and the BAM-source pmr chains' project-reference BAMs under `pmr_m/pmr_v/pmr_vm-sample/03_mapping` (after CoverM) | `true` (keep) | Deleting them forces a costly re-mapping when additional modes are later run into the same working directory |
> | `multi_bam` | Cross-mapping BAMs used only by m-/c- binning configurations, deleted after the last depth/BAM consumer | `false` (delete) | Cross-mapping can create many large BAMs; set `true` or use `--keep-multi-bam` to retain them for inspection/reuse |
> | `drep_data` | The `data/` working subdirectories (MASH/prodigal/checkM files) inside the sample- and project-level dRep result folders (`05_drep_eachsample_99/95`, `01_drep_project_99/95`) | `false` (delete) | Pure dRep working files, never read downstream |
> | `vs2_iter0` | The VirSorter2 `iter-0` working directories under `v-sample/01_identification/{sample}/vs_vb_result/` | `false` (delete) | Only the small `final_*` files are results |
> | `assembly` | Assembler-internal intermediates under `b-sample/02_assembly/` (MEGAHIT `intermediate_contigs/`, SPAdes `K*`/`corrected`/`tmp`/`misc`, Flye `00-assembly`/`10-consensus`/`20-repeat`/`30-contigger`/`40-polishing`) | `false` (delete) | Assembler internals, never read downstream |
> | `binning` | Binning work directories under `05_binning`, MetaWRAP `work_files`, Binette staging `input_bins` and `temporary_files`, CheckM/CheckM2 native intermediates, and GUNC `gene_calls`/temporary output | `false` (delete) | Normalized and refined bins, contig2bin tables, Binette final tables and input-bin quality reports, final quality reports, and Binette final-bin link targets are retained; set `true` or use `--keep-binning-intermediate` to retain all binning intermediates |

#### Limiting kraken2 taxonomy concurrency

kraken2 taxonomy rules are resource-tagged (`kraken2_taxonomy=1`): each running job holds a full copy of the kraken2 taxonomy DB in memory, so on memory-tight machines too many concurrent kraken2 jobs can exhaust RAM. `--kraken2-taxonomy-jobs N` (config key `kraken2_taxonomy_jobs`) caps how many of them run at once — e.g. `-j 330 --kraken2-taxonomy-jobs 2` lets everything else scale freely while at most two kraken2 taxonomy jobs run concurrently. The default (absent) is unlimited.

### How to Tell if a Run Completed Successfully

Metalink uses Snakemake's target-based execution model. A successful run is confirmed by:

#### 1. Exit Code

A successful run returns exit code `0`.

#### 2. Target File Presence

All expected final outputs exist in the working directory (e.g., final summary tables).

#### 3. Snakemake Summary

Run the summary command to verify all jobs are `ok`:

```bash
metalink b --configfile {work_dir}/config/config.{mode}.yaml --summary
```

Expected output (all rows should show `ok`):

```
markers/b-sample/02_assembly/megahit/sample1.mk	ok	b_sample_02_assembly_megahit	...
results/b-sample/03_mapping/s/minibwa/sample1.bam	ok	 b_sample_03_mapping_minibwa	...
...
```

#### 4. Log Inspection

For any Metalink command, append `> LOG_FILE 2>&1` to save the CLI and Snakemake terminal output as the main run log:

```bash
mkdir -p out_dir/logs
log_file="out_dir/logs/metalink.pmr_vm.$(date +%Y%m%d_%H%M%S).log"
metalink pmr -i sample.tsv -d db_dir -w out_dir --mags vm \
  --verbose -p -j 40 --ri -k \
  > "$log_file" 2>&1
```

The main run log records the CLI settings, Snakemake command, scheduler progress, and failed-rule summary. When a run fails, inspect this file first:

```bash
tail -n 80 "$log_file"
```

Then open the corresponding rule-specific log under `out_dir/logs/{mode}-{scope}/`, which contains the third-party tool output. For example:

```bash
tail -n 80 out_dir/logs/b-sample/02_assembly/megahit/sample1.megahit.log
```

Snakemake's internal logs are stored separately under `out_dir/.snakemake/log/`.

---

## Output File Formats


### Working Directory Structure (Generated at Runtime)

When you run Metalink with `-w /path/to/output`, the following structure is created. Results are separated by **mode** (`b`, `c`, `cr`, `m`, `mc`, `mcr`, `pmr`, `r`, `v`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`) and by **scope** (`sample` vs `project`):

```
output/
├── config/                                  # Generated configuration files
│   ├── config.{mode}.yaml                   # e.g. config.c.yaml, config.vmcr.yaml
│   └── config.{mode}.runtime.*.yaml         # Temporary runtime configs (CLI overrides)
├── logs/                                    # Rule-level logs
│   └── {mode}-{scope}/                      # e.g. logs/b-sample/, logs/r-project/
│       └── {step_dir}/{sample}.{rule}.log   # e.g. logs/b-sample/02_assembly/megahit/sample1.megahit.log
├── benchmarks/                              # Snakemake benchmark files (runtime/resources per job)
├── markers/                                 # Completion flags (empty .mk files) per mode
│   ├── {mode}-sample/
│   └── {mode}-project/
├── results/                                 # Actual analysis outputs
│   ├── {mode}-sample/                       # Per-sample results (e.g. b-sample/, vm-sample/)
│   └── {mode}-project/                      # Project-level aggregation (with --run-project)
└── .snakemake/                              # Snakemake internal metadata
    ├── metadata/
    ├── locks/
    └── ...
```

Key points:

- `markers/{mode}-{scope}/` contains empty `.mk` flag files; their presence means Snakemake considers the corresponding target complete.
- `results/{mode}-sample/` holds per-sample intermediate and final files.
- `results/{mode}-project/` holds project-level aggregated tables (created when `--run-project` is used). Project outputs are typically grouped under a `{project}/` sub-directory (default or user-defined via `--project-name`).
- Each mode only creates the directories it needs.
- The `pmr` mode writes to `pmr_m-*`, `pmr_v-*`, or `pmr_vm-*` directories (results/logs/markers/benchmarks alike) depending on `--mags` (default `m`).
- Metalink's own messages are printed to stderr; Snakemake's internal logs live under `.snakemake/log/`.

---

### Results by Mode and Scope

All final and intermediate outputs live under `results/{mode}-{scope}/`.

- `b-sample/` and `b-project/` — base mode (trimming, assembly, binning, QC).
- `c-sample/` and `c-project/` — contig taxonomy and function.
- `cr-sample/` and `cr-project/` — contigs + unmapped reads integration.
- `m-sample/` and `m-project/` — mMAG quality, taxonomy, function, dRep.
- `mc-sample/` and `mc-project/` — mMAG + contig integration.
- `mcr-sample/` and `mcr-project/` — mMAG + contig + unmapped reads integration.
- `pmr_m-sample/` and `pmr_m-project/` — project-level mMAG + read analysis (`pmr --mags m`, default).
- `pmr_v-sample/` and `pmr_v-project/` — project-level vMAG + read analysis (`pmr --mags v`).
- `pmr_vm-sample/` and `pmr_vm-project/` — project-level combined vMAG + mMAG + read analysis (`pmr --mags vm`).
- `r-sample/` and `r-project/` — read-level taxonomy and function.
- `v-sample/` and `v-project/` — viral identification, vRhyme binning, CheckV, iPHoP host prediction, etc.
- `vc-sample/` and `vc-project/` — vMAG + contig taxonomy and function.
- `vcr-sample/` and `vcr-project/` — vMAG + contigs + unmapped reads integration.
- `vm-sample/` and `vm-project/` — vMAG + mMAG quality, taxonomy, function, iPHoP host prediction, etc.
- `vmc-sample/` and `vmc-project/` — vMAG + mMAG + contig integration.
- `vmcr-sample/` and `vmcr-project/` — vMAG + mMAG + contig + unmapped reads integration.

### Sample-level Outputs

Below are representative subdirectories for the main modes (actual contents vary with the mode and skip-level).

#### Base mode (`b`) sample layout

```
results/b-sample/
├── 00_raw_stats/                  # seqkit stats of raw reads ({sample}_raw_{1,2,s}.fastq.stats)
├── 01_trim/                       # Trimmed FASTQ files ({sample}_trimmed_{1,2,s}.fastq.gz)
├── 01_trim_html/                  # fastp HTML reports ({sample}_fastp.html)
├── 01_trim_json/                  # fastp JSON reports ({sample}_fastp.json)
├── 01_trim_stats/                 # seqkit stats of trimmed reads ({sample}_trimmed_{1,2,s}.fastq.stats)
├── 02_assembly/                   # Assembler outputs (method-specific subdir)
│   └── megahit/{sample}/
│   │   └── final.contigs.fa.gz    # MEGAHIT assembled contigs
│   └── spades/{sample}/
│   │   └── contigs.fasta.gz       # metaSPAdes assembled contigs
│   │   └── (transcripts.fasta.gz) # rnaSPAdes assembled transcripts
│   └── metaflye_<read_type_with_underscores>/{sample}  # e.g. metaflye_nano_raw for nano-raw
│       └── assembly.fasta.gz      # metaFlye assembled contigs (long reads)
├── 03_assembly_filter/
│   └── {sample}/
│       └── {sample}.assembly_filter.fa  # Length-filtered contigs
├── 03_index/
│   ├── {method}/                # Base assembly index shared by single-sample mapping and multi-sample cross-mapping
│   └── c/{binning_group}/       # Contig-concatenated reference and its index
│       ├── concat.fna
│       └── index/{method}/
├── 03_mapping/
│   ├── s/{method}/              # Base single-sample BAM files;
│   ├── m/pairwise/{method}/     # Cross-mapping BAMs;
│   └── c/{method}/{binning_group}/  # Contig-concatenated BAMs;
├── 04_bam_summary/                # Single-sample mapping BAM statistics ({sample}.contigs_bam_stats.tsv)
├── 05_binning_depth/              # CoverM supplies per-base variance (AEMB has no variance)
│   ├── s/{sample}.tsv             # Single-sample depth
│   ├── m/pairwise/assembly_{assembly_sample}/read_{read_sample}.tsv  # Group-independent cross-sample depth
│   ├── m/{binning_group}/merged_{sample}/depth.tsv   # Combined only for m- binning configurations
│   ├── m-semibin2/{sample}/split/split_contigs.fna.gz  # Group-independent SemiBin2 split reference
│   ├── m-semibin2/{sample}/{read_sample}.aemb.tsv  # AEMB-only abundance shared across binning groups; BAM mode uses 03_mapping/m/pairwise BAMs directly
│   ├── c/{binning_group}/{read_sample}.tsv    # Independent depth per group/read sample
│   ├── c/{binning_group}/merged/depth.tsv     # Combined depth for contig-concatenated VAMB
│   └── c-semibin2/{binning_group}/  # Split reference and per-read-sample AEMB abundance
├── 05_binning_preflight/          # Contig-count and length checks before each binning run
├── 05_binning/
│   ├── s-{tool}/{sample}/         # One directory per selected single-sample binning configuration ID
│   ├── m-{tool}/{binning_group}/{sample}/  # One directory per selected multi-sample binning configuration ID
│   ├── c-{semibin2,vamb}/{binning_group}/{sample}/  # Normalized contig-concatenated sample binning configurations
│   ├── c-{semibin2,vamb}/{binning_group}/{binning_group}_work/  # Group-level native contig-concatenated output
│   ├── c-{semibin2,vamb}/{binning_group}/status.tsv  # Group-level preflight and binning outcome
│   └── <selected binning configuration sample directory>/
│       ├── {sample}_work/         # Original output for s-/m- binning configurations
│       ├── bins/                  # Uniform bin names and contig IDs matching contig2bin.tsv
│       ├── contig2bin.tsv         # Uniform contig-to-bin table using first-token contig IDs
│       ├── source_bins.tsv        # Mapping from uniform names to original files
│       └── status.tsv             # Run outcome for s-/m-; c- uses the group-level file above
├── 06_bin_checkm/{sample}/        # Native CheckM quality output when CheckM is selected
├── 06_bin_checkm2/{sample}/       # Native CheckM2 quality output when CheckM2 is selected
├── 06_binette_bin_refinement/
│   └── {sample}/                  # Default Binette refinement for any number of independent binning configurations
│       ├── binette_50_10_bins/    # Final bins with a CheckM2-compatible quality report
│       └── {sample}_work/         # Native Binette reports, contig2bin table, and intermediates
├── 06_metawrap_bin_refinement/
│   └── {sample}/                  # Optional MetaWRAP refinement for up to three independent binning configurations
│       ├── {binning_configuration_id}_bins/  # Separate s-/m-/c- inputs plus *.contigs and *.stats sidecars
│       ├── metawrap_50_10_bins/   # Refined bins passing the thresholds (bin.N.fa)
│       ├── metawrap_50_10_bins.stats/.contigs/.Chdb.tsv/.quality_report.tsv  # Final-bin stats and QA reports
│       ├── figures/               # Refinement summary figures
│       └── work_files/            # (dir name reflects config, e.g. 50% completeness / 10% contamination)
├── 07_contigs/                    # Pyrodigal gene prediction + depth on filtered contigs
│   ├── contigs_fna/               # Contig nucleotide sequences ({sample}.fna)
│   ├── contigs_protein_ffn/       # Predicted gene sequences ({sample}.ffn)
│   ├── contigs_protein_faa/       # Predicted proteins ({sample}.faa) and Binette-compatible IDs ({sample}.binette.faa)
│   ├── contigs_ffn_length/        # Per-gene lengths (extensionless file named {sample})
│   ├── contigs_filter_depth/      # Per-contig depth (extensionless file named {sample})
│   ├── contigs_orf_depth/         # Per-ORF depth with gene_depth_source=orf (extensionless file named {sample})
│   └── contigs_orf_loci/          # ORF loci on contigs (extensionless file named {sample})
└── 08_gather_bin_high_quality/    # High-quality MAGs selected by the configured quality method
    ├── bin_genome_fna_raw/        # HQ bins, file renamed only, contig headers untouched
    │   └── {sample}/{sample}_bin.N.fa
    ├── bin_genome_fna_renamed/    # HQ bins, file renamed AND contig headers renamed
    │   └── {sample}/{sample}_bin.N.fna
    ├── bin_genome_fa_renamed/     # Copy of the renamed genomes, input for gene calling
    │   └── {sample}/{sample}_bin.N.fa
    ├── bin_protein_faa_renamed/   # MAG protein sequences ({sample}/{sample}_bin.N.faa)
    ├── bin_protein_ffn_renamed/   # MAG gene sequences ({sample}/{sample}_bin.N.ffn)
    ├── bin_ffn_length/            # Per-gene lengths of MAGs
    ├── bin_orf_loci/              # ORF loci on MAGs
    ├── bin_orf_depth/             # Per-ORF depth for MAGs with gene_depth_source=orf
    ├── checkm_stats/              # CheckM quality reports ({sample}.csv; combined mode only)
    └── checkm2_stats/             # CheckM2 quality report and dRep table ({sample}.quality_report.tsv and {sample}.csv)
```

#### Contig mode (`c`) sample layout (extends `b`)

```
results/c-sample/
├── 01_taxonomy/kraken2/               # Contig taxonomy by kraken2 (or CAT_pack)
├── 02_function/kraken2/               # Contig function by kraken2 (or emapper)
├── 03_merge_tax_depth/                # Only with --target-stage taxonomy / taxonomy_and_function
│   ├── Taxa_abundance/                # Taxon depth ({sample}.Taxa_abundance.tsv, same format as in 05_merge_tax_fun_depth)
│   └── summary/                       # Contig taxonomy summary ({sample}.summary_Tax.tsv)
├── 04_merge_fun_depth/                # Only with --target-stage function / taxonomy_and_function
│   └── KO_depth/                      # KO depth ({sample}.KO_depth.tsv, same format as in 05_merge_tax_fun_depth)
├── 05_merge_tax_fun_depth/            # Files are named {sample}.xxx directly inside each subdirectory
│   ├── detail_for_each_seq/           # Per-sequence and per-taxon taxonomic-functional annotations ({sample}.detail_for_each_seq.tsv.gz)
│   ├── summary/                       # Sample summary TSVs ({sample}.summary_Tax.tsv, ...)
│   ├── KO_Taxa_RelativeAbundance/     # KO × taxon relative abundance matrices
│   ├── KO_Taxa_SumCoverage/           # KO × taxon depth matrices
│   ├── KO_depth/                      # Community KO depth ({sample}.KO_depth.tsv)
│   └── Taxa_abundance/                # Taxon depth ({sample}.Taxa_abundance.tsv)
├── 05_visualization/                  # Sample-level summary barplots (see below)
└── 06_module_completeness/            # Sample-level module completeness
```

Modes combining multiple resolution levels additionally produce under `05_merge_tax_fun_depth/`: `mode/` (records which merge level actually ran, `{sample}.mode.tsv`; in `cr`, `mc`, `mcr`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`) and `MAG_contig_consistency/` (mMAG/vMAG–contig taxonomy consistency check; in `mc`, `mcr`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`).

#### Read mode (`r`) sample layout

```
results/r-sample/
├── 00_sampled_trim/               # Subsampled/trimmed FASTQ
├── 01_sampled_trim_merge/         # Merged reads
├── 01_sampled_trim_merge_html/    # fastp reports
├── 01_sampled_trim_merge_json/    # fastp JSON summaries
├── 02_FragGeneScanRs/             # Gene prediction on reads
├── 02_FragGeneScanRs_stats/       # Gene prediction statistics
├── 03_taxonomy/{kraken2,bracken}/ # Read taxonomy
├── 04_function/kraken2/           # Read function (or emapper)
├── 05_merge_tax_fun_depth/        # Joint taxonomy-function matrices
├── 05_visualization/              # Sample-level summary barplots (see below)
└── 06_module_completeness/        # Sample-level module completeness
```

#### MAG mode (`m`) sample layout

```
results/m-sample/
├── 02_taxonomy/gtdbtk/            # GTDB-Tk taxonomy (or BAT)
├── 03_genome_stat/                # MAG genome statistics
├── 04_protein_stat/               # MAG protein statistics
├── 05_drep_eachsample_99/         # Within-sample dereplication (ANI 99%)
├── 06_drep_eachsample_95/         # Within-sample dereplication (ANI 95%)
├── 07_coverm_eachsample/          # Per-sample MAG abundance
├── 08_function/emapper/           # eggNOG-mapper functional annotation (or kraken2)
├── 09_summary/{sample}/           # MAG summary tables: mMAG_summary_info.tsv (per genome)
│   │                              # and mMAG_species_summary_info.tsv (abundance aggregated by dRep_95 cluster)
├── 05_merge_tax_fun_depth/        # Joint taxonomy-function matrices; mode/ records m or no_mags
├── 05_visualization/              # Sample-level summary barplots (see below)
└── 06_module_completeness/        # Sample-level module completeness
```

#### Sample-level visualization files

For `c`, `r`, `m`, `pmr`, `cr`, `mc`, `mcr`, `vc`, `vcr`, `vm`, `vmc`, and `vmcr`, sample-level plots are written under `05_visualization/`. Taxonomy plot filenames depend on the mode or merge branch:

| Mode or branch | Taxonomy PDF files |
|---|---|
| `c`, `r`, `pmr`, `cr`, `mc`, `mcr`, `vc`, `vcr`, `vm`, `vmc`, and `vmcr` | `{sample}_contig_count.pdf`, `{sample}_contig_prop.pdf` |
| `m` and `vm` m-fallback | `{sample}_MAG_Num.pdf`, `{sample}_MAG_prop.pdf` |

When the required summary tables are non-empty, the following ORF plots are also generated:

```
{sample}_ORFKO_count.pdf     # ORF-KO counts
{sample}_ORFKO_prop.pdf      # ORF-KO proportions
{sample}_ORFTaxKO_count.pdf  # ORF-Taxon-KO counts
{sample}_ORFTaxKO_prop.pdf   # ORF-Taxon-KO proportions
```

Visualization is skipped when the required summary tables are empty. Pure `v` mode writes its virus-specific plots under `11_visualization/`.

#### Virus mode (`v`) sample layout

```
results/v-sample/
├── 01_identification/{sample}/
│   ├── genomad_result/                 # geNomad viral identification
│   ├── vs_vb_result/                   # VirSorter2 & VIBRANT viral identification
│   └── genomad_vs_vb_result/           # geNomad | (VirSorter2 & VIBRANT) results
├── 03_index/minibwa/                   # Index of viral scaffolds ({sample}.final_virus.fna; subdir reflects the configured mapping method)
├── 03_mapping/minibwa/{sample}/        # Sorted BAMs of reads mapped to viral scaffolds
│                                       # (deleted after 09_coverm unless keep_intermediate.bam: true)
├── 03_taxonomy/                        # CAT_pack viral contig taxonomy
├── 04_vRhyme/{sample}/                 # vRhyme viral binning
├── 05_CheckV/{sample}/                 # CheckV quality
├── 06_vclust/{sample}/                 # vClust clustering (clusters.tsv, ani.tsv, ...)
├── 07_iPHoP/{sample}/                  # Host prediction
├── 08_taxonomy/                        # BAT vMAG taxonomy
├── 09_coverm/{sample}/                 # vMAG abundance
├── 10_summary/{sample}/
│   ├── Virus_annotation_results.tsv    # Annotation summary
│   ├── vMAG_summary_info.tsv          # vMAG quality/taxonomy summary
│   ├── Host_prediction_to_genome_m90.csv
│   ├── Host_prediction_to_genus_m90.csv
│   └── Virus_genomes_files/            # Final vMAG .fna / .faa / .ffn
└── 11_visualization/{sample}/
    ├── Result_visualization_inputs/    # Tables used for plotting
    └── Result_visualization_outputs/   # PNG/PDF plots (virus stats, taxonomy, KO metabolism)
```


#### Integrated modes: merge-level fallback and the `mode` flag

Integrated-mode outputs use the following layout:

```
results/{cr,mc,mcr,vc,vcr,vm,vmc,vmcr}-sample/
├── 05_merge_tax_fun_depth/
│   ├── detail_for_each_seq/          # Per-sequence and per-rank annotation tables
│   ├── summary/                      # Taxonomy, KO, and source summaries
│   ├── KO_Taxa_RelativeAbundance/    # KO × taxon relative-abundance matrices
│   ├── KO_Taxa_SumCoverage/          # KO × taxon coverage matrices
│   ├── KO_depth/                     # Community KO depth
│   ├── Taxa_abundance/               # Taxon abundance tables and optional CAMI profiles
│   ├── MAG_contig_consistency/       # Present in mc, mcr, vc, vcr, vm, vmc, and vmcr
│   └── mode/{sample}.mode.tsv        # Actual merge branch used for this sample
├── 05_visualization/                 # Sample-level summary plots
└── 06_module_completeness/           # Sample-level module tables
```

Integrated modes (`mc`, `mcr`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`) merge up to four evidence groups — reads (`r`), contigs (`c`), mMAGs (`m`), vMAGs (`v`) — into unified taxonomic–functional profiles (`05_merge_tax_fun_depth/`). The merge is **per-sample adaptive**: before merging, the workflow checks which groups actually have non-empty inputs for that sample, and drops any group that is missing or empty (e.g. a sample with no high-quality MAGs, or no detected viruses). The merge then falls back to the matching lower-level — so a `vmcr` run may execute a `vcr`, `mcr`, `cr`, or even `c`-level merge for a given sample. The `mode` file records the branch that actually ran, such as `m`, `v`, `vm`, or `no_mags`.


### Project-level Outputs (when `--run-project`)

Project-level aggregation is written under `results/{mode}-project/`, with the project name as a sub-directory inside each output section (e.g. `results/{mode}-project/01_Taxa_Sample/{project}/`). The default project name is `test.metalink` unless `--project-name` is set.

#### Base mode (`b`) project summaries

```
results/b-project/
├── 01_cat_raw_stats/{project}/01_raw_reads_stats.tsv
├── 02_cat_trimmed_stats/{project}/02_clean_reads_stats.tsv
├── 03_contigs_stats/{project}/03_contigs_stats.tsv
├── 03_contigs_stats/{project}/03_contigs_ffn_stats.tsv
├── 04_merge_reads_contigs_stats/{project}/04_reads_contigs_ffn_stats.tsv
├── 05_gather_project_bin_checkm_stats/{project}/05_checkm_high_quality_bins.csv
├── 04_bam_summary/{project}.bam_mapping_summary.tsv   # per-sample mapping stats (one row per sample, all flagstat metrics)
├── 04_bam_summary/{project}.bam_mapping_summary.pdf   # sorted mapping-rate curve + per-bin sample counts
├── 08_MAG_quality_summary/{project}.MAG_quality_summary.tsv
└── 08_MAG_quality_summary/{project}.MAG_quality_summary.pdf   # completeness vs. contamination + marginal histograms
```

#### MAG modes (`m`, `vm`) project summaries

Project-level mMAG dereplication and summary:

```
results/m-project/
├── 01_drep_project_99/{project}/    # Cross-sample dRep at 99% ANI (dereplicated_genomes/, data_tables/, ...)
├── 01_drep_project_95/{project}/    # Cross-sample dRep at 95% ANI
└── 04_summary/{project}/mMAG_summary_info.tsv   # Project-wide mMAG summary table
```

#### Virus modes (`v` / `vm`) project summaries

Project-level vMAG dereplication, summary, and host prediction:

```
results/v-project/
├── 05_CheckV/{project}/                # Project-level CheckV summary of pooled viral genomes
├── 06_vclust/{project}/clusters.tsv   # Project-level vClust clusters (all samples pooled)
├── 07_iPHoP/                          # Project-level host prediction (custom/auto_drep MAGs strategies; `v`, `vm`, and `pmr --mags v`/`vm`)
├── 10_summary/                        # Project-level vMAG summary
└── 11_visualization/                  # Project-level plots
```

#### pmr mode (`--mags m` / `v` / `vm`) layouts

Sample level (`results/pmr_{m,v,vm}-sample/`; per sample):

```
results/pmr_{m,v,vm}-sample/
├── 03_mapping/{method}/{project}/       # BAM source: sorted BAMs mapped to the project MAG reference
├── 03_mapping/strobealign_aemb/{project}/       # AEMB source: raw contig abundance tables
├── 03_mapping/strobealign_aemb_orf/{project}/   # AEMB + ORF: raw ORF abundance tables
├── 03_coverm_MAGs/{project}/            # BAM source: per-sample MAG CoverM depth
├── 03_coverm_contigs/{project}/         # BAM source: per-sample contig CoverM depth
├── 03_aemb_MAGs/{project}/              # AEMB source: per-sample length-weighted MAG mean depth
├── 03_aemb_contigs/{project}/           # AEMB source: per-sample contig mean depth
├── 03_orf_depth/{project}/              # BAM + ORF: coordinate-based per-ORF depth
├── 03_aemb_orf_depth/{project}/         # AEMB + ORF: direct per-ORF mean depth
├── 04_bam_summary/{project}/            # BAM source only: per-sample mapping stats
├── 05_merge_tax_fun_depth/{project}/    # Joint taxonomy-function-depth tables (KO_depth/, Taxa_abundance/, KO_Taxa_*/)
├── 05_visualization/{project}/          # Sample-level summary barplots
└── 06_module_completeness/{project}/    # Sample-level module completeness (mclink)
```

Project level (`results/pmr_{m,v,vm}-project/`):

```
results/pmr_{m,v,vm}-project/
├── 01_Taxa_Sample/{project}/            # Cross-sample taxonomy tables (long/wide)
├── 01_Taxa_visualization/{project}/     # Taxonomy barplots
├── 02_KO_Sample/{project}/              # Cross-sample KO tables (long/wide)
├── 03_Module_Sample/{project}/          # Community module completeness and abundance tables
├── 02_quality_gate/                     # Gated MAG sets (mMAGs_gated/, vMAGs_gated/, mMAGs_masked_genomes/) and audit files
├── 03_index/{method}/                   # BAM source: reference index of the gated MAG set
├── 03_aemb_reference/                   # AEMB mMAG source: concatenated gated reference (m only)
├── 03_aemb_orf_reference/               # AEMB + ORF: project ORF FASTA and source metadata
├── 03_community_module/{project}/       # Community-level module completeness (mclink sample mode)
├── 03_Fun_visualization/{project}/      # Function/module barplots
├── 04_summary/{project}/                # Species abundance matrix (mMAG_ / vMAG_ / mMAG_vMAG_species_abundance_matrix.tsv)
├── 04_bam_summary/{project}.bam_mapping_summary.tsv / .pdf   # BAM source only: project mapping summary
├── 05_merge_tax_KO_depth/{project}/     # Cross-sample KO-depth merges per rank
├── 05_merge_tax_Module_*/{project}/     # Cross-sample module merges (RelativeAbundance / SumCoverage)
├── 06_module_completeness/{project}/    # Project-level module completeness per rank
```

Key per-`--mags` differences: the reference genome set (`m`: dRep ANI-95 mMAGs; `v`: vClust vMAG representatives; `vm`: combined, provirus-masked), and the summary matrix name in `04_summary/` (`mMAG_` / `vMAG_` / `mMAG_vMAG_species_abundance_matrix.tsv`).


#### Taxonomy and Function Outputs

For contig (`c`), read (`r`), MAG (`m`), and integrated modes (`cr`, `mc`, `mcr`, `pmr`, `vm`, `vc`, `vmc`, `vcr`, `vmcr`), the project outputs include the following standard tables.

```
results/{mode}-project/
├── 01_Taxa_Sample/{project}/
│   ├── Taxa_Sample.long.tsv                       # Long-format taxonomy table
│   ├── Taxa_Sample.Taxa_ReadCount.wide.tsv        # Wide-format read counts (m/pmr modes: Taxa_Sample.Taxa_SumCoverage.wide.tsv, summed MAG depth)
│   └── Taxa_Sample.Taxa_RelativeAbundance.wide.tsv
├── 01_Taxa_visualization/{project}/
│   ├── Barplot.Taxa.{D,P,C,O,F,G,S}.tsv
│   └── Barplot.Taxa.{D,P,C,O,F,G,S}.pdf
├── 02_KO_Sample/{project}/
│   ├── KO_Sample.long.tsv                         # Long-format KO table
│   ├── KO_Sample.KO_ORFNum.wide.tsv               # Wide-format KO ORF counts
│   ├── KO_Sample.KO_RelativeAbundance.wide.tsv    # Wide-format KO relative abundances
│   └── KO_Sample.KO_SumCoverage.wide.tsv          # Wide-format KO coverages
├── 03_Module_Sample/{project}/                    # Community module tables (details see below)
│   ├── Completeness/                              # Shared completeness (computed once for both scales)
│   │   ├── mc_completeness.tsv
│   │   ├── mc_detected_KOs.tsv
│   │   ├── mc_by_pathway/                         # Per-pathway completeness tables ...
│   │   └── mc_by_pathway_heatmap/                 # ... each with a PDF/HTML heatmap directory
│   ├── RelativeAbundance/                         # RA-scale (× 1e6) module abundances
│   │   ├── mc_abundance.tsv
│   │   ├── mc_abundance_filtered_by_completeness.tsv
│   │   ├── log_scale_by_pathway/
│   │   ├── log_scale_by_pathway_filtered/
│   │   ├── log_scale_by_pathway_filtered_heatmap/
│   │   ├── avg_scale_by_pathway/                  # avg_scale_* only when ≥ 2 samples
│   │   ├── avg_scale_by_pathway_filtered/
│   │   └── avg_scale_by_pathway_filtered_heatmap/
│   └── SumCoverage/                               # Coverage-scale module abundances, same structure
├── 03_Fun_visualization/{project}/
│   ├── Barplot.Module.Level_2.{tsv,pdf}
│   ├── Barplot.Module.Level_3.{tsv,pdf}
│   ├── Barplot.Module.Module_Name.{tsv,pdf}
│   └── Barplot.Module.Energy.{Level_3}.{tsv,pdf}  # Per-Level_3 breakdown within "Energy metabolism"
├── 05_merge_tax_KO_depth/{project}/               # KO × taxon matrices
├── 05_merge_tax_Module_RelativeAbundance/{project}/   # Module × taxon matrices (RA scale)
├── 05_merge_tax_Module_SumCoverage/{project}/     # Module × taxon matrices (coverage scale)
└── 06_module_completeness/{project}/{rank}/       # Taxon-level module tables (see below)
```


The mapping summary is also produced by BAM-source `pmr --mags m`/`v`/`vm`, which additionally run a per-sample flagstat step:

```
results/pmr_{m,v,vm}-sample/04_bam_summary/{project}/{sample}.bam_stats.tsv   # per-sample flagstat of the project-reference BAM
results/pmr_{m,v,vm}-project/04_bam_summary/{project}.bam_mapping_summary.tsv / .pdf
```

##### Long-format table columns

**`01_Taxa_Sample/{project}/Taxa_Sample.long.tsv`**:

In fully integrated modes (e.g. `vmcr`), the long table contains both source-specific and final integrated values:

```
sample  Level  Taxonomy  Taxa_ReadCount_vmc  Taxa_ReadCount_read  Taxa_ReadCount_vmcr
        Taxa_RelativeAbundance_vmc  Taxa_RelativeAbundance_read  Taxa_RelativeAbundance_vmcr
        Taxa_ReadCount  Taxa_RelativeAbundance
```

- `Level`: taxonomic rank code (`D`, `P`, `C`, `O`, `F`, `G`, `S` = Domain/Phylum/Class/Order/Family/Genus/Species). (Strain-level / genome-level (`T`) outputs are also written, but are experimental.)
- `Taxa_ReadCount_*`: read counts from each analytical source (`_vmc` = vMAG + mMAG + contig, `_read` = reads only, `_vmcr` = integrated vmc + read).
- `Taxa_RelativeAbundance_*`: relative abundance percentage. The formula and denominator scope depend on the mode:

  | Modes | Column(s) | Formula | Denominator scope |
  |---|---|---|---|
  | `c`, `vc`, `vm`, `vmc` | `Taxa_RelativeAbundance` | `100 * taxon_bases / total_bases` (bases = `SeqLen * Avg_fold`; MAGs are expanded to their contigs first) | all contigs, including the `unclassified` category |
  | `r` | `Taxa_RelativeAbundance` | `100 * taxon_read_count / total_read_count` | all reads, including `unclassified` |
  | `m`, `pmr` | `Taxa_RelativeAbundance` | `100 * taxon_depth / total_depth` (fold units — not bases); `m` and BAM-source `pmr` use CoverM `trimmed_mean` (default) or `mean`, AEMB-source `pmr` uses mean depth | quality-filtered MAGs only (`unmapped` removed first) |
  | `cr`, `mcr`, `vcr`, `vmcr` | `Taxa_RelativeAbundance_<src>`, `Taxa_RelativeAbundance_read` (`<src>` = `_contig`/`_mc`/`_vc`/`_vmc`) | within-source percentage of that source's own total (bases; `_read` covers the reads that did not map to the assembly/MAG set) | each source separately — each column sums to 100 on its own |
  | `cr`, `mcr`, `vcr`, `vmcr` | `Taxa_RelativeAbundance_<mode>`, copied to the final `Taxa_RelativeAbundance` | `100 * (bases_src + bases_read) / (total_src + total_read)` — bases-weighted combination of the two sources | both sources combined |
- `Taxa_ReadCount` / `Taxa_RelativeAbundance`: final integrated values used for downstream summaries.

In simpler modes (e.g. `c`), the table only contains the source-appropriate columns. For example, contig mode (`c`) uses:

```
sample  Level  Taxonomy  Taxa_ContigNum  Taxa_ReadCount  Taxa_RelativeAbundance
```

where `Taxa_ContigNum` is the number of contigs assigned to the taxon, and `Taxa_ReadCount` is calculated based on taxon_bases/mean_read_length.

##### ReadCount interpretation for 2nd-generation vs. 3rd-generation reads

`Taxa_ReadCount` is reported consistently across Metalink modes (except `m`/`pmr`, where the corresponding column is named `Taxa_SumCoverage`), but the way it is estimated differs between 2nd-generation (short) and 3rd-generation (long) reads:

- **2nd-generation short reads** (`paired`, `single`, `paired-rna`, `single-rna`): all reads have approximately the same length. Metalink therefore uses a single average read length per sample to convert sequence bases into estimated read counts: for paired data this is the average length of the R1 reads (from the trimmed R1 fastq stats), and `cr`-type modes assume R2 has the same length (paired reads count `2 * ReadLength` bases). As a result, `Taxa_ReadCount` values are directly comparable across modes (e.g. `c` vs. `cr`) for short-read data.

- **3rd-generation long reads** (`pacbio-raw`, `pacbio-corr`, `pacbio-hifi`, `nano-raw`, `nano-corr`, `nano-hq`): read lengths are highly variable. Metalink uses per-read lengths where they are available:
  - In read-only modes (`r`), each classified read contributes one count.
  - In contig-only modes (`c`), contig coverage is converted to an estimated read count using the **average read length of the sample** (for paired short reads, the average R1 length).
  - In integrated contig + read modes (`cr`, `mcr`, `vcr`, `vmcr`), the contig component is converted using the **average length of reads that mapped to contigs**, while the unmapped-read component is converted using the **average length of unmapped reads**. For long reads (when per-read lengths are passed via `--in_read_fna_length`), the bases in the numerator are accumulated from per-read lengths of individual unmapped reads, but the denominator is still the single average unmapped-read length. The final integrated `Taxa_ReadCount` is the sum of these two components.

- **MAG modes (`m`, `pmr`)**: this column is named **`Taxa_SumCoverage`** (not `Taxa_ReadCount`) in the per-sample `Taxa_abundance/{sample}.Taxa_abundance.tsv` and the project-wide `Taxa_Sample.Taxa_SumCoverage.wide.tsv` — it is **not** a read count at all, but the sum of MAG depths (`coverm_abundance`, in fold units) assigned to the taxon, with no bases/read-length conversion. `m` and BAM-source `pmr` use CoverM `trimmed_mean` (default) or `mean`; AEMB-source `pmr` uses mean depth.

- **`vm` mode**: the merged `Taxa_abundance/{sample}.Taxa_abundance.tsv` stays read-count-based (`Taxa_ReadCount`), but a coverage-based companion table `Taxa_abundance/{sample}.Taxa_SumCoverage.tsv` is written next to it — same layout as the `m`/`pmr` table (`sample, Level, Taxonomy, Taxa_ContigNum, Taxa_SumCoverage, Taxa_RelativeAbundance`), computed as the per-taxon sum of the input mMAG/vMAG `coverm_abundance` values. For m-fallback and v-only samples, both filenames are still written with identical coverage-based content; only the full `vm` merge produces distinct read-count and coverage tables.

Because of this difference, **absolute `Taxa_ReadCount` values for contigs/taxa are not directly comparable between `c` mode and `cr` mode when using 3rd-generation data**: `c` mode uses the whole-sample average length for contig conversion, whereas `cr` mode uses the mapped-read average length for the contig component.

**`02_KO_Sample/{project}/KO_Sample.long.tsv`**:

```
sample  KO  KO_ORFNum  KO_SumCoverage  KO_RelativeAbundance  ORFLen_median
```

- `KO`: KEGG Orthology identifier.
- `KO_ORFNum`: number of ORFs annotated with the KO.
- `KO_SumCoverage`: total coverage depth of the KO: sum of per-ORF `Scaled_Avg_fold`.
- `KO_RelativeAbundance`: GPM/TPM-style normalized relative abundance: the sum of per-ORF `ORFRA = 1e6 * Scaled_Avg_fold / sum(Scaled_Avg_fold)` per sample. Because per-base coverage depth already divides by gene length (`depth = bases / length`), TPM's gene-length normalization is embedded in the depth share itself — for uniform-length short reads this measure is equivalent to TPM. The bases-share (CPM-style) variant is exported separately as per-ORF `ORFRA_Bases` in `detail_for_each_seq`.
- `ORFLen_median`: `floor(median(ORFLen))` of ORFs annotated with the KO.

> [!NOTE]
> Two pre-filters are applied to ORFs **before** any KO statistics or normalization denominators are computed (all `05_merge_tax_fun_depth` rules): ORFs shorter than `minORFLen` (default 50 bp) are discarded, and with the default `KO_mode = ignore_multiple_KOs` any ORF carrying multiple KO annotations is discarded entirely (`keep_multiple_KOs`/`split_multiple_KOs` behave differently; see `KO` in the `detail_for_each_seq` column table below). Consequently, the "each sample sums to 1e6" property of `KO_RelativeAbundance` holds only over the ORFs that pass both filters.

##### Wide-format tables

Wide tables pivot the long table so that each column is a sample:

- `Taxa_Sample.Taxa_ReadCount.wide.tsv`: `Taxonomy  Level  <sample1>  <sample2>  ...` (in `m`/`pmr` modes this file is `Taxa_Sample.Taxa_SumCoverage.wide.tsv`, holding summed MAG depth instead of read counts)
- `Taxa_Sample.Taxa_RelativeAbundance.wide.tsv`: same layout, relative abundance.
- `KO_Sample.KO_ORFNum.wide.tsv`: `KO  <sample1>  <sample2>  ...`, containing ORF counts.
- `KO_Sample.KO_RelativeAbundance.wide.tsv`: same sample columns, containing KO relative abundances.
- `KO_Sample.KO_SumCoverage.wide.tsv`: same sample columns, containing KO coverage depth.

##### CAMI-format taxonomic profile

When `--merge-cami-format-output` is set (or `CAMI_format_output: true` in the mode-specific config), Metalink writes an additional CAMI II-style taxonomic profiling file under `Taxa_abundance/`:

```
results/{mode}-sample/05_merge_tax_fun_depth/Taxa_abundance/{sample}.Taxa_abundance.CAMI_format.tsv
```

In `vm` mode, a coverage-based companion profile is written alongside it — `Taxa_abundance/{sample}.Taxa_SumCoverage.CAMI_format.tsv` — whose `PERCENTAGE` is computed from the summed mMAG/vMAG genome depths instead of mapped bases (mirroring the two `Taxa_abundance` tables).

The file follows the CAMI taxonomic profiling format with a metadata header and a `@@TAXID RANK TAXPATH TAXPATHSN PERCENTAGE` body:

```
# Taxonomic Profiling Output
@SampleID:sample1
@Version:0.5.5
@Ranks:superkingdom|phylum|class|order|family|genus|species|strain
@TaxonomyID:/path/to/taxid_tax_lineage.tsv.gz
@__program__:metalink c
@@TAXID	RANK	TAXPATH	TAXPATHSN	PERCENTAGE
0	root	0	unclassified	13.9186156137398
1	root	1	root	86.0813843862602
793830449	superkingdom	793830449	Archaea	8.25497903276371
...
```

- `TAXID`: Metalink internal taxon identifier.
- `RANK`: taxonomic rank.
- `TAXPATH`: pipe-delimited ancestor taxids.
- `TAXPATHSN`: pipe-delimited scientific names.
- `PERCENTAGE`: relative abundance percentage.

**Availability**: available in `c`, `cr`, `r`, `vc`, `vcr`, `m`, `mc`, `mcr`, `pmr`, `vm`, `vmc`, and `vmcr` modes. It is disabled when the mMAG branch uses GTDB-Tk for taxonomy. Metalink automatically detects this conflict before execution: if `--merge-cami-format-output` is set together with `--mmags-taxonomy-classify-method gtdbtk` (the default in mMAG modes), CAMI output is forced to `False` and a warning is logged. Use `--mmags-taxonomy-classify-method BAT` to enable CAMI output in these modes.

### Joint Taxonomy–Function Outputs

#### Merge taxonomy and function tables
`05_merge_tax_fun_depth/` (sample level) and `05_merge_tax_KO_depth/` / `05_merge_tax_Module_RelativeAbundance/` / `05_merge_tax_Module_SumCoverage/`(project level) contain the joint profiles:

| File / Directory | Description |
|------------------|-------------|
| `detail_for_each_seq/{sample}.detail_for_each_seq.tsv.gz` | Per-ORF/sequence annotation table (columns documented below). **Only exported when `--merge-output-detail` is set** (or `output_detail: true` in the config); otherwise an empty file is created |
| `summary/{sample}.summary_Tax.tsv` | Taxon counts/abundance summary per source |
| `summary/{sample}.summary_ORF_KO.tsv` | KO count summary per source |
| `summary/{sample}.summary_ORF_Tax_KO.tsv` | Combined taxon–KO source summary |
| `summary/{sample}.summary_ORF_Source.tsv` | ORF counts by analytical source |
| `summary/{sample}.summary_ORF_Tax_Source.tsv` | ORF counts by taxonomy novelty and analytical source |
| `KO_Taxa_RelativeAbundance/{sample}.KO_Taxa_RelativeAbundance.Taxa.{rank}.tsv` | KO relative abundance per taxon at a given rank |
| `KO_Taxa_SumCoverage/{sample}.KO_Taxa_SumCoverage.Taxa.{rank}.tsv` | KO depth per taxon at a given rank |
| `Taxa_abundance/{sample}.Taxa_abundance.tsv` | Taxon depth table |
| `Taxa_abundance/{sample}.Taxa_abundance.CAMI_format.tsv` | **CAMI-format taxonomic profile** (optional; see "CAMI-format taxonomic profile" above) |
| `KO_depth/{sample}.KO_depth.tsv` | Community KO depth table |

##### Columns of `detail_for_each_seq.tsv.gz`

The per-ORF detail table contains one row per ORF (per KO in `split_multiple_KOs` mode):

| Column | Meaning |
|--------|---------|
| `qaccver` | ORF identifier |
| `KO` | KEGG Orthology identifier; `Unclassified` if no KO was assigned. With `KO_mode=keep_multiple_KOs`, multiple KOs are joined by `_`; with `split_multiple_KOs`, the ORF is expanded into one row per KO |
| `Taxonomy` | Full GTDB-style taxonomy string of the sequence (`d__;p__;c__;...`) |
| `NewTax` | Novelty status of the taxon: `Known species`, `New species`/`New genus`/`New family`/... (novel at that rank), `Unclassified`, or `Root` |
| `taxid`, `Lineage` | Taxon id and its taxid lineage path; present only when CAMI output is enabled (`--merge-cami-format-output`) |
| `Scaled_Avg_fold` | Per-KO depth attributed to this ORF row: the sequence's average fold (contig/MAG coverm depth, or 1 per read) divided by the number of KO annotations in `split_multiple_KOs` mode |
| `ORFLen` | ORF length in bp |
| `ORFRA` | ORF relative abundance by coverage-depth share: `1e6 * Scaled_Avg_fold / sum(Scaled_Avg_fold)` — GPM/TPM-style (depth = bases/length embeds gene-length normalization); this is the measure aggregated downstream, e.g. `KO_RelativeAbundance = sum(ORFRA)` per KO |
| `ORFRA_Bases` | ORF relative abundance by covered-base share: `1e6 * Scaled_Avg_fold * ORFLen / sum(Scaled_Avg_fold * ORFLen)` — CPM-style (reads/bases share) |
| `Source` | Analytical source of the sequence: `Read`, `Contig`, `mMAG`, `vMAG`, etc. |

##### Key columns of the other merge tables

**`Taxa_abundance/{sample}.Taxa_abundance.tsv`** (per-taxon abundance, one row per taxon × rank):

| Column | Meaning |
|--------|---------|
| `Level` | Taxonomic rank code: `D/P/C/O/F/G/S` = Domain/Phylum/Class/Order/Family/Genus/Species |
| `Taxonomy` | Full taxonomy path of the taxon up to that rank |
| `Taxa_ContigNum` | Number of contigs/scaffolds assigned to the taxon (counting contigs/scaffolds inside the genomes of that taxon). Used consistently across all abundance tables: every mode's `Taxa_abundance.tsv` (including `m`/`pmr` and the read-count table of `vm`), and `vm`'s coverage table `Taxa_SumCoverage.tsv` (whose per-genome depth sums are still computed at genome level; only the count column is contig-based). Not present in integrated-mode (`cr`/`mcr`/`vcr`/`vmcr`) tables |
| `Taxa_ReadCount` | Read count assigned to the taxon. For contig/read sources this is a coverage-derived estimated read count (`round(Taxa_Bases / ReadLength)`); for MAG sources in `m`/`pmr` the column is instead named `Taxa_SumCoverage` and holds summed depth, not a read count. See "ReadCount interpretation" above for the exact conversion per mode and read type |
| `Taxa_ReadCount_<src>`, `Taxa_ReadCount_read`, `Taxa_ReadCount_<mode>` | Integrated modes (`cr`/`mcr`/`vcr`/`vmcr`) only: per-source read-count estimates (`<src>` = `_contig`/`_mc`/`_vc`/`_vmc`; `_read` = reads not mapped to the assembly/MAG set) and their sum. The final `Taxa_ReadCount` equals `Taxa_ReadCount_<mode>` |
| `Taxa_RelativeAbundance` | Relative abundance (%) of the taxon within the sample at that rank; sums to 100 per level. For MAG sources in `m`/`pmr` it is a share of depth, and the denominator covers only the quality-filtered MAG subset. In integrated modes (`cr`/`mcr`/`vcr`/`vmcr`) it is the integrated, bases-weighted combination of the two sources (see the per-mode table in "Long-format table columns") |
| `Taxa_RelativeAbundance_<src>`, `Taxa_RelativeAbundance_read`, `Taxa_RelativeAbundance_<mode>` | Integrated modes only: within-source percentages (each source normalized to its own total, summing to 100 separately) and the integrated value. The final `Taxa_RelativeAbundance` equals `Taxa_RelativeAbundance_<mode>`; see the per-mode table in "Long-format table columns" for formulas |

**`KO_depth/{sample}.KO_depth.tsv`** (per-KO summary, one row per KO): same columns as `KO_Sample.long.tsv` above (`KO`, `KO_ORFNum`, `KO_SumCoverage`, `KO_RelativeAbundance`, `ORFLen_median`). `KO_RelativeAbundance` sums to 1e6 per sample (over ORFs passing the `minORFLen`/`KO_mode` pre-filters).

**`detail_for_each_seq/{sample}.detail_for_each_{rank}.tsv`** (KO × taxon long table, one row per KO × taxon at the given rank):

| Column | Meaning |
|--------|---------|
| `sample`, `KO`, `{rank}` | Grouping keys (taxon name is the full path up to that rank) |
| `ORF_Num` | Number of ORFs annotated with the KO in that taxon |
| `Taxa_KO_SumCoverage` | Sum of per-ORF `Scaled_Avg_fold` for the KO in that taxon |
| `Taxa_KO_RelativeAbundance` | Sum of per-ORF `ORFRA` for the KO in that taxon |

**`KO_Taxa_SumCoverage/{sample}.KO_Taxa_SumCoverage.Taxa.{rank}.tsv`** and **`KO_Taxa_RelativeAbundance/{sample}.KO_Taxa_RelativeAbundance.Taxa.{rank}.tsv`** (wide matrices): rows are KOs, columns are `{sample}---{taxon}`; cell values are `Taxa_KO_SumCoverage` (depth) or `Taxa_KO_RelativeAbundance` (relative abundance) respectively. Taxa with fewer than `min_KO_num_in_one_taxon` KOs are dropped from the wide matrices. Note that the `detail_for_each_seq/` long tables are exported **before** the `min_KO_num_in_one_taxon` filter and therefore retain all taxa.

#### Metabolic pathway/module abundance tables (mclink outputs)

Metalink uses the `mclink` R package to compute metabolic pathway/module abundance and completeness from KO profiles. The results are written as two kinds of module-level tables that differ in what the columns represent.

**How module scores are calculated**

For each KEGG module, mclink aggregates KO-level values according to the module definition string:

- Spaces and plus signs (`+`) between KOs are treated as **AND** operators (required components).
- Commas (`,`) are treated as **OR** operators (alternative components).
- Default aggregation:
  - `mean` for plus-separated KOs,
  - `max` for comma-separated KOs in completeness mode (hard-coded; not affected by the `comma_scale_method` configuration in completeness mode),
  - `sum` for comma-separated KOs in abundance mode (affected by the `comma_scale_method` configuration in abundance mode).

KO relative abundances (`KO_RelativeAbundance`, `Taxa_KO_RelativeAbundance`) are GPM/TPM-like normalized (coverage-depth share × 1e6; since depth = bases/length, gene-length normalization is embedded, so for uniform-length short reads this equals TPM), so each sample sums to 1e6 (over ORFs passing the `minORFLen`/`KO_mode` pre-filters). Taxon relative abundances (`Taxa_RelativeAbundance_*`) are per-sample percentages that sum to 100; the exact formula and denominator scope depend on the mode — see the per-mode table in "Long-format table columns".

**Community module tables** (project level, with one column per sample: `03_Module_Sample/{project}/`, with three parallel subdirectories: `Completeness/` and `RelativeAbundance/` + `SumCoverage/` for the two abundance scales):

- Rows are KEGG modules.
- Columns are `Module_Entry`, `Level_2`, `Level_3`, `Module_Name`, `Definition`, and one column per sample.
- Files:
  - `Completeness/mc_completeness.tsv`: module completeness scores (0–1); computed once and shared by both abundance scales. KO filtering (minimum sample number / prevalence / abundance) is always derived from the relative-abundance matrix and then applied to both scales, so the two scales contain exactly the same KOs and samples and differ only in the base values.
  - `RelativeAbundance/mc_abundance.tsv` / `SumCoverage/mc_abundance.tsv`: module abundance aggregated from `KO_RelativeAbundance` / `KO_SumCoverage` respectively.
  - `RelativeAbundance/mc_abundance_filtered_by_completeness.tsv` / `SumCoverage/mc_abundance_filtered_by_completeness.tsv`: completeness-filtered abundance (see below); the SumCoverage version is the input of the module barplots.
  - `Completeness/mc_detected_KOs.tsv`: space-separated KOs detected for each module in each sample.
- These are community-level profiles: each module score is calculated from the KO profile of the whole sample.
- Scaled/transformed per-pathway outputs (`mc_by_pathway*` under `Completeness/`, from the completeness run; `log_scale_*` and `avg_scale_*` inside each scale subdirectory, e.g. `RelativeAbundance/log_scale_by_pathway/`):
  - `Completeness/mc_by_pathway/`: per-pathway module completeness tables, with `mc_by_pathway_heatmap/` (PDF + interactive HTML heatmaps).
  - `log_scale_by_pathway/`: per-pathway module abundance transformed by `log10(value + 1)` to reduce the dynamic range.
  - `avg_scale_by_pathway/`: for each module, the abundance is converted to `log2(sample_value / row_mean)`; zeros are preserved as zero. This highlights whether a sample has above-average (`> 0`) or below-average (`< 0`) abundance for each module. Generated only when there are ≥ 2 samples (≥ 2 taxa for the taxon-level tables).
  - `log_scale_by_pathway_filtered/` and `avg_scale_by_pathway_filtered/` (with their `*_heatmap/` directories): completeness-filtered versions of the above. Filtering is **per cell** (module × sample): any cell whose module completeness is below the threshold (default 0.5) is set to zero — the module row itself is kept. This removes low-confidence values that are unlikely to be truly present in the sample, so the filtered tables are the recommended input for heatmaps and downstream pathway-abundance analyses.
- Controlled by the project-level `03_mclink_sample` parameters, e.g. `--mclink-min-ko-num-per-sample`, `--mclink-min-ko-prevalence-per-sample`, `--mclink-min-ko-abundance-per-sample`, `--mclink-completeness-per-sample`. The KO filter thresholds (minimum sample number / prevalence / abundance) are evaluated on relative abundances re-normalized to 1e6 per sample.

**Taxon-level module tables** (`06_module_completeness/{sample}/{rank}/` at sample level and `06_module_completeness/{project}/{rank}/` at project level; each contains three parallel subdirectories: `Completeness/`, `RelativeAbundance/` and `SumCoverage/`):

- Rows are KEGG modules.
- Columns are `Module_Entry`, `Level_2`, `Level_3`, `Module_Name`, `Definition`, and one column per taxon at the chosen rank (e.g. `Phylum`).
- Values are module completeness or abundance for each taxon, calculated from the KO relative abundance (or KO coverage, in the `SumCoverage/` tables) attributed to that taxon. The project-level tables are computed from the project-level mean Taxa-KO relative abundance / coverage across samples; taxon filtering is always derived from the relative-abundance matrix and applied to both scales.
- These tables answer: "which metabolic pathways are complete/abundant in which taxa?"
- Controlled by `06_mclink_taxon` parameters, e.g. `--mclink-sample-min-ko-num-per-taxon`, `--mclink-sample-min-ko-abundance-per-taxon`, `--mclink-sample-topn-taxon`, `--mclink-sample-completeness-per-taxon`.


### Other Summary Tables (mMAGs and vMAGs)

#### `mMAG_summary_info.tsv` — mMAG summary

One row per prokaryotic MAG (bin). Found at `results/m-sample/09_summary/{sample}/` (per sample) and `results/m-project/04_summary/{project}/` (project-wide, first column named `ID`; the two dRep columns are recomputed from cross-sample dereplication).

| Column | Meaning |
|--------|---------|
| `Prokaryotes` / `ID` | MAG (bin) ID, e.g. `{sample}_bin.1`. |
| `dRep_99_representative` | Representative genome of the dRep ANI 99% cluster (strain-level dereplication) this MAG belongs to |
| `dRep_95_representative` | Representative genome of the dRep ANI 95% cluster (species-level dereplication) |
| `coverm_abundance` | CoverM depth of this MAG in the sample (`trimmed_mean` by default, with `mean` also supported) |
| `relative_abundance` | `coverm_abundance` divided by the sum over all MAGs in the sample (0–1) |
| `closest_genome_reference` | Closest GTDB reference genome accession (GTDB-Tk only; absent with `CAT_pack` taxonomy) |
| `Raw_Taxonomy` | Raw classification string from GTDB-Tk (default) or BAT |
| `Domain`–`Strain` | Seven canonical ranks plus the strain identifier; unclassified ranks are filled as e.g. `p__unclassified <Domain> phylum` |
| `NewTax` | Novelty flag: `Known species`, `Unclassified species/genus/family/...` (first unclassified rank), `Root`, or `Unclassified` |
| `Completeness2` / `Contamination2` | CheckM2 completeness / contamination (%) |
| `Completeness_Model_Used` / `Translation_Table_Used` | CheckM2 model used for estimation / translation table used for gene prediction |
| `Completeness1` / `Contamination1` / `strain_heterogeneity` | CheckM completeness / contamination / strain heterogeneity (%); present only in `checkm_checkm2` mode, otherwise `NA` |
| `GC (%)` … `N90`, `Total scaffolds/length (>= N bp)` | MAG scaffold statistics: GC content, scaffold count, total/N bases, average/longest/shortest scaffold length, L50/N50/L75/N75/L90/N90, and counts/lengths of scaffolds ≥ 1 Mb / 100 kb / 10 kb / 1 kb |
| `Protein count` / `Coding bases` / `Coding density (%)` / `Average gene length` | Statistics of Pyrodigal-predicted proteins: protein count, total coding bases (bp), coding density (100 × coding bases / total bases), and mean gene length (bp) |

Variants of this table:

| File | Description |
|------|-------------|
| `mMAG_summary_info.filter.tsv` | Rows of `mMAG_summary_info.tsv` that pass the configured completeness/contamination thresholds. Written by the `05_merge_tax_fun_depth` step of each integrated mode at `results/<mode>-sample/05_merge_tax_fun_depth/{sample}.mMAG_summary_info.filter.tsv` (`<mode>` = `m`/`mc`/`mcr`/`vm`/`vmc`/`vmcr`); in `pmr` mode the project-level equivalent is `results/pmr_m-project/02_quality_gate/{project}.mMAG_summary_info.filter.tsv` (`pmr --mags m`) or `results/pmr_vm-project/02_quality_gate/{project}.mMAG_summary_info.filter.tsv` (`pmr --mags vm`) |
| `mMAG_species_summary_info.tsv` (same directory) | Aggregated by `dRep_95_representative`: one row per species-level cluster, taxonomy/quality/statistic columns taken from the representative genome, with `sum_coverm_abundance` and `sum_relative_abundance` summed over all cluster members |

#### `vMAG_summary_info.tsv` — vMAG summary

One row per vMAG (a vRhyme bin or an unbinned viral scaffold). Found at `results/v-sample/10_summary/{sample}/` and `results/v-project/10_summary/{suffix}/{project}/`.

| Column | Meaning |
|--------|---------|
| `Virus` | vMAG ID: vRhyme bin name (`{sample}_vRhyme_bin_N`) or unbinned viral scaffold name (`{sample}_vRhyme_unbinned_N`) |
| `cluster` | Representative genome of the vClust cluster (default ANI ≥ 95%, approximately a viral species) |
| `scaffold` | Comma-separated IDs of the contigs/scaffolds composing this vMAG. Fragment scaffolds (sub-regions of a longer host contig) carry the parent-contig coordinates in their IDs: `{parent}\|provirus_S_E` (geNomad) or `{parent}\|vs2region_S_E` (VirSorter2/CheckV) — S/E are 1-based inclusive positions on the parent contig |
| `lytic_state` | Lytic/lysogenic state inferred from geNomad (provirus topology + integrase) or VirSorter2 evidence: `lytic_virus`, `lysogenic_virus`, or scaffold-level `lytic_scaffold` / `lysogenic_scaffold` / `integrated_prophage` |
| `checkv_quality` | CheckV quality tier: `Complete`, `High-quality`, `Medium-quality`, `Low-quality`, or `Not-determined` |
| `miuvig_quality` | CheckV quality tier per the MIUViG standard |
| `genome_size` / `scaffold_num` / `protein_count` | Total length (bp), scaffold count, and predicted protein (CDS) count of the vMAG |
| `AMG_KOs` | Auxiliary metabolic genes as `KO(copy_number)` pairs, e.g. `K00018(3);K01953(4)`; filtered to remove likely host contamination |
| `completeness` / `completeness_method` | CheckV-estimated genome completeness (%) and the estimation method |
| `coverm_abundance` | CoverM depth of this vMAG in the sample (`trimmed_mean` by default, with `mean` also supported) |
| `relative_abundance` | `coverm_abundance` divided by the sum over all vMAGs in the sample (0–1) |
| `lineage` | Full CAT/BAT classification lineage (with Metalink taxids) |
| `superkingdom`–`species` | Classification ranks from BAT |

Variants of this table:

| File | Description |
|------|-------------|
| `vMAG_summary_info.filter.tsv` | Rows of `vMAG_summary_info.tsv` whose `checkv_quality` passes the configured threshold. Written by the `05_merge_tax_fun_depth` step of each integrated mode at `results/<mode>-sample/05_merge_tax_fun_depth/{sample}.vMAG_summary_info.filter.tsv` (`<mode>` = `vc`/`vcr`/`vm`/`vmc`/`vmcr`); in `pmr` mode the project-level equivalent is `results/pmr_v-project/02_quality_gate/{project}.vMAG_summary_info.filter.tsv` (`pmr --mags v`) or `results/pmr_vm-project/02_quality_gate/{project}.vMAG_summary_info.filter.tsv` (`pmr --mags vm`) |
| `vMAG_species_summary_info.tsv` | Aggregated by vClust `cluster` (one row per viral species-level cluster); `coverm_abundance` summed over cluster members, other columns from a cluster member. Produced by the `v` chain at `results/v-sample/10_summary/{sample}/` and `results/v-project/10_summary/{suffix}/{project}/`. The `pmr`-mode equivalent is the `04_summary` abundance matrix (`vMAG_species_abundance_matrix.tsv` for `--mags v`, `mMAG_vMAG_species_abundance_matrix.tsv` for `--mags vm`) |

#### Cross-sample species abundance matrices

`mMAG_species_abundance_matrix.tsv` (`pmr --mags m`), `vMAG_species_abundance_matrix.tsv` (`pmr --mags v`), and `mMAG_vMAG_species_abundance_matrix.tsv` (`pmr --mags vm`) are built by merging the selected per-sample MAG depth tables (CoverM for BAM source or AEMB for AEMB source) and annotating them from the corresponding `02_quality_gate` filter table (`{project}.mMAG_summary_info.filter.tsv` and/or `{project}.vMAG_summary_info.filter.tsv`). The annotation depends on `--mags`: for `m`/`v` (single genome type) the matrix is a self-contained species-level summary carrying **all** filter columns; for `vm` (combined) only the seven rank columns `Domain`–`Species` are kept so the mMAG/vMAG rows align on the same columns.

| File | Location | Rows (representative genomes) |
|------|----------|-------------------------------|
| `mMAG_species_abundance_matrix.tsv` | `results/pmr_m-project/04_summary/{project}/` (`pmr --mags m`) | Project-level dRep dereplicated mMAGs at the ANI level selected by `--pmr-drep-ani` (default 95%, `results/m-project/01_drep_project_95/{project}/dereplicated_genomes/`; 99% uses `01_drep_project_99`), against which all samples' reads are mapped |
| `vMAG_species_abundance_matrix.tsv` | `results/pmr_v-project/04_summary/{project}/` (`pmr --mags v`) | Project-level vClust cluster representative genomes |
| `mMAG_vMAG_species_abundance_matrix.tsv` | `results/pmr_vm-project/04_summary/{project}/` (`pmr --mags vm`) | Combined project-level dRep mMAGs at the ANI level selected by `--pmr-drep-ani` (default 95%) and vClust vMAG cluster representatives, quantified jointly against one reference |

### Visualization Outputs

| File pattern | Description |
|--------------|-------------|
| `Barplot.Taxa.{D,P,C,O,F,G,S}.tsv` / `.pdf` | Stacked barplot data and plot per taxonomic rank (7 ranks, Domain–Species); input is `Taxa_Sample.Taxa_ReadCount.wide.tsv` (`Taxa_Sample.Taxa_SumCoverage.wide.tsv` for `m`/`pmr` modes) |
| `Barplot.Module.Level_2.{tsv,pdf}` | Level-2 module barplot |
| `Barplot.Module.Level_3.{tsv,pdf}` | Level-3 module barplot |
| `Barplot.Module.Module_Name.{tsv,pdf}` | Module-level barplot |
| `Barplot.Module.Energy.{Level_3}.{tsv,pdf}` | Module barplots broken down by Level_3 category, generated only within Level_2 "Energy metabolism"; module barplots use `mc_abundance_filtered_by_completeness.tsv` as input |
| `*_heatmap/` directories | PDF and interactive HTML heatmaps of module abundance/completeness |

All `Barplot.*.tsv` files contain within-sample relative abundance percentages (each sample column sums to 100 over the plotted categories). The top `TopN` categories are kept, the remainder are merged into a grey `Others` category, categories that are zero in all samples are dropped, and `TopN` is capped at 29.

---

## Optimizations & Patches to Third-Party Tools

Metalink applies the following bin-refinement optimizations automatically during workflow execution.

### MetaWRAP

- **CheckM2 support in MetaWRAP bin refinement**: Metalink supports CheckM2-based MetaWRAP bin refinement. Use `--bin-quality-method checkm2` (default) for CheckM2-only evaluation or `checkm_checkm2` to retain CheckM while also producing CheckM2 reports.
- **CheckM/CheckM2 compatibility with dRep**: Quality results are passed to dRep through `--genomeInfo`, avoiding another quality-evaluation pass on dereplicated MAG sets. CheckM2's strain-heterogeneity contribution is set to zero.

### ViWrap

- **Prophage coordinates in VS2+VIBRANT (`vs_vb`) mode**: Added parent-contig coordinates for lysogenic phage fragments, consistent with the geNomad result structure.


---


## FAQ & Troubleshooting

### Q: Can I use pre-trimmed reads, pre-assembled contigs, or pre-binned MAGs?

Yes. Use `--skip-level 1` (pre-trimmed reads), `--skip-level 2` (pre-assembled contigs in the `contig_file` column of `sample.tsv`), or `--skip-level 3` (pre-binned MAGs in the `mMAG_dir` column of `sample.tsv`). See [Skip-Level: Reusing Pre-Computed Results](#skip-level-reusing-pre-computed-results).

### Q: How do I choose the kraken2 confidence thresholds for taxonomic and functional classification?

Metalink applies kraken2 confidence thresholds for **taxonomic classification** at three analytical levels:

| Parameter | Default | Applies to |
|-----------|---------|------------|
| `--reads-taxonomy-kraken2-confidence` | `0.6` | Read taxonomy (`r` mode) |
| `--contigs-taxonomy-kraken2-confidence` | `0.7` | Contig taxonomy (`c`, `cr`, `mc`, `mcr`, etc.) |
| `--<mode>-taxonomy-kraken2-confidence` | `0.7` | Unmapped read taxonomy in integrated modes |

and for **functional classification** (kraken2 against the LCFH database) at the corresponding levels:

| Parameter | Default | Applies to |
|-----------|---------|------------|
| `--reads-function-kraken2-confidence` | `0.00` | Read function (`r` mode) |
| `--contigs-function-kraken2-confidence` | `0.05` | Contig function (`c`, `cr`, `mc`, `mcr`, etc.) |
| `--mmags-function-kraken2-confidence` | `0.05` | mMAG function (`m`, `pmr`, etc.) |
| `--<mode>-function-kraken2-confidence` | `0.05` | Unmapped read function in integrated modes |

The defaults above apply to the **full database** (`kraken2_raw`). When a **reduced kraken2 database** (e.g. `kraken2_16GB`) is used, default confidence threshold is to **`0`**, because the sparser k-mer coverage of a reduced database would otherwise leave most sequences unclassified.

**General principle**: Lower confidence thresholds increase sensitivity (recall) at the cost of precision, which is typically preferable for complex communities where strict thresholds cause substantial under-classification. The optimal choice depends on sample complexity, database composition, and the scientific question (e.g., precision vs. recall priority).

For systematic benchmarking of kraken2 confidence thresholds across simulated communities, see:

> Wright RJ, Comeau AM, Langille MGI. From defaults to databases: parameter and database choice dramatically impact the performance of metagenomic taxonomic classification tools. *Microbial Genomics*. 2023;9(3):000949. https://doi.org/10.1099/mgen.0.000949

### Q: How should I interpret abundance and relative abundance — are they cell counts or molecule counts?

It depends on the metric. Sequencing signal is proportional to copy number × sequence length, so whether an abundance value can be read as a "count" depends on whether the length has been normalized out:

- **Read counts / read bases** — the `Taxa_ReadCount` taxonomy abundance in the merged `Taxa_abundance` tables (produced by `r`, `c`, `cr`, `mc`, `mcr`, `vc`, `vcr`, `vm`, `vmc`, `vmcr`): in `r` this is the actual number of classified reads; elsewhere it is an *equivalent* read count computed as mapped bases ÷ read length, where mapped bases = sequence length × depth. Either way the value is proportional to cell number × genome length ÷ read length: a *sequence amount*, **not** a cell count — species with larger genomes get more reads at the same cell number. Valid for comparing the same taxon across samples (after normalizing for sequencing depth); biased when comparing different taxa within a sample.
- **mMAG / vMAG coverage** (`coverm_abundance`): per-genome depth with genome length normalized out. CoverM `trimmed_mean` (default) or `mean` is used by `m`, `v`, and BAM-source `pmr`; AEMB-source `pmr` uses length-weighted MAG mean depth. Depth ∝ cellular abundance, and `relative_abundance` ≈ the cell fraction among the recovered genomes. It appears in:
  - `vMAG_summary_info.tsv` (`v-sample/`, all virus modes) — per-vMAG `coverm_abundance`;
  - `mMAG_summary_info.tsv` (`m-project/`, `m` and `pmr` modes) — per-mMAG `coverm_abundance`;
  - the three species tables (`mMAG_species_abundance_matrix.tsv`, `vMAG_species_abundance_matrix.tsv`, `mMAG_vMAG_species_abundance_matrix.tsv`) — one `{sample} Trimmed Mean` or `{sample} Mean` column per sample, according to the `pmr` depth source;
  - the `Taxa_SumCoverage` columns of the `m`/`pmr` taxonomy abundance tables — per-taxon sums of MAG depths.

  The caveat: the denominator only includes recovered genomes (the unassembled/unbinned part of the community is not counted), and the interpretation assumes ~1 genome copy per cell (a good approximation for bacteria/archaea; replicating viruses may carry multiple copies).
- **Function (KO) depth** (`KO_depth`, `KO_Taxa_SumCoverage`, etc.): gene-length-normalized, so ∝ the **total copy number** of that function in the sample, and the relative abundance ≈ copy-number share. This also holds for read-mode function: each read-derived ORF contributes `ORFLen / (3 × len_median)` (normalized by the KO reference median length) instead of 1, putting it on the same coverage scale. These are community-wide copy numbers — for per-cell copy numbers, divide by the cellular abundance (depth) of the carrier taxa.

### Q: Can I mix paired-end and single-end samples in one run?

No. All samples in a single run must use the same read type.

### Q: How much memory does Metalink need?

Memory requirements vary by mode and dataset size:
- **Assembly**: ~100–800 GB RAM depending on dataset size
- **Kraken2 taxonomic database**: ~16/64/256 GB RAM for the `kraken2_16GB`/`kraken2_64GB`/`kraken2_256GB` variants (kraken2 loads the database into RAM; the bundled bracken files only add disk usage, not kraken2 RAM); `kraken2_raw` needs hundreds of GB
- **Kraken2 functional database**: ~16 GB RAM for the `kraken2_16GB` variant; `kraken2_raw` needs RAM comparable to its on-disk size

See the database table in [Which databases do I need?](#which-databases-do-i-need) for the approximate disk space each database variant occupies.

### Q: What if my run fails on the cluster?

1. Check `{work_dir}/logs/` for error messages
2. Check cluster-specific logs (e.g., Slurm `.err` files)
3. If a specific tool failed, adjust its parameters (e.g., increase `--bin-refinement-metawrap-max-memory-gb`)
4. Re-run with `--ri`/`--rerun-incomplete` to resume

### Q: How often is the Metalink database updated?

Metalink databases are updated on a **two-year cycle**. Each update tracks the taxonomy-system changes of **GTDB** (prokaryotes) and **ICTV** (viruses) and rebuilds the Metalink taxonomy database from them. The **LCFH** function database is rebuilt from the functions carried by the genomes in the taxonomy database.

### Q: Where can I get help?

- **Bug reports**: [GitHub Issues](https://github.com/LiuyangLee/Metalink/issues)
- **Snakemake help**: [Stack Overflow (snakemake tag)](https://stackoverflow.com/questions/tagged/snakemake)

---

## Citation

If you use Metalink in your research, please cite:

> Li et al. (2026). Metalink: Joint taxonomic and functional profiling of metagenomes and metatranscriptomes across resolution scales. *bioRxiv*. https://doi.org/10.64898/2026.10.13.759005

Additionally, please cite the underlying tools and databases used in your analysis:

### Workflow Engine

- Köster, J. & Rahmann, S. Snakemake—a scalable bioinformatics workflow engine. *Bioinformatics* 28, 2520–2522 (2012).

### Read Preprocessing & Assembly

- Chen, S. Ultrafast one-pass FASTQ data preprocessing, quality control, and deduplication using fastp. *iMeta* 2, e107, doi:10.1002/imt2.107 (2023).
- Li, D. et al. MEGAHIT: an ultra-fast single-node solution for large and complex metagenomics assembly via succinct de Bruijn graph. *Bioinformatics* 31, 1674–1676, doi:10.1093/bioinformatics/btv033 (2015).
- Nurk, S., Meleshko, D., Korobeynikov, A. & Pevzner, P. A. metaSPAdes: a new versatile metagenomic assembler. *Genome Research* 27, 824–834, doi:10.1101/gr.213959.116 (2017).
- Bushmanova, E., Antipov, D., Lapidus, A. & Prjibelski, A. D. rnaSPAdes: a de novo transcriptome assembler and its application to RNA-Seq data. *GigaScience* 8, giz100, doi:10.1093/gigascience/giz100 (2019).
- Kolmogorov, M. et al. metaFlye: scalable long-read metagenome assembly using repeat graphs. *Nature Methods* 17, 1103–1110, doi:10.1038/s41592-020-00971-x (2020).

### Read Mapping & Abundance Estimation

- Vasimuddin, M., Misra, S., Li, H. & Aluru, S. Efficient architecture-aware acceleration of BWA-MEM for multicore systems. *2019 IEEE International Parallel and Distributed Processing Symposium (IPDPS)*, 314–324.
- Li, H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. *arXiv* (2013).
- Li, H. & Homer, N. Fast genomic read alignment with minibwa. *Bioinformatics*, doi:10.1093/bioinformatics/btag856 (2026).
- Sahlin, K. Strobealign: flexible seed size enables ultra-fast and accurate read alignment. *Genome Biology* 23, 260, doi:10.1186/s13059-022-02831-7 (2022).
- Pan, S. et al. AEMB: efficient abundance estimation for metagenomic binning. *bioRxiv*, 2025.2007.2030.667338, doi:10.1101/2025.07.30.667338 (2025).
- Danecek, P. et al. Twelve years of SAMtools and BCFtools. *GigaScience* 10, giab008, doi:10.1093/gigascience/giab008 (2021).

### MAG Binning

- Kang, D. D. et al. MetaBAT 2: an adaptive binning algorithm for robust and efficient genome reconstruction from metagenome assemblies. *PeerJ* 7, e7359, doi:10.7717/peerj.7359 (2019).
- Wu, Y. W., Simmons, B. A. & Singer, S. W. MaxBin 2.0: an automated binning algorithm to recover genomes from multiple metagenomic datasets. *Bioinformatics* 32, 605–607, doi:10.1093/bioinformatics/btv638 (2016).
- Alneberg, J. et al. Binning metagenomic contigs by coverage and composition. *Nature Methods* 11, 1144–1146, doi:10.1038/nmeth.3103 (2014).
- Wang, Z., Huang, P., You, R., Sun, F. & Zhu, S. MetaBinner: a high-performance and stand-alone ensemble binning method to recover individual genomes from complex microbial communities. *Genome Biol* 24, 1, doi:10.1186/s13059-022-02832-6 (2023).
- Wang, Z. et al. Effective binning of metagenomic contigs using contrastive multi-view representation learning. *Nature Communications* 15, 585, doi:10.1038/s41467-023-44290-z (2024).
- Pan, S., Zhao, X.-M. & Coelho, L. P. SemiBin2: self-supervised contrastive learning leads to better MAGs for short- and long-read sequencing. *Bioinformatics* 39, i21–i29, doi:10.1093/bioinformatics/btad209 (2023).
- Nissen, J. N. et al. Improved metagenome binning and assembly using deep variational autoencoders. *Nat Biotechnol*, doi:10.1038/s41587-020-00777-4 (2021).
- Liu, C.-C. et al. MetaDecoder: a novel method for clustering metagenomic contigs. *Microbiome* 10, 46, doi:10.1186/s40168-022-01237-8 (2022).
- Liu, C.-C. et al. MetaCAT enables reconstruction of high-quality microbial genomes and their association with host traits from metagenomic data. *Nature Microbiology*, doi:10.1038/s41564-026-02472-7 (2026).

### MAG Bin Refinement & Quality Assessment

- Mainguy, J. & Hoede, C. Binette: a fast and accurate bin refinement tool to construct high quality Metagenome Assembled Genomes. *Journal of Open Source Software* 9, doi:10.21105/joss.06782 (2024).
- Uritskiy, G. V., DiRuggiero, J. & Taylor, J. MetaWRAP—a flexible pipeline for genome-resolved metagenomic data analysis. *Microbiome* 6, 158, doi:10.1186/s40168-018-0541-1 (2018).
- Parks, D. H. et al. CheckM: assessing the quality of microbial genomes recovered from isolates, single cells, and metagenomes. *Genome Research* 25, 1043–1055, doi:10.1101/gr.186072.114 (2015).
- Chklovski, A., Parks, D. H., Woodcroft, B. J. & Tyson, G. W. CheckM2: a rapid, scalable and accurate tool for assessing microbial genome quality using machine learning. *Nature Methods* 20, 1203–1212, doi:10.1038/s41592-023-01940-w (2023).
- Orakov, A. et al. GUNC: detection of chimerism and contamination in prokaryotic genomes. *Genome Biology* 22, 178, doi:10.1186/s13059-021-02393-0 (2021).

### Taxonomic Classification

- Chaumeil, P.-A., Mussig, A. J., Hugenholtz, P. & Parks, D. H. GTDB-Tk v2: memory friendly classification with the Genome Taxonomy Database. *Bioinformatics* 38, 5315–5316, doi:10.1093/bioinformatics/btac672 (2022).
- von Meijenfeldt, F. A. B. et al. Robust taxonomic classification of uncharted microbial sequences and bins with CAT and BAT. *Genome Biology* 20, 217, doi:10.1186/s13059-019-1817-x (2019).
- Wood, D. E., Lu, J. & Langmead, B. Improved metagenomic analysis with Kraken 2. *Genome Biology* 20, 257, doi:10.1186/s13059-019-1891-0 (2019).

### Functional Annotation

- Kanehisa, M., Furumichi, M., Tanabe, M., Sato, Y. & Morishima, K. KEGG: new perspectives on genomes, pathways, diseases and drugs. *Nucleic Acids Research* 45, D353–D361, doi:10.1093/nar/gkw1092 (2017).
- Huerta-Cepas, J. et al. eggNOG 5.0: a hierarchical, functionally and phylogenetically annotated orthology resource based on 5,090 organisms and 2,502 viruses. *Nucleic Acids Research* 47, D309–D314, doi:10.1093/nar/gky1085 (2019).
- Buchfink, B., Xie, C. & Huson, D. H. Fast and sensitive protein alignment using DIAMOND. *Nature Methods* 12, 59–60, doi:10.1038/nmeth.3176 (2015).
- Steinegger, M. & Söding, J. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology* 35, 1026–1028, doi:10.1038/nbt.3988 (2017).

### Viral Analysis

- Camargo, A. P. et al. Identification of mobile genetic elements with geNomad. *Nature Biotechnology* 42, 1303–1312, doi:10.1038/s41587-023-01953-y (2023).
- Guo, J. et al. VirSorter2: a multi-classifier, expert-guided approach to detect diverse DNA and RNA viruses. *Microbiome* 9, 37, doi:10.1186/s40168-020-00990-y (2021).
- Nayfach, S. et al. CheckV assesses the quality and completeness of metagenome-assembled viral genomes. *Nature Biotechnology* 39, 578–585, doi:10.1038/s41587-020-00774-7 (2021).
- Kieft, K., Zhou, Z. & Anantharaman, K. VIBRANT: automated recovery, annotation and curation of microbial viruses, and evaluation of viral community function from genomic sequences. *Microbiome* 8, 90, doi:10.1186/s40168-020-00867-0 (2020).
- Kieft, K., Adams, A., Salamzade, R., Kalan, L. & Anantharaman, K. vRhyme enables binning of viral genomes from metagenomes. *Nucleic Acids Research* 50, e83, doi:10.1093/nar/gkac341 (2022).
- Roux, S. et al. iPHoP: An integrated machine learning framework to maximize host prediction for metagenome-derived viruses of archaea and bacteria. *PLOS Biology* 21, e3002083, doi:10.1371/journal.pbio.3002083 (2023).
- Zielezinski, A. et al. Ultrafast and accurate sequence alignment and clustering of viral genomes. *Nature Methods* 22, 1191–1194, doi:10.1038/s41592-025-02701-7 (2025).

### MAG Dereplication & Coverage

- Olm, M. R., Brown, C. T., Brooks, B. & Banfield, J. F. dRep: a tool for fast and accurate genomic comparisons that enables improved genome recovery from metagenomes through de-replication. *The ISME Journal* 11, 2864–2868, doi:10.1038/ismej.2017.126 (2017).
- Aroney, S. T. N. et al. CoverM: read alignment statistics for metagenomics. *Bioinformatics* 41, doi:10.1093/bioinformatics/btaf147 (2025).

### ORF Prediction

- Hyatt, D. et al. Prodigal: prokaryotic gene recognition and translation initiation site identification. *BMC Bioinformatics* 11, 119, doi:10.1186/1471-2105-11-119 (2010).
- Van der Jeugt, F., Dawyndt, P. & Mesuere, B. FragGeneScanRs: faster gene prediction for short reads. *BMC Bioinformatics* 23, doi:10.1186/s12859-022-04736-5 (2022).

### Metalink Custom Tools

- **mclink**: Li et al. (2025). mclink R package. https://github.com/LiuyangLee/mclink

---

## License

Metalink original code is released under the MIT License. Bundled third-party components retain their respective licenses, including GPL-3.0-or-later (ViWrap), MIT (MetaWRAP), and AGPL-3.0-or-later (Binning_refiner). See [LICENSE](LICENSE) and [LICENSES](LICENSES) for details. The complete distribution remains subject to all applicable license obligations.
