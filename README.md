# Metalink

[![PyPI version](https://img.shields.io/pypi/v/metalink.svg)](https://pypi.org/project/metalink/)
[![Total downloads](https://static.pepy.tech/badge/metalink)](https://pepy.tech/project/metalink)
[![PyPI downloads/month](https://img.shields.io/pypi/dm/metalink.svg)](https://pypistats.org/packages/metalink)
[![Original code license](https://img.shields.io/badge/original%20code-MIT-green)](LICENSE)
[![GitHub stars](https://img.shields.io/github/stars/LiuyangLee/Metalink?style=social)](https://github.com/LiuyangLee/Metalink)

> **Metalink**: Joint taxonomic and functional profiling of metagenomes and metatranscriptomes across resolution scales.

📘 **This page is a quick introduction. For installation, configuration, and full usage instructions, see the [Detailed Documentation](README_DETAIL.md).**

Metalink implements an integrated strategy that functionally and taxonomically profiles metagenomic and metatranscriptomic sequencing. The key features include:

1. **LCFH (Last Common Function-based functional Hierarchy)**: Reorganizes ~424 million KO annotations into a seven-level tree-structured functional classification, enabling k-mer-based classifiers (e.g., kraken2) to perform functional assignment with LCA-like resolution.
2. **Unified Taxonomic Framework**: Integrates GTDB (prokaryotes), ICTV (viruses), and NCBI (microeukaryotes) into a single, version-traceable taxonomy, ensuring consistent classification across reads, contigs, and MAGs.
3. **Multi-Level Integration**: Combines MAG, contig, and read-level analyses with overlap-based deduplication, balancing the accuracy of assembly-based methods with the completeness of read-level profiling. Fully integrated modes (e.g. `vmcr`) jointly profile reads, contigs, mMAGs and vMAGs, while per-level modes (`r`, `c`, `m`) allow direct comparison of the same sample across resolution levels.
4. **Joint Taxonomic–Functional Output**: Per-sequence co-annotation directly answers which species contribute to which functions, moving analysis beyond cataloging species and functions toward mechanistic inference of species–function–environment triadic associations.
5. **Comprehensive & Scalable Workflow**: 14 analysis modes (b to vmcr) covering assembly, binning, taxonomy, function, and metabolic pathway completeness. Supports 2nd-generation short reads (single-end / paired-end), 3rd-generation long reads (PacBio / Nanopore), and metatranscriptomes (read and assembly-level profiling). Built on Snakemake with robust dependency tracking, dry-run (`-n`), resume (`--ri`/`--rerun-incomplete`), and cluster execution.


<p align="center">
  <img src="Fig.1.png" alt="Metalink overview" width="70%">
</p>

<p align="center">
  <em>Fig. 1 | Metalink's strategy: reads, contigs, mMAGs and vMAGs assembled/binned from metagenomes (a), jointly annotated with a unified taxonomy and function framework (b), and integrated into multi-level profiles with increasing annotation reliability (c).</em>
</p>

---

## Table of contents

- [Installation & Setup](#installation--setup)
  - [Metalink CLI Installation](#metalink-cli-installation)
    - [PyPI (recommended for quick start)](#option-1-pypi-recommended-for-quick-start)
    - [Manual installation (from source)](#option-2-manual-installation-from-source)
    - [Bioconda installation](#option-3-bioconda-installation)
    - [Verify installation](#verify-installation)
  - [Workflow Environment Setup](#workflow-environment-setup)
    - [Minimal setup (read-only mode)](#minimal-setup-read-only-mode-r)
    - [Full setup (all analysis modes)](#full-setup-all-analysis-modes)
  - [Database setup](#database-setup)
    - [Quick setup](#quick-setup)
- [Quick start](#quick-start)
  - [Prepare input](#prepare-input)
  - [Run analysis](#run-analysis)
  - [Saving run logs](#saving-run-logs)
  - [Minimal database setup (read/contig mode only)](#minimal-database-setup-readcontig-mode-only)
    - [1. Taxonomy-only profiling](#1-taxonomy-only-profiling)
    - [2. Function-only profiling](#2-function-only-profiling)
    - [3. Taxonomy-only binning](#3-taxonomy-only-binning)
    - [4. Function-only binning](#4-function-only-binning)
  - [Reusing a config file](#reusing-a-config-file)
- [Running modes](#running-modes)
  - [Available modes](#available-modes)
  - [Mapping rate as a guide for mode selection](#mapping-rate-as-a-guide-for-mode-selection)
  - [MAG modes and MAG quality summary](#mag-modes-and-mag-quality-summary)
  - [Skip-level modes](#skip-level-modes)
    - [Advanced skip-level use cases](#advanced-skip-level-use-cases)
  - [Paired-end vs single-end vs long-read](#paired-end-vs-single-end-vs-long-read)
  - [Metatranscriptomes](#metatranscriptomes)
  - [Long reads (Nanopore / PacBio)](#long-reads-nanopore--pacbio)
    - [Supported read types](#supported-read-types)
- [Resume an interrupted run](#resume-an-interrupted-run)
- [Documentation](#documentation)
- [Citation](#citation)
- [License](#license)

---

## Installation & Setup

Setting up Metalink involves three steps: installing the Metalink CLI, creating the workflow tool environments, and downloading the databases.

### Metalink CLI Installation

Metalink can be installed via three methods. Choose the one that best fits your workflow.

#### Option 1: PyPI (recommended for quick start)

The fastest way to get the Metalink CLI:

```bash
# 1. Create a Python environment
conda create -n metalink-0.5.0
conda activate metalink-0.5.0
mamba install -c conda-forge -c bioconda python=3.11 snakemake=7.32.4 click rich-click ruamel.yaml graphviz setproctitle

# 2. Install Metalink from PyPI
pip install metalink
```

> [!NOTE]
> PyPI provides only the Metalink CLI and core Python dependencies. The workflow-specific tool environments (e.g., `metalink-main-0.5` with `kraken2`, `mclink`, etc.) must be created separately. See [Workflow Environment Setup](#workflow-environment-setup) below.

#### Option 2: Manual Installation (from source)

For developers or users who want the latest development version.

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
conda create -n metalink-0.5.0
conda activate metalink-0.5.0
mamba install -c conda-forge -c bioconda python=3.11 snakemake=7.32.4 click rich-click ruamel.yaml graphviz setproctitle

# 3. Install Metalink CLI
pip install -e .
```

#### Option 3: Bioconda Installation

```bash
conda create -n metalink-0.5.0
conda activate metalink-0.5.0
mamba install -c bioconda metalink
```

> [!NOTE]
> Bioconda availability is pending approval. Until then, use Option 1 or 2.


#### Verify installation

```bash
conda activate metalink-0.5.0
metalink --help
metalink b --help
```

---

### Workflow Environment Setup

Metalink relies on Snakemake to orchestrate multiple third-party tools. These tools are organized into **separate conda environments** to avoid dependency conflicts. After installing the Metalink CLI (via any method above), you must create the workflow environments before running analyses.

The environment YAML files are bundled inside the installed `metalink` package. Export them once with the built-in `get-envs` command:

```bash
metalink get-envs -o ./metalink_envs
```

#### Minimal setup (read-only mode `r`)

For read-level profiling, only `metalink-main-0.5` is required:

```bash
mamba env create -f ./metalink_envs/metalink-main.yaml
```

This covers the default `r` configuration (`reads_function_classify_method = kraken2`). If you set `reads_function_classify_method = emapper`, the `metalink-annotation-0.3.1` environment is additionally required.

> [!NOTE]
> Conda-foge availability of `r-mclink` is pending approval. Until the package is accepted, install it manually after creating the environment:
> ```bash
> conda activate metalink-main-0.5
> R
> install.packages("mclink")
> ```


#### Full setup (all analysis modes)

For assembly, binning, MAG-level, and virus-level analysis, create all environments:

```bash
# Main environment (required for all modes)
mamba env create -f ./metalink_envs/metalink-main.yaml

# Independent single-/multi-sample binners (install only the binners you select)
for tool in metabat2 maxbin2 concoct metabinner comebin semibin2 vamb metadecoder metacat; do
    mamba env create -f "./metalink_envs/metalink-${tool}.yaml"
done

# bin refinement
## Default Binette + CheckM2 route
mamba env create -f ./metalink_envs/metalink-checkm2.yaml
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

> [!Note]
> Keep the environment **names** exactly as defined in the YAML files (e.g. `metalink-main-0.5`, `metalink-gtdbtk-2.4.1`, ...). These names are referenced by the workflow rules and scripts via the `conda_envs` mapping in the config. If you use custom names, you must manually edit the generated **config.\<mode\>.yaml** file (under `out_dir/config/`) to update each tool's entry under the `conda_envs` section.


### Database setup

#### Quick setup

Download all databases (Metalink-built + third-party):

```bash
# -n for dry run, -p is passed through to Snakemake (--printshellcmds, print shell commands)
metalink download-database -d db_dir -pn
```

Or download only selected databases by listing comma-separated names:

```bash
metalink download-database -d db_dir --databases kraken2_taxonomy,kraken2_function,cat_pack_db
```

The Metalink kraken2 databases come in size variants; default is `kraken2_raw`:

```bash
metalink download-database -d db_dir --databases kraken2_taxonomy --kraken2-taxonomy-db-size kraken2_16GB
```

Available sizes: taxonomy `kraken2_16GB` / `kraken2_64GB` / `kraken2_256GB` / `kraken2_raw`; function `kraken2_16GB` / `kraken2_raw`.

> [!TIP]
> You can download the archives yourself and let Metalink verify and extract them — see [Manual download of Metalink-built databases](README_DETAIL.md#manual-download-of-metalink-built-databases).

Approximate disk and memory requirements of the databases (Metalink-built: v20250930; third-party: versions as shipped by `metalink download-database`):

| Database | Variant | Disk space | kraken2 RAM |
|----------|---------|-----------|-------------|
| kraken2 + bracken taxonomy DB | `kraken2_16GB` | ~35 GB | ~15 GB |
| kraken2 + bracken taxonomy DB | `kraken2_64GB` | ~79 GB | ~60 GB |
| kraken2 + bracken taxonomy DB | `kraken2_256GB` | ~256 GB | ~240 GB |
| kraken2 + bracken taxonomy DB | `kraken2_raw` (default) | ~652 GB | ~640 GB |
| kraken2 function DB (LCFH) | `kraken2_16GB` | ~29 GB | ~15 GB |
| kraken2 function DB (LCFH) | `kraken2_raw` (default) | ~74 GB | ~60 GB |
| CAT_pack DB | — | ~198 GB | — |
| eggNOG-mapper DB | v5.0.2 | ~59 GB | — |
| GTDB-Tk DB | R226 | ~139 GB | — |
| CheckM2 DB | v1.1.0 | ~2.9 GB | — |
| CheckM DB | 2015_01_16 | ~1.4 GB | — |
| CheckV DB | v1.5 | ~6.4 GB | — |
| geNomad DB | v1.9 | ~1.4 GB | — |
| VirSorter2 DB | v2.2.4 | ~12 GB | — |
| VIBRANT DB | v1.2.1 | ~8.0 GB | — |
| iPHoP DB | Jun_2025_pub_rw | ~294 GB | — |

> [!NOTE]
> The reduced kraken2 variants (`kraken2_16GB` / `64GB` / `256GB`) are built with `kraken2-build --max-db-size`, so their coverage is lower than that of the full database (`kraken2_raw`).

---

## Quick start

### Prepare input

Create a TSV file (`sample.tsv`) with the following columns. You can also download and edit the [sample.tsv](sample.tsv) template, which contains five samples and the columns used by different read types, skip levels, and multi-sample binning.

**Paired-end reads**:

| sample | read_1 | read_2 |
|--------|--------|--------|
| sample1 | /path/to/sample1_r1.fastq.gz | /path/to/sample1_r2.fastq.gz |
| sample2 | /path/to/sample2_R1.fastq.gz | /path/to/sample2_R2.fastq.gz |
| sample3 | /path/to/sample3_read1.fq.gz | /path/to/sample3_read2.fq.gz |

**Single-end reads**:

| sample | read_s |
|--------|--------|
| sample1 | /path/to/sample1.fastq.gz |
| sample2 | /path/to/sample2.fastq.gz |

**With pre-computed contigs or MAGs**:

| sample | read_1 | read_2 | contig_file | mMAG_dir |
|--------|--------|--------|-------------|----------|
| sample1 | /path/to/sample1_r1.fastq.gz | /path/to/sample1_r2.fastq.gz | /path/to/sample1.contigs.fa | /path/to/sample1_mags_dir/ |
| sample2 | /path/to/sample2_r1.fastq.gz | /path/to/sample2_r2.fastq.gz | /path/to/sample2.contigs.fa | /path/to/sample2_mags_dir/ |

> [!IMPORTANT]
>- Supports `.fastq.gz` and `.fq.gz` extensions.
>- The input TSV is validated when the workflow starts: it must be tab-separated, contain a `sample` column plus the columns required by your read type and skip-level (`read_1`/`read_2` for paired, `read_s` for single-end/long reads, `contig_file` for skip-level 2 or 3, `mMAG_dir` for skip-level 3), and required columns must not be empty.
>- All FASTA files (contigs, MAGs) must **not** contain `---` in headers (used as internal delimiter).
>- MAG directories should contain `.fa` files.
>- For skip-level 3, contig IDs in MAG files must match the original contigs file, except for custom `pmr` mMAG collections; those only require unique contig IDs within each `mMAG_dir` and do not need to match the sample's contigs.

#### Optional: combined single-, multi-, and contig-concatenated binning

If you want multi-sample binning, add a `binning_group` column to define which samples supply coverage profiles to one another (cross-mapping samples within a group).

| sample | read_1 | read_2 | contig_file | binning_group |
|--------|--------|--------|-------------|---------------|
| sample1 | /path/to/sample1_r1.fastq.gz | /path/to/sample1_r2.fastq.gz | /path/to/sample1.contigs.fa | group_a |
| sample2 | /path/to/sample2_r1.fastq.gz | /path/to/sample2_r2.fastq.gz | /path/to/sample2.contigs.fa | group_a |
| sample3 | /path/to/sample3_r1.fastq.gz | /path/to/sample3_r2.fastq.gz | /path/to/sample3.contigs.fa | group_a |
| sample4 | /path/to/sample4_r1.fastq.gz | /path/to/sample4_r2.fastq.gz | /path/to/sample4.contigs.fa | group_a |
| sample5 | /path/to/sample5_r1.fastq.gz | /path/to/sample5_r2.fastq.gz | /path/to/sample5.contigs.fa | group_a |

`--binning-tools` accepts any comma-separated combination of these binning configuration IDs:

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

```bash
# Six multi-sample binning configurations with aemb (Binette accepts any number)
metalink b -i sample.tsv -d db_dir -w out_dir -j 4 \
    --binning-depth-source aemb  \
    --binning-tools m-metabat2,m-maxbin2,m-concoct,m-metabinner,m-semibin2,m-vamb \
    --bin-refinement-method binette

# Any three binning configurations (MetaWRAP accepts at most three)
metalink b -i sample.tsv -d db_dir -w out_dir -j 4 \
    --binning-depth-source bam  \
    --binning-tools s-comebin,m-metacat,c-vamb \
    --bin-refinement-method metawrap \
    --bin-quality-method checkm2
```

#### Optional: BAM-free `pmr` quantification

`pmr` uses `--pmr-depth-source aemb` by default. It produces contig mean depths and length-weighted MAG mean depths without generating `pmr` BAMs.

```bash
metalink pmr --mags m -i sample.tsv -d db_dir -w out_dir -j 4 \
    --pmr-depth-source aemb --pmr-aemb-extra-args "-R 6" --run-project
```

### Run analysis

**Option 1: Dry run (preview execution plan, highly recommended)**

```bash
metalink r -i sample.tsv -d db_dir -w out_dir --verbose -p -n
```

**Option 2: Run locally with 40 threads**

```bash
metalink r -i sample.tsv -d db_dir -w out_dir --verbose -p -j 40 --ri -k
```
Snakemake flags: `--ri`/`--rerun-incomplete` (re-run incomplete jobs), `-k`/`--keep-going` (continue execution if one job fails).

**Option 3: Run with specified parameters**

```bash
metalink r -i sample.tsv -d db_dir -w out_dir --reads-taxonomy-kraken2-confidence 0.05 -p -j 40
```

> [!NOTE]
> Default values differ by mode (`--reads-taxonomy-kraken2-confidence`: 0.6; `--contigs-taxonomy-kraken2-confidence` and `--*cr-taxonomy-kraken2-confidence` thresholds: 0.7; function thresholds: 0.00–0.05) and apply to the full database (`kraken2_raw`); with a reduced kraken2 database (e.g. `kraken2_16GB`), generated configs default all kraken2 confidence thresholds to 0. For higher-complexity samples (or simplified database), a lower threshold is usually recommended to retain sensitivity. See [FAQ: How do I choose the kraken2 confidence thresholds for taxonomic and functional classification?](README_DETAIL.md#q-how-do-i-choose-the-kraken2-confidence-thresholds-for-taxonomic-and-functional-classification) and Wright et al. (2023) for detailed guidance.

**Option 4: Run with project-level analysis**

```bash
metalink r -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40
```

| | Without `--run-project` | With `--run-project` |
|---|---|---|
| **Scope** | Sample-level analysis only | **Both** sample-level **and** project-level analysis |
| **What it does** | Processes each sample independently through the full pipeline | **Automatically runs all sample-level steps first**, then executes project-level rules that aggregate results across all samples |
| **Extra outputs** | Per-sample results only | Additional merged tables, cross-sample statistics, project-wide dereplication (e.g., dRep), and comparative visualizations |
| **When to use** | Only need individual sample reports | Full project analysis requiring cross-sample comparison and summary |

### Saving run logs

For any Metalink command, append `> LOG_FILE 2>&1` to save the CLI and Snakemake terminal output as the main run log:

```bash
mkdir -p out_dir/logs
log_file="out_dir/logs/metalink.r.$(date +%Y%m%d_%H%M%S).log"
metalink r -i sample.tsv -d db_dir -w out_dir \
  --verbose -p -j 40 --ri -k \
  > "$log_file" 2>&1
```

Rule-specific tool logs are written separately under `out_dir/logs/`. See [Log Inspection](README_DETAIL.md#4-log-inspection) for how to inspect the main run log and locate failed-rule logs.

### Minimal database setup (read/contig mode only)

If you only need read- or contig-level profiling, you can run Metalink with a subset of the databases by limiting the mode endpoint. The `--target-stage` parameter controls which stages are executed: `"taxonomy"`, `"function"`, `"taxonomy_and_function"`, or `"all"`. When you choose `"taxonomy"` or `"function"`, only the corresponding kraken2 database and lineage file need to be present.

#### 1. Taxonomy-only profiling

Required kraken2-format databases:
- `kraken2_taxonomy_db/v20250930/kraken2_raw/` → set as `Directory.database.kraken2_taxonomy_db`

Example command:

```bash
metalink r -i sample.tsv -d db_dir -w out_dir -j 40 --target-stage taxonomy --run-project
metalink c -i sample.tsv -d db_dir -w out_dir -j 40 --target-stage taxonomy --run-project
```

With this setup, Metalink will run kraken2 taxonomy classification, then stop before the function-classification and joint-analysis steps.

#### 2. Function-only profiling

Required Metalink-built databases:
- `kraken2_function_db/v20250930/kraken2_raw/` → set as `Directory.database.kraken2_function_db`

Example command:

```bash
metalink r -i sample.tsv -d db_dir -w out_dir -j 40 --target-stage function --run-project
metalink c -i sample.tsv -d db_dir -w out_dir -j 40 --target-stage function --run-project
```

With this setup, Metalink will run gene prediction and kraken2 function classification (LCFH), then stop before the taxonomy classification and joint-analysis steps.

> [!IMPORTANT]
>- The third-party databases (GTDB-Tk, CheckM2, eggNOG, virus tools, etc.) are **not** required for read- or contig-only taxonomy or function profiling when the endpoint is set as shown above.

#### 3. Taxonomy-only binning

If you only want to annotate your own sequences with Metalink taxonomy database (unified GTDB + ICTV + NCBI) and do **not** need the abundance profile at all, you can skip the Metalink workflow and call kraken2 directly:

```bash
kraken2 --threads 40 \
    --db db_dir/kraken2_taxonomy_db/v20250930/kraken2_raw/ \
    --use-names \
    --confidence 0.7 \
    --report tax.report.tsv \
    contigs.fna > tax.annotations.tsv
```

`tax.report.tsv` is the summary report and `tax.annotations.tsv` the per-sequence classification (column 2 = sequence ID, column 3 = assigned taxon name with its taxid). The taxid ↔ taxonomy mapping is stored in `db_dir/kraken2_taxonomy_db/v20250930/kraken2_raw/taxonomy/taxid_tax_lineage.tsv.gz`.

#### 4. Function-only binning

If you only want to annotate your own sequences with Metalink LCFH database and do **not** need the abundance profile at all, you can skip the Metalink workflow and call kraken2 directly, e.g. on ORF nucleotide sequences predicted with Pyrodigal:

```bash
pyrodigal -i contigs.fna -d genes.ffn -a genes.faa -p meta

kraken2 --threads 40 \
    --db db_dir/kraken2_function_db/v20250930/kraken2_raw/ \
    --use-names \
    --confidence 0.05 \
    --report fun.report.tsv \
    genes.ffn > fun.annotations.tsv
```

`fun.report.tsv` is the summary report and `fun.annotations.tsv` the per-sequence classification (column 2 = sequence ID, column 3 = assigned KO with its funid in the LCFH hierarchy, although kraken2 labels it as taxid). The funid ↔ KO mapping is stored in `db_dir/kraken2_function_db/v20250930/kraken2_raw/taxonomy/taxid_fun_lineage.tsv.gz`.

---

### Reusing a config file

Metalink supports generating and reusing configuration files to ensure reproducibility and allow parameter tuning without retyping all CLI options.

**Step 1: Generate config only (without running)**

```bash
metalink c -i sample.tsv -d db_dir -w out_dir --generate-config
```
This will generate a config file: out_dir/config/config.c.yaml

**Step 2: Re-execute from the generated config (supports manual editing)**

Copy and (optionally) edit the config, then re-execute from it:
```bash
cp out_dir/config/config.c.yaml out_dir/config/config.c.manually.yaml
metalink c -c out_dir/config/config.c.manually.yaml -p -n
```


**Step 3: Re-execute from the generated config (supports overriding via command line)**
You can also override individual tool parameters without editing the config:

```bash
metalink c -c out_dir/config/config.c.yaml -p -n --contigs-depth-min-contig-length 1000
```

In this case Metalink creates a temporary config.c.runtime.*.yaml with the merged values and passes it to Snakemake.

---

## Running modes

### Available modes

<p align="center">
  <img src="Fig.2.png" alt="Metalink mode relationships" width="80%">
</p>

<p align="center">
  <em>Fig. 2 | Relationship between Metalink modes: the base (<code>b</code>) and virus (<code>v</code>) chains feed all higher-level modes. Binning prefixes <code>s-</code>, <code>m-</code>, and <code>c-</code> denote single-sample, multi-sample, and contig-concatenated multi-sample binning, respectively. See <a href="README_DETAIL.md#binning-and-bin-refinement">Binning and bin refinement</a> for the available configuration IDs and depth sources.</em>
</p>

| Mode | Levels Included | Description |
|------|-------------|-----------------|
| `b` | base | trim, assembly, binning, mMAG quality control (optional CheckM2 or CheckM + CheckM2) |
| `r` | reads | reads taxonomy and function annotations |
| `c` | contigs | contigs taxonomy and function annotations |
| `cr` | contigs + unmapped reads | c + r integration |
| `m` | mMAGs | mMAGs quality, taxonomy, function, drep |
| `mc` | mMAGs + contigs | m + c integration |
| `mcr` | mMAGs + contigs + unmapped reads | m + c + r integration |
| `pmr` | MAGs + reads | project-level MAGs + read analysis; `--mags m\|v\|vm` selects the MAG source (mMAGs / vMAGs / mMAGs+vMAGs combined into one reference with a single mapping pass) |
| `v` | vMAGs | viral identification, clustering, host prediction |
| `vc` | vMAGs + contigs | v + c integration |
| `vcr` | vMAGs + contigs + unmapped reads | v + c + r integration |
| `vm` | vMAGs + mMAGs |  v + m integration |
| `vmc` | vMAGs + mMAGs + contigs | vm + c integration |
| `vmcr` | vMAGs + mMAGs + contigs + unmapped reads | v + m + c + r integration |

<p align="center">
  <img src="Fig.3.png" alt="Integrated vmcr workflow" width="90%">
</p>

<p align="center">
  <em>Fig. 3 | The fully integrated vmcr workflow: reads, contigs, mMAGs and vMAGs are annotated for taxonomy and function, and linked into unified per-sample species and gene pools.</em>
</p>

**Visualize the available modes with DAG graphs:**

You can visualize the two execution plans directly by generating rule graphs:

```bash
# r sample-level only DAG
metalink r -i sample.tsv -w out_dir --rulegraph | dot -Tpdf > Metalink.r.sample.dag.pdf

# vmcr sample-level + project-level DAG
metalink vmcr -i sample.tsv -w out_dir --run-project --rulegraph | dot -Tpdf > Metalink.vmcr.project.dag.pdf
```

<p align="center">
  <img src="Fig.4.png" alt="r mode rule graph" width="75%">
</p>

<p align="center">
  <em>Fig. 4 | Rule graph of the <code>r</code> mode, generated directly with <code>metalink r -i sample.tsv -w out_dir --rulegraph | dot -Tpdf &gt; Metalink.r.sample.dag.pdf</code>: each node is a Snakemake rule and each edge is a file dependency between rules.</em>
</p>

### Mapping rate as a guide for mode selection

If you are not yet familiar with your data, the mapping-rate summary offers a suggested reference for choosing a mode.

BAM-backed runs produce a project-level mapping summary (one row per sample) plus a summary figure:

- `b` mode: `results/b-project/04_bam_summary/{project}.bam_mapping_summary.tsv` / `.pdf`
- `pmr --mags m` / `v` / `vm` with `--pmr-depth-source bam`: `results/pmr_{m,v,vm}-project/04_bam_summary/{project}.bam_mapping_summary.tsv` / `.pdf`

Guidance from the `mapping_rate` column:

- **≥ 95%**: most reads are assembled — contig-based modes (`c`, `mc`, `vc`) can give an accurate community profile.
- **< 80%, especially < 50%**: many reads never assembled — use read-inclusive integrated modes (`cr`, `vcr`,`mcr`, `vmcr`) so the unassembled fraction is still profiled.

<p align="center">
  <img src="Fig.5.png" alt="Mapping rate summary" width="80%">
</p>

<p align="center">
  <em>Fig. 5 | Example from a real case (assembly of 1,444 real metagenomes): per-sample mapping rates sorted with 50%/80%/95% guideline lines (left), and the number of samples in each mapping-rate bin (right).</em>
</p>

### MAG modes and MAG quality summary

MAG-bearing modes (`m`, `mc`, `mcr`, `vm`, `vmc`, `vmcr`, and `pmr --mags m`|`vm`) bin contigs into MAGs, quality-control them in the base (`b`) chain, and dereplicate with dRep. For a quick look at binning quality, the base chain already produces a project-level MAG quality summary: `results/b-project/08_MAG_quality_summary/{project}.MAG_quality_summary.tsv` / `.pdf`

<p align="center">
  <img src="Fig.6.png" alt="MAG quality distribution" width="70%">
</p>

<p align="center">
  <em>Fig. 6 | Example from a real case (binning of 1,444 real metagenomes): completeness vs. contamination of all binned MAGs with QS > 50, colored by MIMAG tier (High ≥90%/≤5%, Medium ≥50%/≤10%, Partial otherwise), with marginal histograms.</em>
</p>

### Skip-level modes

Use `--skip-level` (0–3) to skip upstream steps if you already have pre-computed results:

| Skip-level | Skips | Required Inputs | Use Case |
|------------|-------|-----------------|----------|
| `0` (default) | Nothing | Raw FASTQ.GZ | Start from raw reads |
| `1` | Trimming | Clean FASTQ.GZ | Pre-trimmed reads available |
| `2` | Trimming + Assembly | Clean FASTQ.GZ + Contigs | Pre-assembled contigs available |
| `3` | Trimming + Assembly + Binning | Clean FASTQ.GZ + Contigs + mMAGs | Pre-binned mMAGs available |

Here, **clean reads** refers to reads that you consider already trimmed; at `--skip-level 1` or higher, Metalink uses the supplied FASTQ files directly and does not run `fastp` or `fastplong`.

#### Advanced skip-level use cases

Metalink's built-in assembler (MEGAHIT, SPAdes, and metaFlye) and binner combinations (MetaBAT2, MaxBin2, CONCOCT, MetaBinner, COMEBin, SemiBin2, VAMB, MetaDecoder, and MetaCAT) cover the most common scenarios. For workflows that require tools or parameters not directly exposed by Metalink, use `--skip-level` to input externally generated results and continue with Metalink's downstream taxonomy, function, and integration analyses.

| Use case | Skip-level | What you provide | Metalink mode | What Metalink does |
|----------|-----------|------------------|---------------|-------------------|
| **Hybrid assembly** (2nd-gen + 3rd-gen mixed) | `2` | Pre-assembled contigs (from external hybrid assembler) + clean reads (paired or long reads) | Any (`c`, `m`, `mc`, `mcr`, etc.) | Skips trimming and assembly; runs mapping, binning, annotation, and MAGs/contigs/reads taxonomy/function annotation and project-level aggregation |
| **Long-read binning** | `3` | Pre-binned MAGs (from external binner) + contigs (from external assembler) + clean reads | Any (`m`, `mc`, `mcr`, etc.) | Skips trimming, assembly, and binning; runs MAGs/contigs/reads taxonomy/function annotation and project-level aggregation |
| **Metatranscriptome read mapping to MAGs** | `3` | Pre-binned mMAGs (from external binner) + metatranscriptome reads | `pmr` | Skips trimming, assembly, and binning; maps reads to provided mMAGs and performs project-level MAG + read analysis |
| **External/custom mMAG collections across samples** | `3` | Reads + contigs + custom mMAG directory (shared or per-sample) | `pmr --mags m`/`vm` | Analyzes a user-supplied mMAG collection across all samples (see below) |

**Custom mMAG collections in `pmr` (`--mags m`/`vm`)**: `mMAG_dir` accepts mMAGs from **any source** — e.g. a reference genome collection or a mixed mMAG set shared by all samples — enabling cross-sample analysis of a custom genome collection. Unlike the other modes, `pmr` does not require mMAG contig IDs to match the sample's contigs, but contig IDs must be unique across all genomes within each `mMAG_dir`. vMAGs cannot be supplied externally. See [Custom mMAG collections in pmr](README_DETAIL.md#advanced-skip-level-use-cases) for details.

> [!TIP]
>- For hybrid assembly, generate contigs with your preferred tool, then supply them in the TSV's `contig_file` column and run with `--skip-level 2`.
>- For metatranscriptomes, rRNA should be removed.
>- For `--skip-level 3`, place each sample's MAG directory (with existing MAGs) in the `mMAG_dir` column of the TSV. (Exception: in `pmr` `--mags m`/`vm` this may instead be a custom mMAG collection from any source — see the paragraph above.)
>- For `v`/`vc`/`vcr` and `pmr --mags v`, skip-level `3` is equivalent to skip-level `2` (these modes do not use mMAGs, so the `mMAG_dir` column is not required).


**Examples**:

```bash
# Skip-level 0: Start from raw reads (default)
metalink mcr -i sample.tsv -d db_dir -w out_dir -j 4

# Skip-level 1: Start from clean reads (skip fastp / fastplong trimming)
metalink mcr -i sample.tsv -d db_dir -w out_dir --skip-level 1 -j 4

# Skip-level 2: Start from contigs + clean reads (skip MEGAHIT assembly)
metalink mcr -i sample.tsv -d db_dir -w out_dir --skip-level 2 -j 4

# Skip-level 3: Start from MAGs + contigs + clean reads (skip binning)
metalink mcr -i sample.tsv -d db_dir -w out_dir --skip-level 3 -j 4
```

### Paired-end vs single-end vs long-read

Metalink uses `--read-type` to select between paired-end, single-end, and long-read rule sets. The choice of `--read-type` determines the trimming tools and assembly softwares.

| `--read-type` | Trimming | Assembly (default) | Use case |
|---------------|----------|-------------------|----------|
| `paired` (default) | `fastp` | `megahit` (`spades` optional, with `--meta` for metaSPAdes) | Illumina paired-end |
| `single` | `fastp` | `megahit` | Illumina single-end |
| `paired-rna` | `fastp` | `spades` (`"--rna"` for rnaSPAdes) | Paired-end RNA short reads |
| `single-rna` | `fastp` | `spades` (`"--rna"` for rnaSPAdes) | Single-end RNA short reads |
| `pacbio-raw` | `fastplong` | `metaflye` | PacBio CLR raw |
| `pacbio-corr` | `fastplong` | `metaflye` | PacBio corrected CLR |
| `pacbio-hifi` | `fastplong` | `metaflye` | PacBio HiFi |
| `nano-raw` | `fastplong` | `metaflye` | ONT raw |
| `nano-corr` | `fastplong` | `metaflye` | ONT corrected |
| `nano-hq` | `fastplong` | `metaflye` | ONT high-quality |

**Paired-end short reads** (default, `--read-type paired`):

```bash
metalink c -i sample.tsv -d db_dir -w out_dir --read-type paired -j 4
```

**Single-end short reads** (`--read-type single`):

```bash
metalink c -i sample.tsv -d db_dir -w out_dir --read-type single -j 4
```

**Long reads** (`--read-type pacbio-hifi`, `nano-hq`, etc.):

```bash
metalink c -i sample.tsv -d db_dir -w out_dir --read-type pacbio-hifi -j 4
```

### Metatranscriptomes

Metalink supports metatranscriptomic analysis via the `c`, `cr`, `r`, `v`, `vc`, and `vcr` modes. **rRNA and other non-coding RNA sequences must be removed prior to input** (e.g., with [RiboDetector](https://github.com/hzi-bifo/RiboDetector)).

```bash
# Paired-end metatranscriptome (provide rRNA-depleted reads)
metalink r -i mt_samples_rrnaremoved.tsv -d db_dir -w out_dir --skip-level 1 --read-type paired-rna -j 4

# Single-end metatranscriptome (provide rRNA-depleted reads)
metalink r -i mt_samples_rrnaremoved.tsv -d db_dir -w out_dir --skip-level 1 --read-type single-rna -j 4
```

> [!IMPORTANT]
> Metalink does not include a metatranscriptome binner. For MAG-level analysis, you can run `metalink pmr --skip-level 3` with pre-binned MAGs (e.g., metagenomic bins with metatranscriptomic reads).
>
> When analyzing metatranscriptomes with a virus mode, the `vs_vb`/`genomad_vs_vb` virus identification method runs VirSorter2 with the `--include-groups dsDNAphage,NCLDV,RNA,ssDNA,lavidaviridae` parameter.

### Long reads (Nanopore / PacBio)

#### Supported read types

| `--read-type` | Platform | Description |
|---------------|----------|-------------|
| `pacbio-raw` | PacBio | Raw continuous long reads (CLR) |
| `pacbio-corr` | PacBio | Corrected CLR reads |
| `pacbio-hifi` | PacBio | High-fidelity reads |
| `nano-raw` | Oxford Nanopore | Raw basecalled reads |
| `nano-corr` | Oxford Nanopore | Corrected reads |
| `nano-hq` | Oxford Nanopore | High-quality (Q20+) reads |

For assembly-based modes, Metalink automatically selects the appropriate tools based on `--read-type`:

- **Trimming**: `fastplong` is used for all long-read types.
- **Assembly**: `metaFlye` is automatically selected.

```bash
# PacBio HiFi assembly + contig analysis
metalink c -i pacbio_sample.tsv -d db_dir -w out_dir --read-type pacbio-hifi -j 4 --run-project
```

> [!IMPORTANT]
> Each long-read `read-type` maps to the corresponding Flye mode:
>  - `pacbio-raw` → `--pacbio-raw`
>  - `pacbio-corr` → `--pacbio-corr`
>  - `pacbio-hifi` → `--pacbio-hifi`
>  - `nano-raw` → `--nano-raw`
>  - `nano-corr` → `--nano-corr`
>  - `nano-hq` → `--nano-hq`

---


## Resume an interrupted run

Because Metalink workflow is built based on Snakemake, interrupted runs can be safely resumed without losing progress:

```bash
# Re-run the same command; Snakemake will skip completed steps
metalink r -i sample.tsv -d db_dir -w out_dir -j 20

# Force re-run incomplete jobs only
metalink r -i sample.tsv -d db_dir -w out_dir -j 20 --ri
```

Snakemake tracks completion via output file timestamps. If a job was interrupted, simply re-run the same command and Snakemake will detect and re-execute only the affected rules.

> [!WARNING]
> **Unlock before resuming an interrupted run**: If a previous run was killed abruptly (e.g., `Ctrl+C`, cluster preemption, or system crash), Snakemake may leave a lock file in `.snakemake/locks/`, causing subsequent runs to fail with an error such as `Error: Directory cannot be locked`. In this case, unlock the directory before resuming:
>
> ```bash
> metalink r -i sample.tsv -d db_dir -w out_dir --unlock
> ```
>
> After unlocking, re-run your original command normally. This is a Snakemake-specific operation and is often required when resuming workflows on shared file systems or HPC clusters.

---

## Documentation

| Resource | Link |
|----------|------|
| **Full Documentation** | [README_DETAIL.md](README_DETAIL.md) |
| **Snakemake Docs** | [https://snakemake.readthedocs.io](https://snakemake.readthedocs.io) |

---

## Citation

If you use Metalink in your research, please cite:

> Li et al. (2026). Metalink: Joint taxonomic and functional profiling of metagenomes and metatranscriptomes across resolution scales. *bioRxiv*. https://doi.org/10.64898/2026.10.13.759005

Additionally, see [README_DETAIL.md](README_DETAIL.md) for the complete list of software references, and please cite these tools used in your analysis.

## License

Metalink original code is released under the MIT License. Bundled third-party components retain their respective licenses, including GPL-3.0-or-later (ViWrap), MIT (MetaWRAP), and AGPL-3.0-or-later (Binning_refiner). See [LICENSE](LICENSE) and [LICENSES](LICENSES) for details. The complete distribution remains subject to all applicable license obligations.
