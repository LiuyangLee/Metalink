# Metalink

[![PyPI version](https://img.shields.io/pypi/v/metalink.svg)](https://pypi.org/project/metalink/)
[![Total downloads](https://static.pepy.tech/badge/metalink)](https://pepy.tech/project/metalink)
[![PyPI downloads/month](https://img.shields.io/pypi/dm/metalink.svg)](https://pypistats.org/packages/metalink)
[![Original code license](https://img.shields.io/badge/original%20code-MIT-green)](LICENSE)
[![GitHub stars](https://img.shields.io/github/stars/LiuyangLee/Metalink?style=social)](https://github.com/LiuyangLee/Metalink)

> **Metalink**: Joint taxonomic and functional profiling of metagenomes and metatranscriptomes across resolution scales.

📘 **This page is a quick introduction. For installation, configuration, and full usage instructions, see the [Detailed Documentation](README_DETAIL.md).**

Metalink combines joint taxonomic–functional analysis with an integrated, scalable workflow for metagenomic and metatranscriptomic sequencing.

**Innovative functional and taxonomic frameworks**

1. **LCFH (Last Common Function-based functional Hierarchy)**: Reorganizes ~424 million KO annotations into a seven-level tree-structured functional classification, enabling k-mer-based classifiers to perform fast functional assignment with LCA-like resolution.
2. **Unified Taxonomic Framework**: Integrates GTDB (prokaryotes), ICTV (viruses), and NCBI (microeukaryotes) into a single, version-traceable taxonomy, ensuring consistent classification across reads, contigs, and MAGs.


**Multi-level and taxonomic–functional integration**

1. **Multi-Level Integration**: Combines MAG, contig, and read-level analyses with overlap-based deduplication, balancing the accuracy of assembly-based methods with the completeness of read-level profiling.
2. **Joint Taxonomic–Functional Output**: Per-sequence co-annotation directly answers which species contribute to which functions, moving analysis beyond cataloging species and functions toward mechanistic inference of species–function–environment triadic associations.

<p align="center">
  <img src="Fig.1.png" alt="Metalink overview" width="70%">
</p>

<p align="center">
  <em>Fig. 1 | Metalink's strategy: reads, contigs, mMAGs and vMAGs assembled/binned from metagenomes (a), jointly annotated with a unified taxonomy and function framework (b), and integrated into multi-level profiles with increasing annotation reliability (c).</em>
</p>


**Reproducible, traceable, and efficient workflow**

1. **Comprehensive & Scalable Workflow**: Fourteen analysis modes (b to vmcr) cover assembly, binning, taxonomy, functional profiling, and metabolic pathway completeness, with support for short reads (single-end / paired-end), long reads (PacBio / Nanopore), and metatranscriptomes. Built on Snakemake, the workflow supports robust dependency tracking, dry-run previews (`-n`), resuming incomplete runs (`--ri`/`--rerun-incomplete`), and execution on HPC clusters (e.g., Slurm).
2. **Optimized Binning & MAG Refinement**: Nine binners support single-sample binning, multi-sample cross-mapping binning, and contig-concatenated binning. Multi-sample binning uses fast strobealign `aemb` quantification without generating BAM files. Binette consolidates and dereplicates bins from any number of binning configurations into a higher-quality, non-redundant MAG set, while GUNC removes chimeric bins to reduce contamination.

<p align="center">
  <img src="Fig.2.png" alt="Metalink mode relationships" width="80%">
</p>

<p align="center">
  <em>Fig. 2 | Relationship between Metalink modes: the base (<code>b</code>) and virus (<code>v</code>) chains feed all higher-level modes. Binning prefixes <code>s-</code>, <code>m-</code>, and <code>c-</code> denote single-sample, multi-sample, and contig-concatenated multi-sample binning, respectively. </em>
</p>

---

## Installation & Setup

Setting up Metalink involves three steps: installing the Metalink CLI, creating the workflow tool environments, and downloading the databases.

### Metalink CLI Installation

The fastest way to get the Metalink CLI:

```bash
# 1. Create a Python environment
conda create -n metalink-0.5.5
conda activate metalink-0.5.5
mamba install -c conda-forge -c bioconda python=3.11 snakemake=7.32.4 click rich-click ruamel.yaml graphviz setproctitle

# 2. Install Metalink from PyPI
pip install metalink
```


### Workflow Environment Setup

Create the main environment and the environments required by your analysis modes:

```bash
# Main environment and default routes
metalink get-envs -o ./metalink_envs
for env in metalink-main metalink-checkm2 metalink-gunc metalink-gtdbtk metalink-annotation metalink-genomad metalink-vclust metalink-vibrant metalink-virsorter metalink-vrhyme metalink-iphop; do
    mamba env create -f ./metalink_envs/${env}.yaml
done
```

### Database setup

Download the required databases:

```bash
metalink download-database -d db_dir
```

---

## Quick start

### Prepare input

Create an input sample sheet (`sample.tsv`) in TSV (tab-separated values) format with sample names and read paths. You can also download and edit the [sample.tsv](sample.tsv) template, which contains five samples and the columns used by different read types, skip levels, and multi-sample binning.

| sample | read_1 | read_2 |
|--------|--------|--------|
| sample1 | /path/to/sample1_r1.fastq.gz | /path/to/sample1_r2.fastq.gz |
| sample2 | /path/to/sample2_R1.fastq.gz | /path/to/sample2_R2.fastq.gz |
| sample3 | /path/to/sample3_read1.fq.gz | /path/to/sample3_read2.fq.gz |

### Examples for generating the rule graph (e.g., `r` and `b`)

These commands generate PDF diagrams of the rules and dependencies for each selected mode.

```bash
# Generate the rule graph. Each node is a Snakemake rule and each edge shows a dependency between rules.
metalink r -i sample.tsv -w out_dir --rulegraph | dot -Tpdf > Metalink.r.sample.dag.pdf
metalink b -i sample.tsv -w out_dir --rulegraph | dot -Tpdf > Metalink.b.sample.dag.pdf
```

### Examples for single-level analysis (e.g., `r` and `c`)

```bash
# Dry run (preview execution plan)
metalink r -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40 -n

# r mode with target stage control (taxonomy only, function only, or both)
metalink r -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40 --reads-taxonomy-kraken2-confidence 0.05 --target-stage taxonomy               # Taxonomy only
metalink r -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40 --target-stage function                                                        # Function only
metalink r -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40 --reads-taxonomy-kraken2-confidence 0.05 --target-stage taxonomy_and_function  # Taxonomy and function (not merge)
metalink r -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40 --reads-taxonomy-kraken2-confidence 0.05 --target-stage all                    # Taxonomy and function (merge)

# c mode with target stage control (taxonomy only, function only, or both)
metalink c -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40 --contigs-taxonomy-kraken2-confidence 0.05 --target-stage taxonomy               # Taxonomy only
metalink c -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40 --target-stage function                                                          # Function only
metalink c -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40 --contigs-taxonomy-kraken2-confidence 0.05 --target-stage taxonomy_and_function  # Taxonomy and function (not merge)
metalink c -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40 --contigs-taxonomy-kraken2-confidence 0.05 --target-stage all                    # Taxonomy and function (merge)
```

### Examples for integrated analysis (e.g., `mcr` and `vmcr`)

```bash
# reads + contigs + mMAGs
metalink mcr  -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40
# reads + contigs + mMAGs + vMAGs
metalink vmcr -i sample.tsv -d db_dir -w out_dir --run-project -p -j 40
```

<p align="center">
  <img src="Fig.3.png" alt="Integrated vmcr workflow" width="90%">
</p>

<p align="center">
  <em>Fig. 3 | The fully integrated vmcr workflow: reads, contigs, mMAGs and vMAGs are annotated for taxonomy and function, and linked into unified per-sample species and gene pools.</em>
</p>

### Binning configurations

Metalink provides a one-command, automated, and reproducible workflow for mMAG analysis. mMAG-related modes (`m`, `mc`, `mcr`, `vm`, `vmc`, `vmcr`, and `pmr --mags m`/`vm`) integrate binning, CheckM2/CheckM quality assessment, GUNC chimerism detection (enabled by default), and dRep dereplication.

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
metalink b -i sample.tsv -d db_dir -w out_dir --run-project -j 4 \
    --binning-depth-source aemb  \
    --binning-tools m-metabat2,m-maxbin2,m-concoct,m-metabinner,m-semibin2,m-vamb \
    --bin-refinement-method binette

# Any three binning configurations (MetaWRAP accepts at most three)
metalink b -i sample.tsv -d db_dir -w out_dir --run-project -j 4 \
    --binning-depth-source bam  \
    --binning-tools s-comebin,m-metacat,c-vamb \
    --bin-refinement-method metawrap \
    --bin-quality-method checkm2

# Project-level MAGs + cross-sample read mapping (`pmr`)
metalink pmr \
    --mags m \
    --binning-depth-source aemb \
    --binning-tools m-metabat2,m-maxbin2,m-concoct,m-metabinner,m-semibin2,m-vamb \
    -i sample.tsv -d db_dir -w out_dir --run-project \
    --verbose -p -j 40 --ri -k \
    > Metalink_pmr.log 2>&1
```

<p align="center">
  <img src="Fig.4.png" alt="MAG quality distribution" width="60%">
</p>

<p align="center">
  <em>Fig. 4 | Example from a real case (binning of 1,444 real metagenomes): completeness vs. contamination of all binned MAGs with QS > 50, colored by MIMAG tier (High ≥90%/≤5%, Medium ≥50%/≤10%).</em>
</p>

---


### Mapping rate as a guide for mode selection
- **≥ 95%**: most reads are assembled — contig-based modes (`c`, `mc`, `vc`) are usually sufficient.
- **50–95%**: many reads are unassembled — read-inclusive modes (`r`, `cr`, `mcr`, `vcr`, `vmcr`) are recommended.
- **< 50%**: most reads are unassembled — read-inclusive modes (`r`, `cr`, `mcr`, `vcr`, `vmcr`) are strongly recommended.

<p align="center">
  <img src="Fig.5.png" alt="per-sample mapping rates" width="80%">
</p>

<p align="center">
  <em>Fig. 5 | Example from a real case (assembly of 1,444 real metagenomes): per-sample mapping rates sorted with 50%/80%/95% guideline lines (left), and the number of samples in each mapping-rate bin (right). </em>
</p>

> [!NOTE]
> After running `metalink b -i sample.tsv --run-project`, this figure is saved as `b-project/04_bam_summary/{project}.bam_mapping_summary.pdf`, with per-sample rates in the matching `.tsv` file.
> For `metalink pmr --mags m --pmr-depth-source bam -i sample.tsv --run-project`, the corresponding file is `pmr_m-project/04_bam_summary/{project}.bam_mapping_summary.pdf`.


---

## Documentation

Detailed documentation is available in [Detailed Documentation](README_DETAIL.md) ([Table of Contents](README_DETAIL.md#table-of-contents)), including:
- [Installation & Setup](README_DETAIL.md#installation--setup): full installation options and the workflow environment list
- [Database Setup](README_DETAIL.md#database-setup): [database versions](README_DETAIL.md#which-databases-do-i-need) and [custom paths](README_DETAIL.md#custom-paths)
- [Input File Formats](README_DETAIL.md#input-file-formats) and [Read Type](README_DETAIL.md#read-type): sample sheet formats, read types, and input columns
- [Analysis Modes](README_DETAIL.md#analysis-modes) and [Choosing a Mode](README_DETAIL.md#choosing-a-mode): mode hierarchy, capabilities, and selection guidance
- [Configuration & Parameters](README_DETAIL.md#configuration--parameters): CLI parameters and the config file reference
- [Skip-Level: Reusing Pre-Computed Results](README_DETAIL.md#skip-level-reusing-pre-computed-results): use cases and input requirements
- [Binning and Bin Refinement](README_DETAIL.md#binning-and-bin-refinement): binning configurations, depth sources, and refinement methods
- [Workflow Management](README_DETAIL.md#workflow-management) and [How to Tell if a Run Completed Successfully](README_DETAIL.md#how-to-tell-if-a-run-completed-successfully): execution, resuming, cleanup, and completion checks
- [Output File Formats](README_DETAIL.md#output-file-formats): output file descriptions and [visualization outputs](README_DETAIL.md#visualization-outputs)
- [FAQ & Troubleshooting](README_DETAIL.md#faq--troubleshooting)

## Citation

If you use Metalink in your research, please cite:

> Li et al. (2026). Metalink: Joint taxonomic and functional profiling of metagenomes and metatranscriptomes across resolution scales. *bioRxiv*. https://doi.org/10.64898/2026.10.13.759005

Additionally, see [Detailed Documentation](README_DETAIL.md#citation) for the complete list of software references, and please cite these tools used in your analysis.

## License

Metalink is released under the MIT license. See [LICENSE](LICENSE) and [LICENSES/](LICENSES/) for details.
