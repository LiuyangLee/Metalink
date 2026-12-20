### Metalink 0.5.0

Release notes for Metalink 0.5.0 (2026-12-21).

- **Added flexible single- and multi-sample binning**: All nine supported binners (MetaBAT2, MaxBin2, CONCOCT, MetaBinner, COMEBin, SemiBin2, VAMB, MetaDecoder, MetaCAT) now support single-sample binning (`s-`) and Metalink-adapted multi-sample binning (`m-`). SemiBin2 and VAMB also support their native contig-concatenated multi-sample workflows (`c-`). Binning configurations can be freely combined, with a version-pinned environment for each binner and independent extra arguments for each configuration.
- **Added AEMB quantification**: Fast `strobealign --aemb` is now a BAM-free alternative to BAM + CoverM for both `base` binning and `pmr` mode. Supported `m-`/`c-` configurations use AEMB by default. `--binning-depth-source bam` retains CoverM filtering and is required by BAM-only binners. All `pmr --mags m/v/vm` branches use AEMB by default for depth estimation, while `--pmr-depth-source bam` preserves the previous mapping/CoverM workflow. Reusable depth tables and automatic cleanup of cross-mapping BAMs reduce redundant computation and storage usage.
- **Added Binette bin refinement**: Binette is now the default refinement engine and can integrate any number of binning configurations, whereas MetaWRAP accepts at most three. The default minimum MAG quality score is 0 (no QS filter).
- **Unified gene calling**: Contigs and MAGs now both use Pyrodigal for gene calling.
- **Updated environments**: Renamed `metalink-main-0.3` to `metalink-main-0.5` and `metalink-checkm2-1.1.0` to `metalink-checkm2-1.1.0-r2`, with Binette included in the latter.
- **Renamed CLI options**:
  - `--depth-method` → `--contigs-depth-method`
  - `--depth-min-read-percent-identity` → `--contigs-depth-min-read-percent-identity`
  - `--depth-min-read-aligned-length` → `--contigs-depth-min-read-aligned-length`
  - `--depth-contig-end-exclusion` → `--contigs-depth-contig-end-exclusion`
  - `--depth-min-contig-length` → `--contigs-depth-min-contig-length`
  - `--contigs-prodigal-extra-args` → `--contigs-pyrodigal-extra-args`
  - `--bin-prodigal-threads` → `--bin-pyrodigal-threads`
  - `--bin-prodigal-extra-args` → `--bin-pyrodigal-extra-args`
  - `--binning-metawrap-depth-threads` → `--binning-depth-threads`
  - `--binning-min-read-percent-identity` → `--binning-depth-min-read-percent-identity`
  - `--binning-contig-end-exclusion` → `--binning-depth-contig-end-exclusion`
  - `--binning-min-contig-length` → `--binning-depth-min-contig-length`
  - `--binning-metawrap-extra-args` → `--binning-<id>-extra-args`
  - `--metawrap-refinement-max-memory-gb` → `--bin-refinement-metawrap-max-memory-gb`
  - `--metawrap-refinement-extra-args` → `--bin-refinement-metawrap-extra-args`
