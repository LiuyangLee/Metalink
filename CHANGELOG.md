### Metalink 0.5.5

Release notes for Metalink 0.5.5 (2026-12-28).

- **Added GUNC chimerism detection**: GUNC (progenomes_3) now runs by default. Bins failing GUNC are excluded from downstream MAG analysis. Use `--bin-gunc-skip` to disable. A new `metalink-gunc-1.1.1` conda environment and `metalink download-database --databases gunc` database entry are included.
- **Added lightweight Kraken2 lineage downloads**: `metalink download-database --databases kraken2_lineage` downloads only the taxonomy and function lineage files.
- **Fixed bugs in `--gene-depth-source orf` mode**: corrected coordinates for `--virus-identify-method vs_vb|genomad_vs_vb` in `pmr --mags v|vm` with `--pmr-depth-source aemb` and for `--virus-identify-method genomad|genomad_vs_vb` when ORF depth is calculated from BAM.
- **Default virus identification switched to geNomad**: `--virus-identify-method` now defaults to `genomad` instead of `genomad_vs_vb` for faster runs.
- **Configurable `pmr` mMAG dereplication level**: `pmr --mags m`/`vm` now accepts `--pmr-drep-ani 95` (default, species-level) or `--pmr-drep-ani 99` (strain-level) to select which project-level dRep ANI representatives are used as the read-mapping reference.
- **Renamed `CheckM_filter` to `dRep_non_representative`**: genomes that pass CheckM quality control but are not cluster representatives in sample-level dRep are now labeled `dRep_non_representative` in `mMAG_summary_info.tsv`.
- **`pmr --mags m --skip-level 3` no longer requires the `contig_file` input column**: the input TSV only needs reads and `mMAG_dir` for arbitrary mMAG collections. All `pmr` mMAG branches skip base contig mapping and base CoverM at skip-level 3. `pmr --mags v|vm` branches still require the `contig_file` column for virus identification.
- **Reusable `aemb` abundance results for `m-semibin2` with `--binning-depth-source aemb`**: Existing `aemb` results for unchanged assembly–read pairs are reused across runs in the same working directory.
