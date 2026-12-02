### Metalink 0.3.15

Release notes for Metalink 0.3.15 (2026-12-02).

- **Flexible base-mode MAG quality control**: Use the command-line option `--bin-quality-method checkm2|checkm_checkm2` to select the MAG quality assessment method. The corresponding config key is `Params_b_sample.06_bin_checkm.quality_method`.
  - `checkm2` (default): run only CheckM2 for MetaWRAP refinement, external MAG assessment, dRep genome information, and downstream quality gates.
  - `checkm_checkm2`: preserve the previous workflow, in which CheckM controls MetaWRAP refinement, completeness/contamination thresholds, and dRep genome information, while additionally producing CheckM2 results for manual verification.
- **Fixed standalone geNomad and VirSorter2/VIBRANT outputs**: `genomad` and `vs_vb` now also produce the `final_virus.fna`, `.ffn`, `.faa`, and `.annotation.txt` files expected by downstream rules.
- **Independent ORF depth**: Use `--gene-depth-source orf|contig` to select how ORF depth is calculated. The corresponding config key is `Params_b_sample.09_gene_depth.gene_depth_source`.
  - `orf` (default for `paired-rna` and `single-rna`): calculate depth independently for each ORF. This affects ORF, KO, and functional abundances, but not contig or genome abundances.
  - `contig` (default for other read types): inherit depth from the parent contig, preserving the previous behavior.
- **Sample-level contig depth with CoverM**: Use `--depth-method trimmed_mean|mean` to select the contig-depth calculation method in paired- and single-read workflows. The corresponding config key is `Params_b_sample.07_contigs_depth.method`.
  - `trimmed_mean` (default): reduce the influence of unusually high- or low-coverage positions. Contig depths and downstream abundances may differ from earlier versions, particularly for contigs with uneven coverage.
  - `mean`: calculate the arithmetic mean depth across each contig. Contig lengths and `min_contig_length` filtering are retained with either method.
- **Independent read filters**: Set minimum read identity and aligned length independently for contig and ORF depth.
  - Contig depth: `Params_b_sample.07_contigs_depth.min_read_percent_identity: 95` and `Params_b_sample.07_contigs_depth.min_read_aligned_length: 45`. The corresponding CLI options are `--depth-min-read-percent-identity` and `--depth-min-read-aligned-length`.
  - ORF depth: `Params_b_sample.09_gene_depth.min_read_percent_identity: 95` and `Params_b_sample.09_gene_depth.min_read_aligned_length: 45`. The corresponding CLI options are `--orf-min-read-percent-identity` and `--orf-min-read-aligned-length`.
  - Reads below these thresholds are excluded, which may reduce or otherwise change contig, ORF, and downstream KO abundances. Setting either threshold to `0` disables that filter.
