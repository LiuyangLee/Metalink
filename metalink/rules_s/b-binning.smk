'''
/*
 * @Date: 2022-12-04 17:15:47
 * @LastEditors: LiuyangLi
 * @LastEditTime: 2024-10-25 16:57:02
 * @FilePath: b-binning.smk
 * @Description: base mode (combinable bin sets and dual refinement)
 */
'''
import os
import shlex

Dir_script_metalink = config["Directory"]["script"]["metalink"]
kegg_modules_ko_info_path = config["Directory"]["script"]["kegg_modules_ko_info_path"]
kraken2_taxonomy_db = config["Directory"]["database"]["kraken2_taxonomy_db"]
bin_quality_method = config["Params_b_sample"]["06_bin_checkm"].get("quality_method", "checkm2")
primary_qc_stats_dir = "checkm2_stats" if bin_quality_method == "checkm2" else "checkm_stats"
gene_depth_source = config["Params_b_sample"]["09_gene_depth"]["gene_depth_source"]

def _fmt_num(x):
    if isinstance(x, float) and x.is_integer():
        return str(int(x))
    return str(x)


BINNING_TOOLS = ('metabat2', 'maxbin2', 'concoct', 'metabinner', 'comebin',
                 'semibin2', 'vamb', 'metadecoder', 'metacat')
BINNING_OPTIONS = (
    tuple('s-' + tool for tool in BINNING_TOOLS)
    + tuple('m-' + tool for tool in BINNING_TOOLS)
    + ('c-semibin2', 'c-vamb')
)


def _binning_list(value):
    if isinstance(value, str):
        return [item.strip() for item in value.split(',') if item.strip()]
    return list(value or [])


comebin_extra_args = config["Params_b_sample"]["05_binning"].get("s-comebin_extra_args", "")


def _binning_extra_option(extra_args, name, default):
    parts = shlex.split(extra_args)
    if name not in parts:
        return default
    index = parts.index(name)
    if index + 1 >= len(parts):
        raise ValueError("{} requires a value in MetaBinner extra_args".format(name))
    return parts[index + 1]


def _without_binning_extra_options(extra_args, names):
    parts = shlex.split(extra_args)
    filtered = []
    index = 0
    while index < len(parts):
        if parts[index] in names:
            if index + 1 >= len(parts):
                raise ValueError("{} requires a value in MetaBinner extra_args".format(parts[index]))
            index += 2
        else:
            filtered.append(parts[index])
            index += 1
    return ' '.join(shlex.quote(part) for part in filtered)


metabinner_config = config["Params_b_sample"].get("05_binning", {}).get("s-metabinner_extra_args", "")
metabinner_extra_args = metabinner_config
metabinner_min_contig_length = config["Params_b_sample"]["05_binning_depth"]["min_contig_length"]
metabinner_kmer_length = int(_binning_extra_option(
    metabinner_extra_args, "--kmer-length", 4))
metabinner_run_extra_args = _without_binning_extra_options(
    metabinner_extra_args, {"--kmer-length"})
vamb_extra_args = config["Params_b_sample"]["05_binning"].get("s-vamb_extra_args", "")
metabat2_extra_args = config["Params_b_sample"]["05_binning"].get("s-metabat2_extra_args", "")
metabat2_min_contig_length = max(1500, int(_binning_extra_option(metabat2_extra_args, "-m", 1500)))
metabat2_extra_args = ("-m " + str(metabat2_min_contig_length) + " " + _without_binning_extra_options(metabat2_extra_args, {"-m"})).strip()
metadecoder_extra_args = config["Params_b_sample"]["05_binning"].get("s-metadecoder_extra_args", "")
metadecoder_min_contig_length = max(2000, int(_binning_extra_option(metadecoder_extra_args, "--min_sequence_length", 2500)))
metadecoder_extra_args = ("--min_sequence_length " + str(metadecoder_min_contig_length) + " " + _without_binning_extra_options(metadecoder_extra_args, {"--min_sequence_length"})).strip()
binning_options = _binning_list(config["Params_b_sample"]["05_binning"]["tools"])
unknown_binning_options = set(binning_options).difference(BINNING_OPTIONS)
if unknown_binning_options:
    raise ValueError("Unknown binning tools: {}".format(','.join(sorted(unknown_binning_options))))
if not binning_options:
    raise ValueError("Select at least one base-mode binning tool")
if len(set(binning_options)) != len(binning_options):
    raise ValueError("Duplicate base-mode binning tools are not allowed")
single_binning_options = [option[2:] for option in binning_options if option.startswith('s-')]
multi_binning_options = [option[2:] for option in binning_options if option.startswith('m-')]
contig_concatenated_binning_options = [option[2:] for option in binning_options if option.startswith('c-')]
bin_refinement_method = config["Params_b_sample"].get("06_bin_refinement", {}).get("method", "binette")
if bin_refinement_method not in ('metawrap', 'binette'):
    raise ValueError("refinement_method must be metawrap or binette")
if bin_refinement_method == 'binette' and bin_quality_method != 'checkm2':
    raise ValueError("Binette refinement requires 06_bin_checkm.quality_method: checkm2")
if bin_refinement_method == 'metawrap' and len(binning_options) > 3:
    raise ValueError("MetaWRAP refinement accepts at most three bin sets; use Binette for more")


def bin_set_root(option, sample):
    if option.startswith('s-'):
        return path + 'results/b-sample/05_binning/{}/{}/'.format(option, sample)
    group = BINNING_GROUP_BY_SAMPLE[sample]
    return path + 'results/b-sample/05_binning/{}/{}/{}/'.format(option, group, sample)


def bin_sets_for_sample(sample):
    return [(option, bin_set_root(option, sample) + 'bins/') for option in binning_options]


def get_binning_markers(wildcards):
    markers = []
    for option in binning_options:
        if option.startswith('s-'):
            markers.append(path + 'markers/b-sample/05_binning/{}/{}.mk'.format(
                option, wildcards.sample))
        else:
            group = BINNING_GROUP_BY_SAMPLE[wildcards.sample]
            markers.append(path + 'markers/b-sample/05_binning/{}/{}/{}.mk'.format(
                option, group, wildcards.sample))
    return markers


def get_bin_set_labels(wildcards):
    return [item[0] for item in bin_sets_for_sample(wildcards.sample)]


def get_bin_set_dirs(wildcards):
    return [item[1] for item in bin_sets_for_sample(wildcards.sample)]


refinement_mk = (path + 'markers/b-sample/06_metawrap_bin_refinement/{sample}.mk'
                 if bin_refinement_method == 'metawrap'
                 else path + 'markers/b-sample/06_binette_bin_refinement/{sample}.mk')
refined_bin_dir = (path + 'results/b-sample/06_metawrap_bin_refinement/{sample}/metawrap_' +
                   _fmt_num(config["Params_b_sample"]["06_bin_checkm"].get("min_completeness", 50)) + '_' +
                   _fmt_num(config["Params_b_sample"]["06_bin_checkm"].get("max_contamination", 10)) + '_bins'
                   if bin_refinement_method == 'metawrap'
                   else path + 'results/b-sample/06_binette_bin_refinement/{sample}/binette_' +
                   _fmt_num(config["Params_b_sample"]["06_bin_checkm"].get("min_completeness", 50)) + '_' +
                   _fmt_num(config["Params_b_sample"]["06_bin_checkm"].get("max_contamination", 10)) + '_bins')
refined_quality_report = refined_bin_dir + '.quality_report.tsv'
refined_checkm_stats = refined_bin_dir + '.Chdb.tsv'


folder_checks = [
                path + 'results/',
                path + 'results/b-sample/',
                path + 'results/b-sample/05_binning/',
                path + 'results/b-sample/05_binning_depth/',
                path + 'results/b-sample/08_gather_bin_high_quality/',
                path + 'results/b-sample/08_gather_bin_high_quality/bin_genome_fna_renamed/',
                path + 'results/b-sample/08_gather_bin_high_quality/' + primary_qc_stats_dir + '/',
                path + 'results/b-sample/08_gather_bin_high_quality/checkm2_stats/'
                ]
if RUN_PROJECT_LEVEL:
    folder_checks.append(path + 'results/b-project/')
if bin_refinement_method == 'metawrap':
    folder_checks.append(path + 'results/b-sample/06_metawrap_bin_refinement/')
elif bin_refinement_method == 'binette':
    folder_checks.append(path + 'results/b-sample/06_binette_bin_refinement/')

for item in folder_checks:
    if not os.path.isdir(item): os.mkdir(item)


rule b_sample_05_binning_preflight:
    input:
        ctg = path + 'results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa',
    output:
        stats = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
    threads: 1
    conda: config["conda_envs"]["metalink-main"]
    log: path + 'logs/b-sample/05_binning_preflight/{sample}.log'
    shell:
        """
        python {Dir_script_metalink}/binning_utils.py preflight --fasta {input.ctg} --output {output.stats} > {log} 2>&1
        """


if any(tool.startswith('s-') for tool in binning_options):
    rule b_sample_05_binning_s_depth:
        input:
            bam = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
            ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
        output:
            depth = path + 'results/b-sample/05_binning_depth/s/{sample}.tsv'
        threads: config["Params_b_sample"]["05_binning_depth"]["threads"]
        conda: config["conda_envs"]["metalink-main"]
        params:
            sample = '{sample}',
            depth_tmp = path + 'results/b-sample/05_binning_depth/s/{sample}.coverm.tmp',
            method = config["Params_b_sample"]["05_binning_depth"]["method"],
            min_read_percent_identity = config["Params_b_sample"]["05_binning_depth"]["min_read_percent_identity"],
            min_read_aligned_length = config["Params_b_sample"]["05_binning_depth"]["min_read_aligned_length"],
            contig_end_exclusion = config["Params_b_sample"]["05_binning_depth"]["contig_end_exclusion"],
            min_contig_length = config["Params_b_sample"]["05_binning_depth"]["min_contig_length"],
        log: path + 'logs/b-sample/05_binning_depth/s/{sample}.log'
        benchmark: path + 'benchmarks/b-sample/05_binning_depth/s/{sample}.benchmark'
        shell:
            """
            COVERM_EXIT=0
            coverm contig --bam-files {input.bam} --threads {threads} \
                --methods {params.method} length variance \
                --min-read-percent-identity {params.min_read_percent_identity} \
                --min-read-aligned-length {params.min_read_aligned_length} \
                --contig-end-exclusion {params.contig_end_exclusion} \
                --output-format dense --output-file {params.depth_tmp} > {log} 2>&1 || COVERM_EXIT=$?
            if [ $COVERM_EXIT -ne 0 ]; then
                if grep -q "no found reference sequences" {log}; then
                    seqkit fx2tab -l -n -i -H -j {threads} {input.ctg} | \
                        awk -F'\t' -v min_len={params.min_contig_length} 'BEGIN {{OFS="\t"; print "contigName", "contigLen", "totalAvgDepth"}} $2 ~ /^[0-9]+$/ && $2 >= min_len {{print $1, 0, $2, 0}}' > {params.depth_tmp}
                else
                    exit $COVERM_EXIT
                fi
            fi
            awk -F'\t' -v sample="{params.sample}" -v min_len={params.min_contig_length} \
                'BEGIN {{OFS="\t"; print "contigName", "contigLen", "totalAvgDepth", sample ".bam", sample ".bam-var"}} \
                NR == 1 && $1 == "contigName" {{next}} \
                $3 ~ /^[0-9]+$/ && $3 >= min_len {{print $1, $3, $2, $2, $4}}' \
                {params.depth_tmp} > {output.depth}
            rm -f {params.depth_tmp}
            """

rule b_sample_05_binning_s_metabat2:
    input:
        ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
        preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
        depth = path + 'results/b-sample/05_binning_depth/s/{sample}.tsv',
    output:
        mk = path + 'markers/b-sample/05_binning/s-metabat2/{sample}.mk',
        contig2bin = path + 'results/b-sample/05_binning/s-metabat2/{sample}/contig2bin.tsv',
    threads: config["Params_b_sample"]["05_binning"]["threads"]
    conda: config["conda_envs"]["metalink-metabat2"]
    params:
        root = path + 'results/b-sample/05_binning/s-metabat2/{sample}/',
        work = path + 'results/b-sample/05_binning/s-metabat2/{sample}/{sample}_work/',
        bins = path + 'results/b-sample/05_binning/s-metabat2/{sample}/bins/',
        main_env = config["conda_envs"]["metalink-main"],
        tool_env = config["conda_envs"]["metalink-metabat2"],
        extra_args = metabat2_extra_args,
    priority: 60
    log: path + 'logs/b-sample/05_binning/s-metabat2/{sample}.log'
    benchmark: path + 'benchmarks/b-sample/05_binning/s-metabat2/{sample}.benchmark'
    shell:
        """
        rm -rf {params.root} && mkdir -p {params.work}/metabat2_bins
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool s-metabat2 --sample {wildcards.sample} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.work}/metabat2_bins --pattern 'bin.*.fa' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "metabat2 -i {input.ctg} -a {input.depth} -o {params.work}/metabat2_bins/bin -t {threads} --unbinned {params.extra_args}" >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_05_binning_s_maxbin2:
    input:
        ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
        preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
        depth = path + 'results/b-sample/05_binning_depth/s/{sample}.tsv',
    output:
        mk = path + 'markers/b-sample/05_binning/s-maxbin2/{sample}.mk',
        contig2bin = path + 'results/b-sample/05_binning/s-maxbin2/{sample}/contig2bin.tsv',
    threads: config["Params_b_sample"]["05_binning"]["threads"]
    conda: config["conda_envs"]["metalink-maxbin2"]
    params:
        root = path + 'results/b-sample/05_binning/s-maxbin2/{sample}/',
        work = path + 'results/b-sample/05_binning/s-maxbin2/{sample}/{sample}_work/',
        bins = path + 'results/b-sample/05_binning/s-maxbin2/{sample}/bins/',
        main_env = config["conda_envs"]["metalink-main"],
        tool_env = config["conda_envs"]["metalink-maxbin2"],
        sample = '{sample}',
        marker_set = 107,
        extra_args = config["Params_b_sample"].get("05_binning", {}).get("s-maxbin2_extra_args", ""),
    priority: 60
    log: path + 'logs/b-sample/05_binning/s-maxbin2/{sample}.log'
    benchmark: path + 'benchmarks/b-sample/05_binning/s-maxbin2/{sample}.benchmark'
    shell:
        """
        rm -rf {params.root} && mkdir -p {params.work}/maxbin2_out
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py depth-format --format maxbin2 --depth {input.depth} --output {params.work}/abundance.tsv --sample {params.sample} > {log} 2>&1
        readlink -f {params.work}/abundance.tsv > {params.work}/abund_list.txt
        cd {params.work}
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool s-maxbin2 --sample {wildcards.sample} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.work}/maxbin2_out --pattern 'bin.*.fasta' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "run_MaxBin.pl -contig {input.ctg} -markerset {params.marker_set} -thread {threads} -out {params.work}/maxbin2_out/bin -abund_list {params.work}/abund_list.txt {params.extra_args}" >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_05_binning_s_concoct:
    input:
        ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
        preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
        bam = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
    output:
        mk = path + 'markers/b-sample/05_binning/s-concoct/{sample}.mk',
        contig2bin = path + 'results/b-sample/05_binning/s-concoct/{sample}/contig2bin.tsv',
    threads: config["Params_b_sample"]["05_binning"]["threads"]
    conda: config["conda_envs"]["metalink-concoct"]
    params:
        root = path + 'results/b-sample/05_binning/s-concoct/{sample}/',
        work = path + 'results/b-sample/05_binning/s-concoct/{sample}/{sample}_work/',
        bins = path + 'results/b-sample/05_binning/s-concoct/{sample}/bins/',
        main_env = config["conda_envs"]["metalink-main"],
        tool_env = config["conda_envs"]["metalink-concoct"],
        extra_args = config["Params_b_sample"].get("05_binning", {}).get("s-concoct_extra_args", ""),
    priority: 60
    log: path + 'logs/b-sample/05_binning/s-concoct/{sample}.log'
    benchmark: path + 'benchmarks/b-sample/05_binning/s-concoct/{sample}.benchmark'
    shell:
        """
        rm -rf {params.root} && mkdir -p {params.work}/concoct_output {params.work}/concoct_bins
        cut_up_fasta.py {input.ctg} -c 10000 -o 0 --merge_last -b {params.work}/contigs_10K.bed > {params.work}/contigs_10K.fa 2> {log}
        for bam in {input.bam}; do
            base=$(basename "$bam")
            ln -sf "$(readlink -f "$bam")" "{params.work}/$base"
            samtools index -@ {threads} -b "{params.work}/$base"
        done
        concoct_coverage_table.py {params.work}/contigs_10K.bed {params.work}/*.bam > {params.work}/coverage_table.tsv 2>> {log}
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool s-concoct --sample {wildcards.sample} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.work}/concoct_bins --pattern '*.fa' --bins-dir {params.bins} --contig2bin {output.contig2bin} --no-normalize --step "concoct -t {threads} --coverage_file {params.work}/coverage_table.tsv --composition_file {params.work}/contigs_10K.fa -b {params.work}/concoct_output/ {params.extra_args}" --step "merge_cutup_clustering.py {params.work}/concoct_output/clustering_gt*.csv > {params.work}/concoct_output/clustering_merged.csv" --step "python {Dir_script_metalink}/metawrap-scripts/split_concoct_bins.py {params.work}/concoct_output/clustering_merged.csv {input.ctg} {params.work}/concoct_bins" >> {log} 2>&1
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py normalize --input-dir {params.work}/concoct_bins --pattern '*.fa' --tool s-concoct --bins-dir {params.bins} --contig2bin {output.contig2bin} >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_05_binning_s_comebin:
    input:
        ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
        preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
        bam = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
    output:
        mk = path + 'markers/b-sample/05_binning/s-comebin/{sample}.mk',
        contig2bin = path + 'results/b-sample/05_binning/s-comebin/{sample}/contig2bin.tsv',
    threads: config["Params_b_sample"]["05_binning"]["threads"]
    conda: config["conda_envs"]["metalink-comebin"]
    params:
        root = path + 'results/b-sample/05_binning/s-comebin/{sample}/',
        work = path + 'results/b-sample/05_binning/s-comebin/{sample}/{sample}_work/',
        final = path + 'results/b-sample/05_binning/s-comebin/{sample}/{sample}_work/comebin_res/comebin_res_bins/',
        bins = path + 'results/b-sample/05_binning/s-comebin/{sample}/bins/',
        main_env = config["conda_envs"]["metalink-main"],
        tool_env = config["conda_envs"]["metalink-comebin"],
        sample = '{sample}',
        extra_args = comebin_extra_args,
    priority: 60
    log: path + 'logs/b-sample/05_binning/s-comebin/{sample}.log'
    benchmark: path + 'benchmarks/b-sample/05_binning/s-comebin/{sample}.benchmark'
    shell:
        """
        rm -rf {params.root} && mkdir -p {params.work}/bam
        ln -sf $(readlink -f {input.bam}) {params.work}/bam/{params.sample}.bam
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool s-comebin --sample {wildcards.sample} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.final} --pattern '*.fa' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "run_comebin.sh -t {threads} -a {input.ctg} -p {params.work}/bam/ -o {params.work} {params.extra_args}" >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_05_binning_s_metabinner:
    input:
        ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
        preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
        depth = path + 'results/b-sample/05_binning_depth/s/{sample}.tsv',
    output:
        mk = path + 'markers/b-sample/05_binning/s-metabinner/{sample}.mk',
        contig2bin = path + 'results/b-sample/05_binning/s-metabinner/{sample}/contig2bin.tsv',
    threads: config["Params_b_sample"]["05_binning"]["threads"]
    conda: config["conda_envs"]["metalink-metabinner"]
    params:
        root = path + 'results/b-sample/05_binning/s-metabinner/{sample}/',
        work = path + 'results/b-sample/05_binning/s-metabinner/{sample}/{sample}_work/',
        final = path + 'results/b-sample/05_binning/s-metabinner/{sample}/{sample}_work/metabinner_res/ensemble_res/greedy_cont_weight_3_mincomp_50.0_maxcont_15.0_bins/ensemble_3logtrans/addrefined2and3comps/greedy_cont_weight_3_mincomp_50.0_maxcont_15.0_bins/',
        bins = path + 'results/b-sample/05_binning/s-metabinner/{sample}/bins/',
        main_env = config["conda_envs"]["metalink-main"],
        tool_env = config["conda_envs"]["metalink-metabinner"],
        sample = '{sample}',
        min_contig_length = metabinner_min_contig_length,
        kmer_length = metabinner_kmer_length,
        extra_args = metabinner_run_extra_args,
    priority: 60
    log: path + 'logs/b-sample/05_binning/s-metabinner/{sample}.log'
    benchmark: path + 'benchmarks/b-sample/05_binning/s-metabinner/{sample}.benchmark'
    shell:
        """
        rm -rf {params.root} && mkdir -p {params.work}
        ln -sf $(readlink -f {input.ctg}) {params.work}/assembly.fna
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py depth-format --format metabinner --depth {input.depth} --output {params.work}/coverage_profile.tsv --sample {params.sample} --min-length {params.min_contig_length} > {log} 2>&1
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool s-metabinner --sample {wildcards.sample} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.final} --pattern '*.fna' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "python $(dirname $(which run_metabinner.sh))/gen_kmer.py {params.work}/assembly.fna {params.min_contig_length} {params.kmer_length}" --step "bash $(dirname $(which run_metabinner.sh))/run_metabinner.sh -a {params.work}/assembly.fna -o {params.work} -d {params.work}/coverage_profile.tsv -k {params.work}/assembly_kmer_{params.kmer_length}_f{params.min_contig_length}.csv -p $(dirname $(which run_metabinner.sh)) -t {threads} {params.extra_args}" >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_05_binning_s_semibin2:
    input:
        ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
        preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
        bam = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
    output:
        mk = path + 'markers/b-sample/05_binning/s-semibin2/{sample}.mk',
        contig2bin = path + 'results/b-sample/05_binning/s-semibin2/{sample}/contig2bin.tsv',
    threads: config["Params_b_sample"]["05_binning"]["threads"]
    conda: config["conda_envs"]["metalink-semibin2"]
    params:
        root = path + 'results/b-sample/05_binning/s-semibin2/{sample}/',
        work = path + 'results/b-sample/05_binning/s-semibin2/{sample}/{sample}_work/',
        final = path + 'results/b-sample/05_binning/s-semibin2/{sample}/{sample}_work/output_bins/',
        bins = path + 'results/b-sample/05_binning/s-semibin2/{sample}/bins/',
        tmp = path + 'results/b-sample/05_binning/s-semibin2/{sample}/tmp/',
        main_env = config["conda_envs"]["metalink-main"],
        tool_env = config["conda_envs"]["metalink-semibin2"],
        extra_args = config["Params_b_sample"].get("05_binning", {}).get("s-semibin2_extra_args", ""),
    priority: 60
    log: path + 'logs/b-sample/05_binning/s-semibin2/{sample}.log'
    benchmark: path + 'benchmarks/b-sample/05_binning/s-semibin2/{sample}.benchmark'
    shell:
        """
        rm -rf {params.root} && mkdir -p {params.work}
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool s-semibin2 --sample {wildcards.sample} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.final} --pattern '*.fa.gz' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "SemiBin2 single_easy_bin --threads {threads} -i {input.ctg} -b {input.bam} -o {params.work} --tmpdir {params.tmp} {params.extra_args}" >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_05_binning_s_vamb:
    input:
        ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
        preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
        depth = path + 'results/b-sample/05_binning_depth/s/{sample}.tsv',
    output:
        mk = path + 'markers/b-sample/05_binning/s-vamb/{sample}.mk',
        contig2bin = path + 'results/b-sample/05_binning/s-vamb/{sample}/contig2bin.tsv',
    threads: config["Params_b_sample"]["05_binning"]["threads"]
    conda: config["conda_envs"]["metalink-vamb"]
    params:
        root = path + 'results/b-sample/05_binning/s-vamb/{sample}/',
        work = path + 'results/b-sample/05_binning/s-vamb/{sample}/{sample}_work/',
        final = path + 'results/b-sample/05_binning/s-vamb/{sample}/{sample}_work/vamb/bins/',
        bins = path + 'results/b-sample/05_binning/s-vamb/{sample}/bins/',
        main_env = config["conda_envs"]["metalink-main"],
        tool_env = config["conda_envs"]["metalink-vamb"],
        sample = '{sample}',
        extra_args = vamb_extra_args,
    priority: 60
    log: path + 'logs/b-sample/05_binning/s-vamb/{sample}.log'
    benchmark: path + 'benchmarks/b-sample/05_binning/s-vamb/{sample}.benchmark'
    shell:
        """
        rm -rf {params.root} && mkdir -p {params.work}
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py depth-format --format vamb --depth {input.depth} --output {params.work}/abundance.tsv --sample {params.sample} > {log} 2>&1
        awk -F'\t' 'NR > 1 {{print $1}}' {input.depth} > {params.work}/depth_contigs.txt
        conda run -n {params.main_env} seqkit grep -f {params.work}/depth_contigs.txt {input.ctg} > {params.work}/contigs.depth_matched.fna 2>> {log}
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool s-vamb --sample {wildcards.sample} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.final} --pattern '*.fna' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "vamb bin default -p {threads} --outdir {params.work}/vamb --fasta {params.work}/contigs.depth_matched.fna --abundance_tsv {params.work}/abundance.tsv {params.extra_args}" >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_05_binning_s_metadecoder:
    input:
        ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
        preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
        bam = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
    output:
        mk = path + 'markers/b-sample/05_binning/s-metadecoder/{sample}.mk',
        contig2bin = path + 'results/b-sample/05_binning/s-metadecoder/{sample}/contig2bin.tsv',
    threads: config["Params_b_sample"]["05_binning"]["threads"]
    conda: config["conda_envs"]["metalink-metadecoder"]
    params:
        root = path + 'results/b-sample/05_binning/s-metadecoder/{sample}/',
        work = path + 'results/b-sample/05_binning/s-metadecoder/{sample}/{sample}_work/',
        bins = path + 'results/b-sample/05_binning/s-metadecoder/{sample}/bins/',
        main_env = config["conda_envs"]["metalink-main"],
        tool_env = config["conda_envs"]["metalink-metadecoder"],
        sample = '{sample}',
        extra_args = metadecoder_extra_args,
    priority: 60
    log: path + 'logs/b-sample/05_binning/s-metadecoder/{sample}.log'
    benchmark: path + 'benchmarks/b-sample/05_binning/s-metadecoder/{sample}.benchmark'
    shell:
        """
        rm -rf {params.root} && mkdir -p {params.work}/bam
        ln -sf $(readlink -f {input.bam}) {params.work}/bam/{params.sample}.bam
        cd {params.work}
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool s-metadecoder --sample {wildcards.sample} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.work} --pattern 'metadecoder.*.fasta' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "metadecoder coverage -b {params.work}/bam/{params.sample}.bam -o {params.work}/metadecoder.coverage" --step "metadecoder seed --threads {threads} -f {input.ctg} -o {params.work}/metadecoder.seed" --step "metadecoder cluster -f {input.ctg} -c {params.work}/metadecoder.coverage -s {params.work}/metadecoder.seed -o {params.work}/metadecoder {params.extra_args}" >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_05_binning_s_metacat:
    input:
        ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
        preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
        bam = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
    output:
        mk = path + 'markers/b-sample/05_binning/s-metacat/{sample}.mk',
        contig2bin = path + 'results/b-sample/05_binning/s-metacat/{sample}/contig2bin.tsv',
    threads: config["Params_b_sample"]["05_binning"]["threads"]
    conda: config["conda_envs"]["metalink-metacat"]
    params:
        root = path + 'results/b-sample/05_binning/s-metacat/{sample}/',
        work = path + 'results/b-sample/05_binning/s-metacat/{sample}/{sample}_work/',
        bins = path + 'results/b-sample/05_binning/s-metacat/{sample}/bins/',
        main_env = config["conda_envs"]["metalink-main"],
        tool_env = config["conda_envs"]["metalink-metacat"],
        sample = '{sample}',
        extra_args = config["Params_b_sample"].get("05_binning", {}).get("s-metacat_extra_args", ""),
    priority: 60
    log: path + 'logs/b-sample/05_binning/s-metacat/{sample}.log'
    benchmark: path + 'benchmarks/b-sample/05_binning/s-metacat/{sample}.benchmark'
    shell:
        """
        rm -rf {params.root} && mkdir -p {params.work}/bam
        ln -sf $(readlink -f {input.bam}) {params.work}/bam/{params.sample}.bam
        conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool s-metacat --sample {wildcards.sample} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.work} --pattern 'metacat*.fasta' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "MetaCAT coverage -tc {threads} -b {params.work}/bam/{params.sample}.bam -o {params.work}/metacat.coverage" --step "MetaCAT seed -t {threads} -f {input.ctg} -o {params.work}/metacat.seed --temp {params.work}" --step "MetaCAT cluster -t {threads} -f {input.ctg} -c {params.work}/metacat.coverage -s {params.work}/metacat.seed -o {params.work}/metacat {params.extra_args}" >> {log} 2>&1
        touch {output.mk}
        """

if bin_refinement_method == 'metawrap':
    rule b_sample_06_bin_refinement_metawrap:
        input:
            mk = get_binning_markers,
        output:
            mk = path + 'markers/b-sample/06_metawrap_bin_refinement/{sample}.mk'
        threads: config["Params_b_sample"]["06_bin_checkm"]["threads"]
        conda: config["conda_envs"]["metalink-binning"]
        params:
            sn = '{sample}',
            path = path + 'results/b-sample/06_metawrap_bin_refinement/{sample}/',
            metabat2 = lambda wildcards: (get_bin_set_dirs(wildcards) + ['None', 'None', 'None'])[0],
            maxbin2 = lambda wildcards: (get_bin_set_dirs(wildcards) + ['None', 'None', 'None'])[1],
            concoct = lambda wildcards: (get_bin_set_dirs(wildcards) + ['None', 'None', 'None'])[2],
            labels = lambda wildcards: (get_bin_set_labels(wildcards) + ['None', 'None', 'None'])[:3],
            min_completeness = config["Params_b_sample"]["06_bin_checkm"].get("min_completeness", 50),
            max_contamination = config["Params_b_sample"]["06_bin_checkm"].get("max_contamination", 10),
            max_memory_gb = config["Params_b_sample"]["06_bin_refinement_metawrap"].get("max_memory_gb", 512),
            extra_args = config["Params_b_sample"]["06_bin_refinement_metawrap"]["extra_args"],
            quality_method = bin_quality_method,
            checkm2_env = config["conda_envs"]["metalink-checkm2"],
            checkm2_db = config["Directory"]["database"]["checkm2_db"],
        priority: 60
        log:
            path + 'logs/b-sample/06_metawrap_bin_refinement/{sample}.metawrap_bin_refinement.log'
        benchmark:
            path + 'benchmarks/b-sample/06_metawrap_bin_refinement/{sample}.metawrap_bin_refinement.benchmark'
        shell:
            """
            echo "[MetaWrap bin_refinement PARAMS] min_completeness={params.min_completeness}, max_contamination={params.max_contamination}, max_memory_gb={params.max_memory_gb}" > {log}
            echo '[MetaWrap bin_refinement CMD] python {Dir_script_metalink}/run_metawrap_bin_refinement.py {params.metabat2} {params.maxbin2} {params.concoct} {params.path} {threads} {Dir_script_metalink} --memory-gb {params.max_memory_gb} --min-completeness {params.min_completeness} --max-contamination {params.max_contamination} --extra-args="{params.extra_args}"' >> {log}
            if [ -d "{params.path}" ];then rm -r {params.path};else echo "Folder not exist, MetaWrap bin_refinement good to go." >> {log};fi
            python {Dir_script_metalink}/run_metawrap_bin_refinement.py \
                {params.metabat2} \
                {params.maxbin2} \
                {params.concoct} \
                {params.path} \
                {threads} \
                {Dir_script_metalink}/metawrap-scripts/ \
                --memory-gb {params.max_memory_gb} \
                --min-completeness {params.min_completeness} \
                --max-contamination {params.max_contamination} \
                --quality-method {params.quality_method} \
                --checkm2-env {params.checkm2_env} \
                --checkm2-db {params.checkm2_db} \
                --checkm2-threads {threads} \
                --bin-set-labels {params.labels} \
                --extra-args="{params.extra_args}" >> {log} 2>&1
            touch {output.mk}
            """

if bin_refinement_method == 'binette':
    rule b_sample_06_bin_refinement_binette:
        input:
            mk = get_binning_markers,
            ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
            proteins = path + 'results/b-sample/07_contigs/contigs_protein_faa/{sample}.binette.faa',
        output:
            mk = path + 'markers/b-sample/06_binette_bin_refinement/{sample}.mk',
            report = refined_quality_report,
        threads: config["Params_b_sample"]["06_bin_refinement_binette"]["threads"]
        conda: config["conda_envs"]["metalink-checkm2"]
        params:
            labels = get_bin_set_labels,
            bin_dirs = get_bin_set_dirs,
            work = path + 'results/b-sample/06_binette_bin_refinement/{sample}/{sample}_work/',
            final_bins = refined_bin_dir,
            checkm2_db = config["Directory"]["database"]["checkm2_db"],
            min_completeness = config["Params_b_sample"]["06_bin_checkm"].get("min_completeness", 50),
            max_contamination = config["Params_b_sample"]["06_bin_checkm"].get("max_contamination", 10),
            min_length = config["Params_b_sample"]["06_bin_refinement_binette"]["min_length"],
            max_length = config["Params_b_sample"]["06_bin_refinement_binette"]["max_length"],
            contamination_weight = config["Params_b_sample"]["06_bin_refinement_binette"]["contamination_weight"],
            extra_args = config["Params_b_sample"]["06_bin_refinement_binette"]["extra_args"],
        priority: 60
        log: path + 'logs/b-sample/06_binette_bin_refinement/{sample}.log'
        benchmark: path + 'benchmarks/b-sample/06_binette_bin_refinement/{sample}.benchmark'
        shell:
            """
            python {Dir_script_metalink}/run_binette_refinement.py \
                --labels {params.labels} \
                --bin-dirs {params.bin_dirs} \
                --contigs {input.ctg} \
                --proteins {input.proteins} \
                --work-dir {params.work} \
                --final-bins {params.final_bins} \
                --quality-report {output.report} \
                --checkm2-db {params.checkm2_db} \
                --threads {threads} \
                --min-completeness {params.min_completeness} \
                --max-contamination {params.max_contamination} \
                --min-length {params.min_length} \
                --max-length {params.max_length} \
                --contamination-weight {params.contamination_weight} \
                --extra-args="{params.extra_args}" > {log} 2>&1
            touch {output.mk}
            """

if config["Params_b_sample"]["06_bin_gunc"].get("enable", True):
    rule b_sample_06_bin_gunc:
        input:
            mk_4 = refinement_mk,
        output:
            mk = path + 'markers/b-sample/06_bin_gunc/{sample}.mk',
            report = path + 'results/b-sample/06_bin_gunc/{sample}/GUNC.progenomes_3.maxCSS_level.tsv',
        threads: config["Params_b_sample"]["06_bin_gunc"]["threads"]
        conda:
            config["conda_envs"]["metalink-gunc"]
        params:
            input_dir = refined_bin_dir,
            out_dir = path + 'results/b-sample/06_bin_gunc/{sample}/',
            gunc_db = config["Directory"]["database"]["gunc_db"],
            extra_args = config["Params_b_sample"]["06_bin_gunc"]["extra_args"],
            cleanup_gene_calls = not keep_intermediate('binning'),
        priority: 60
        log:
            path + 'logs/b-sample/06_bin_gunc/{sample}.log'
        benchmark:
            path + 'benchmarks/b-sample/06_bin_gunc/{sample}.benchmark'
        shell:
            r"""
            if [ -d "{params.input_dir}" ] && [ -n "$(find -L {params.input_dir} -maxdepth 1 -type f \( -name '*.fasta' -o -name '*.fa' -o -name '*.fna' \) -print -quit)" ]; then
                echo "Running GUNC chimerism detection..." > {log}
                rm -rf {params.out_dir}
                mkdir -p {params.out_dir}/tmp
                gunc run \
                    --input_dir {params.input_dir} \
                    --file_suffix .fa \
                    --db_file {params.gunc_db} \
                    --out_dir {params.out_dir} \
                    --temp_dir {params.out_dir}/tmp \
                    --threads {threads} {params.extra_args} >> {log} 2>&1
                if [ "{params.cleanup_gene_calls}" = "True" ] && [ -s "{output.report}" ]; then
                    rm -rf {params.out_dir}/gene_calls
                fi
            else
                echo "No bins found; skipping GUNC." > {log}
                mkdir -p {params.out_dir}
                printf 'genome\tn_genes_called\tn_genes_mapped\tn_contigs\ttaxonomic_level\tproportion_genes_retained_in_major_clades\tgenes_retained_index\tclade_separation_score\tcontamination_portion\tn_effective_surplus_clades\tmean_hit_identity\treference_representation_score\tpass.GUNC\n' > {output.report}
            fi
            touch {output.mk}
            """

rule b_sample_08_gather_bin_checkm_stats:
    priority: 60
    input:
        mk_4 = refinement_mk,
        gunc_mk = path + 'markers/b-sample/06_bin_gunc/{sample}.mk' if config["Params_b_sample"]["06_bin_gunc"].get("enable", True) else [],
    output:
        tsv = path + 'results/b-sample/08_gather_bin_high_quality/' + primary_qc_stats_dir + '/{sample}.csv',
        report = path + 'results/b-sample/08_gather_bin_high_quality/checkm2_stats/{sample}.quality_report.tsv',
    params:
        sample = '{sample}',
        quality_method = bin_quality_method,
        input_bin_dir = refined_bin_dir,
        min_completeness = config["Params_b_sample"]["06_bin_checkm"].get("min_completeness", 50),
        max_contamination = config["Params_b_sample"]["06_bin_checkm"].get("max_contamination", 10),
        min_quality_score = config["Params_b_sample"]["06_bin_checkm"].get("min_quality_score", 0),
        checkm_stats = refined_checkm_stats,
        quality_report = refined_quality_report,
        gunc_report = path + 'results/b-sample/06_bin_gunc/{sample}/GUNC.progenomes_3.maxCSS_level.tsv' if config["Params_b_sample"]["06_bin_gunc"].get("enable", True) else "",
        gunc_report_arg = "--gunc-report " + path + 'results/b-sample/06_bin_gunc/{sample}/GUNC.progenomes_3.maxCSS_level.tsv' if config["Params_b_sample"]["06_bin_gunc"].get("enable", True) else "",
        bin_gunc_enable = config["Params_b_sample"]["06_bin_gunc"].get("enable", True),
        checkm2_out = path + 'results/b-sample/08_gather_bin_high_quality/checkm2_stats/{sample}.csv',
        bin_high_quality = path + 'results/b-sample/08_gather_bin_high_quality/bin_genome_fna_raw/{sample}/',
        bin_high_quality_renamed = path + 'results/b-sample/08_gather_bin_high_quality/bin_genome_fna_renamed/{sample}/',
    threads: config["Params_b_sample"]["08_bin_pyrodigal"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/b-sample/08_gather_bin_high_quality/checkm_stats/{sample}.gather_bin_checkm_tsv.log'
    benchmark:
        path + 'benchmarks/b-sample/08_gather_bin_high_quality/checkm_stats/{sample}.gather_bin_checkm_tsv.benchmark'
    shell:
        """
        echo "[gather_bin_quality PARAMS] method={params.quality_method}, min_completeness={params.min_completeness}, max_contamination={params.max_contamination}, min_quality_score={params.min_quality_score}, bin_gunc_enable={params.bin_gunc_enable}" > {log}
        if [ -d "{params.bin_high_quality}" ];then rm -r {params.bin_high_quality};fi
        if [ -d "{params.bin_high_quality_renamed}" ];then rm -r {params.bin_high_quality_renamed};fi
        mkdir -p {params.bin_high_quality} {params.bin_high_quality_renamed}
        if [ "{params.quality_method}" = "checkm2" ] && [ -s "{params.quality_report}" ]; then
            python {Dir_script_metalink}/gather_bins_checkm2.py {params.sample} {params.quality_report} {params.input_bin_dir} {params.bin_high_quality} {params.bin_high_quality_renamed} {output.tsv} {output.report} {params.min_completeness} {params.max_contamination} {params.min_quality_score} {params.gunc_report_arg} --gunc-enable {params.bin_gunc_enable} >> {log} 2>&1
        elif [ "{params.quality_method}" = "checkm_checkm2" ] && [ -s "{params.checkm_stats}" ] && [ -s "{params.quality_report}" ]; then
            python {Dir_script_metalink}/gather_bins_checkm.py {params.sample} {params.checkm_stats} {params.input_bin_dir} {params.bin_high_quality} {params.bin_high_quality_renamed} {output.tsv} {params.min_completeness} {params.max_contamination} {params.min_quality_score} {params.gunc_report_arg} --gunc-enable {params.bin_gunc_enable} >> {log} 2>&1
            python {Dir_script_metalink}/gather_bins_checkm2.py {params.sample} {params.quality_report} {params.input_bin_dir} {params.bin_high_quality} {params.bin_high_quality_renamed} {params.checkm2_out} {output.report} {params.min_completeness} {params.max_contamination} {params.min_quality_score} {output.tsv} {params.gunc_report_arg} --gunc-enable {params.bin_gunc_enable} >> {log} 2>&1
        else
            echo "Required quality output is missing for method {params.quality_method}" >> {log}
            touch {output.tsv}
            printf 'Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes\n' > {output.report}
        fi
        """

rule b_sample_08_bin_pyrodigal:
    priority: 80
    input:
        tsv = path + 'results/b-sample/08_gather_bin_high_quality/' + primary_qc_stats_dir + '/{sample}.csv',
    output:
        bin_ffn_length = path + 'results/b-sample/08_gather_bin_high_quality/bin_ffn_length/{sample}',
        ORF_loci = path + 'results/b-sample/08_gather_bin_high_quality/bin_orf_loci/{sample}',
        mk = path + 'markers/b-sample/08_bin_prodigal/{sample}.mk',
    conda: config["conda_envs"]["metalink-main"]
    threads: config["Params_b_sample"]["08_bin_pyrodigal"]["threads"]
    params:
        genome_fa = path + 'results/b-sample/08_gather_bin_high_quality/bin_genome_fa_renamed/{sample}',
        protein_ffn = path + 'results/b-sample/08_gather_bin_high_quality/bin_protein_ffn_renamed/{sample}',
        protein_faa = path + 'results/b-sample/08_gather_bin_high_quality/bin_protein_faa_renamed/{sample}',
        bin_high_quality_renamed = path + 'results/b-sample/08_gather_bin_high_quality/bin_genome_fna_renamed/{sample}',
        all_ffn = temp(path + 'results/b-sample/08_gather_bin_high_quality/tmp/{sample}.MAGs_protein.ffn'),
        extra_args = config["Params_b_sample"]["08_bin_pyrodigal"]["extra_args"],
    log:
        path + 'logs/b-sample/08_bin_prodigal/{sample}.gather_bin_checkm_tsv.log'
    benchmark:
        path + 'benchmarks/b-sample/08_bin_prodigal/{sample}.gather_bin_checkm_tsv.benchmark'
    shell:
        r"""
        echo "[bin_prodigal PARAMS] threads={threads}" > {log}
        if [ -d "{params.protein_ffn}" ];then rm -r {params.protein_ffn};else echo "Folder {params.protein_ffn} not exist, bin_prodigal good to go." >> {log};fi
        if [ -d "{params.protein_faa}" ];then rm -r {params.protein_faa};else echo "Folder {params.protein_faa} not exist, bin_prodigal good to go." >> {log};fi
        if [ -d "{params.genome_fa}" ];then rm -r {params.genome_fa};else echo "Folder {params.genome_fa} not exist, bin_prodigal good to go." >> {log};fi
        mkdir -p {params.protein_ffn} {params.protein_faa} {params.genome_fa}

        find {params.bin_high_quality_renamed} -maxdepth 1 -type f \( -name "*.fa" -o -name "*.fasta" -o -name "*.fna" \) | while IFS= read -r genome; do
            [ -e "$genome" ] || continue
            base=$(basename "${{genome%.*}}")
            ln -sf "$genome" {params.genome_fa}/"${{base}}".fa
            pyrodigal {params.extra_args} \
                -p single \
                -j {threads} \
                -i "$genome" \
                -d {params.protein_ffn}/"${{base}}".ffn \
                -a {params.protein_faa}/"${{base}}".faa -o /dev/null
        done >> {log} 2>&1

        mkdir -p $(dirname {params.all_ffn}) 2>> {log}
        if find {params.protein_ffn} -maxdepth 1 -name "*.ffn" -print -quit | grep -q .; then
            find {params.protein_ffn} -maxdepth 1 -name "*.ffn" -exec cat {{}} + > {params.all_ffn} 2>> {log}
            seqkit fx2tab -l -n -i -H -j {threads} {params.all_ffn} > {output.bin_ffn_length} 2>> {log}
        else
            echo "No .ffn files found for sample {wildcards.sample}" >> {log}
            touch {params.all_ffn}
            touch {output.bin_ffn_length}
        fi

        awk 'BEGIN {{OFS="\t"; print "ORF_name", "start", "end", "strand"}}
        />/ {{
            split($0, parts, " # ")
            orf_name = parts[1]
            sub(/^>/, "", orf_name)
            print orf_name, parts[2], parts[3], parts[4]
        }}' {params.all_ffn} > {output.ORF_loci}
        touch {output.mk}
        """

if gene_depth_source == "orf":
    rule b_sample_08_bin_orf_depth:
        """Compute per-ORF mean depth from the MAG-level BAM and ORF coordinates."""
        input:
            bam = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
            ORF_loci = path + 'results/b-sample/08_gather_bin_high_quality/bin_orf_loci/{sample}',
        output:
            orf_depth = path + 'results/b-sample/08_gather_bin_high_quality/bin_orf_depth/{sample}',
        conda:
            config["conda_envs"]["metalink-main"]
        params:
            min_read_percent_identity = config["Params_b_sample"]["09_gene_depth"]["min_read_percent_identity"],
            min_read_aligned_length = config["Params_b_sample"]["09_gene_depth"]["min_read_aligned_length"],
        threads: config["Params_b_sample"]["08_bin_pyrodigal"]["threads"]
        log:
            path + 'logs/b-sample/08_bin_orf_depth/{sample}.log'
        benchmark:
            path + 'benchmarks/b-sample/08_bin_orf_depth/{sample}.benchmark'
        shell:
            """
            if [ -s {input.bam} ] && [ -s {input.ORF_loci} ]; then
                python {Dir_script_metalink}/compute_orf_depth.py \
                    --bam {input.bam} \
                    --orf-loci {input.ORF_loci} \
                    --input-format orf_loci \
                    --min-read-percent-identity {params.min_read_percent_identity} \
                    --min-read-aligned-length {params.min_read_aligned_length} \
                    --threads {threads} \
                    --contig-separator=--- \
                    --out {output.orf_depth} > {log} 2>&1
            else
                echo "BAM or ORF_loci missing/empty; writing empty ORF depth file." > {log}
                printf 'qaccver\tORFLen\tAvg_fold\n' > {output.orf_depth}
            fi
            """

rule b_project_05_gather_project_bin_checkm_stats:
    input:
        tsv = expand(path + 'results/b-sample/08_gather_bin_high_quality/' + primary_qc_stats_dir + '/{sample}.csv', sample=SAMPLE_INDEX),
    output:
        checkM = path + 'results/b-project/05_gather_project_bin_checkm_stats/{project}/05_checkm_high_quality_bins.csv',
        mk = path + 'markers/b-project/05_gather_project_bin_checkm_stats/{project}/05_gather_project_bin_checkm_stats.mk',
    threads: config["Params_b_project"]["05_gather_project_bin_checkm_stats"]["threads"]
    log:
        path + 'logs/b-project/05_gather_project_bin_checkm_stats/{project}/gather_project_bin_checkm_stats.log'
    benchmark:
        path + 'benchmarks/b-project/05_gather_project_bin_checkm_stats/{project}/gather_project_bin_checkm_stats.benchmark'
    shell:
        """
        touch {output.checkM}
        echo "genome,completeness,contamination,strain_heterogeneity,size,N50,QS" > {output.checkM} 2> {log}
        for f in {input.tsv}; do
            tail -n +2 "$f" >> {output.checkM}
        done 2>>{log}
        touch {output.mk}
        """

rule b_project_08_MAG_quality_summary:
    """Aggregate per-sample quality stats into a project-level MAG quality table
    and a completeness-vs-contamination figure (MIMAG tiers)."""
    input:
        expand(path + 'results/b-sample/08_gather_bin_high_quality/' + primary_qc_stats_dir + '/{sample}.csv', sample=SAMPLE_INDEX),
    output:
        tsv = path + 'results/b-project/08_MAG_quality_summary/{project}.MAG_quality_summary.tsv',
        pdf = path + 'results/b-project/08_MAG_quality_summary/{project}.MAG_quality_summary.pdf',
    params:
        in_dir = path + 'results/b-sample/08_gather_bin_high_quality/' + primary_qc_stats_dir + '/',
    threads: 1
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/b-project/08_MAG_quality_summary/{project}.MAG_quality_summary.log'
    benchmark:
        path + 'benchmarks/b-project/08_MAG_quality_summary/{project}.MAG_quality_summary.benchmark'
    shell:
        """
        Rscript {Dir_script_metalink}/summarize_MAG_quality.cmd.R \
            --input_dir {params.in_dir} \
            --out_tsv {output.tsv} \
            --out_pdf {output.pdf} > {log} 2>&1
        """

rule b_sample_12_delete_binning_intermediate:
    input:
        mk = path + 'markers/b-sample/08_bin_prodigal/{sample}.mk',
        c_mk = lambda wildcards: path + 'markers/b-sample/12_delete_c_binning_intermediate/{}.mk'.format(BINNING_GROUP_BY_SAMPLE[wildcards.sample]) if contig_concatenated_binning_options else [],
    output:
        mk = path + 'markers/b-sample/12_delete_binning_intermediate/{sample}.mk'
    threads: 1
    priority: 100
    params:
        binning = path + 'results/b-sample/05_binning/',
        sample = '{sample}',
        group = lambda wildcards: BINNING_GROUP_BY_SAMPLE[wildcards.sample],
        metawrap_work = path + 'results/b-sample/06_metawrap_bin_refinement/{sample}/work_files/',
        binette_work = path + 'results/b-sample/06_binette_bin_refinement/{sample}/{sample}_work/',
        checkm = path + 'results/b-sample/06_bin_checkm/{sample}/',
        checkm2 = path + 'results/b-sample/06_bin_checkm2/{sample}/',
        gunc = path + 'results/b-sample/06_bin_gunc/{sample}/',
    log:
        path + 'logs/b-sample/12_delete_binning_intermediate/{sample}.log'
    benchmark:
        path + 'benchmarks/b-sample/12_delete_binning_intermediate/{sample}.benchmark'
    shell:
        r"""
        {{
        for sample_dir in {params.binning}/s-*/{params.sample} {params.binning}/m-*/{params.group}/{params.sample}; do
            if [ -d "$sample_dir" ]; then
                find "$sample_dir" -type d \( -name '*_work' -o -name tmp \) -prune -exec rm -rf {{}} +
            fi
        done
        rm -rf {params.metawrap_work}
        rm -rf {params.gunc}/tmp {params.gunc}/diamond_output {params.gunc}/gene_calls
        if [ -d "{params.checkm}" ]; then
            find {params.checkm} -mindepth 1 -maxdepth 1 ! -name checkm_bins.Chdb.tsv -exec rm -rf {{}} +
        fi
        if [ -d "{params.checkm2}" ]; then
            find {params.checkm2} -mindepth 1 -maxdepth 1 ! -name quality_report.tsv -exec rm -rf {{}} +
        fi
        if [ -d "{params.binette_work}" ]; then
            find {params.binette_work} -mindepth 1 -maxdepth 1 ! -name binette -exec rm -rf {{}} +
            rm -rf {params.binette_work}/binette/temporary_files
        fi
        touch {output.mk}
        }} > {log} 2>&1
        """

# The b-sample BAM is consumed by mapping summaries, contig depth, and the
# selected binning/refinement chain; the inputs below are their final downstream
# products, so the BAM is only deleted once all consumers are done.
rule b_sample_12_delete_bam:
    input:
        mk = path + 'markers/b-sample/08_bin_prodigal/{sample}.mk',
        stat_raw = path + 'results/b-sample/04_bam_summary/{sample}.contigs_bam_stats.tsv',
        contigs_fna = path + 'results/b-sample/07_contigs/contigs_fna/{sample}.fna',
        contigs_orf_depth = path + 'results/b-sample/07_contigs/contigs_orf_depth/{sample}' if gene_depth_source == "orf" else [],
        bin_orf_depth = path + 'results/b-sample/08_gather_bin_high_quality/bin_orf_depth/{sample}' if gene_depth_source == "orf" else [],
    output:
        mk = path + 'markers/b-sample/12_delete_bam/{sample}.mk'
    threads: 1
    priority: 100
    params:
        bam = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
    log:
        path + 'logs/b-sample/12_delete_bam/{sample}.log'
    benchmark:
        path + 'benchmarks/b-sample/12_delete_bam/{sample}.benchmark'
    shell:
        """
        if [ -e "{params.bam}" ];then rm -r {params.bam}*;else echo Folder trimmed.bam not exist.;fi > {log} 2>&1
        touch {output.mk}
        """
