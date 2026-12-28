import shlex


wildcard_constraints:
    group = '[^/]+',
    sample = '[^/]+',
    read_sample = '[^/]+'


multi_binning_config = config["Params_b_sample"]["05_binning"]
binning_depth_source = config["Params_b_sample"]["05_binning_depth"].get("source", "aemb")
multi_aemb_extra_args = config["Params_b_sample"]["05_binning_depth"].get("aemb_extra_args", "-R 6")
comebin_extra_args = config["Params_b_sample"]["05_binning"].get("m-comebin_extra_args", "")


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


metabinner_config = config["Params_b_sample"].get("05_binning", {}).get("m-metabinner_extra_args", "")
metabinner_extra_args = metabinner_config
metabinner_min_contig_length = config["Params_b_sample"]["05_binning_depth"]["min_contig_length"]
metabinner_kmer_length = int(_binning_extra_option(
    metabinner_extra_args, "--kmer-length", 4))
metabinner_run_extra_args = _without_binning_extra_options(
    metabinner_extra_args, {"--kmer-length"})
vamb_extra_args = config["Params_b_sample"]["05_binning"].get("m-vamb_extra_args", "")
contig_concatenated_vamb_extra_args = config["Params_b_sample"]["05_binning"].get("c-vamb_extra_args", "")
metabat2_extra_args = config["Params_b_sample"]["05_binning"].get("m-metabat2_extra_args", "")
metabat2_min_contig_length = max(1500, int(_binning_extra_option(metabat2_extra_args, "-m", 1500)))
metabat2_extra_args = ("-m " + str(metabat2_min_contig_length) + " " + _without_binning_extra_options(metabat2_extra_args, {"-m"})).strip()
metadecoder_extra_args = config["Params_b_sample"]["05_binning"].get("m-metadecoder_extra_args", "")
metadecoder_min_contig_length = max(2000, int(_binning_extra_option(metadecoder_extra_args, "--min_sequence_length", 2500)))
metadecoder_extra_args = ("--min_sequence_length " + str(metadecoder_min_contig_length) + " " + _without_binning_extra_options(metadecoder_extra_args, {"--min_sequence_length"})).strip()
multi_min_contig_length = config["Params_b_sample"]["05_binning_depth"]["min_contig_length"]


def multi_reads(sample):
    if READ_TYPE in ('paired', 'paired-rna'):
        return [path + 'results/b-sample/01_trim/{}_trimmed_1.fastq.gz'.format(sample),
                path + 'results/b-sample/01_trim/{}_trimmed_2.fastq.gz'.format(sample)]
    return [path + 'results/b-sample/01_trim/{}_trimmed_s.fastq.gz'.format(sample)]


def multi_bam_output(filepath):
    return filepath if keep_intermediate('multi_bam') else temp(filepath)


def multi_group_depths(wildcards):
    return [path + 'results/b-sample/05_binning_depth/m/pairwise/assembly_{}/read_{}.tsv'.format(
        wildcards.sample, read_sample)
        for read_sample in BINNING_GROUPS[wildcards.group]]


def multi_group_bams(wildcards):
    return [path + 'results/b-sample/03_mapping/m/pairwise/{}/assembly_{}/read_{}.bam'.format(
        base_sample_mapping_method, wildcards.sample, read_sample)
        for read_sample in BINNING_GROUPS[wildcards.group]]


def multi_group_aemb(wildcards):
    return [path + 'results/b-sample/05_binning_depth/m-semibin2/{}/{}.aemb.tsv'.format(
        wildcards.sample, read_sample)
        for read_sample in BINNING_GROUPS[wildcards.group]]


def contig_concatenated_group_bams(wildcards):
    return [path + 'results/b-sample/03_mapping/c/{}/{}/{}.bam'.format(
        base_sample_mapping_method, wildcards.group, sample)
        for sample in BINNING_GROUPS[wildcards.group]]


def contig_concatenated_group_aemb(wildcards):
    return [path + 'results/b-sample/05_binning_depth/c-semibin2/{}/{}.aemb.tsv'.format(
        wildcards.group, sample) for sample in BINNING_GROUPS[wildcards.group]]


def multi_tool_root(wildcards, tool):
    return path + 'results/b-sample/05_binning/m-{}/{}/{}/'.format(
        tool, wildcards.group, wildcards.sample)


def contig_concatenated_tool_root(wildcards, tool):
    return path + 'results/b-sample/05_binning/c-{}/{}/{}/'.format(
        tool, wildcards.group, wildcards.sample)


if binning_depth_source == 'bam':
    rule b_sample_05_binning_m_mapping:
        input:
            reads = lambda wildcards: multi_reads(wildcards.read_sample),
            mk = lambda wildcards: path + 'markers/b-sample/03_index/{}/{}.mk'.format(
                base_sample_mapping_method, wildcards.sample),
        output:
            bam = multi_bam_output(path + 'results/b-sample/03_mapping/m/pairwise/' + base_sample_mapping_method + '/assembly_{sample}/read_{read_sample}.bam'),
        threads: config["Params_b_sample"]["03_mapping"]["threads"]
        conda: config["conda_envs"]["metalink-main"]
        params:
            method = base_sample_mapping_method,
            prefix = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter',
            ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
            sort_mem = config["Params_b_sample"]["03_mapping"].get("samtools_sort_mem", "768M"),
            extra_args = config["Params_b_sample"]["03_mapping"].get("extra_args", ""),
        log: path + 'logs/b-sample/03_mapping/m/pairwise/' + base_sample_mapping_method + '/assembly_{sample}/read_{read_sample}.log'
        benchmark: path + 'benchmarks/b-sample/03_mapping/m/pairwise/' + base_sample_mapping_method + '/assembly_{sample}/read_{read_sample}.benchmark'
        shell:
            r"""
            function scaled_length() {{
                local num=${{1:-0}}
                if   (( num <= 70 )); then echo 50
                elif (( num <= 90 )); then echo 75
                elif (( num <= 110 )); then echo 100
                elif (( num <= 135 )); then echo 125
                elif (( num <= 175 )); then echo 150
                elif (( num <= 375 )); then echo 250
                else echo 400
                fi
            }}
            if [ "{params.method}" = "minibwa" ]; then
                minibwa map -t {threads} {params.extra_args} {params.prefix} {input.reads} 2> {log} | \
                    samtools view -bS -h -@ {threads} 2>> {log} | \
                    samtools sort -@ {threads} -m {params.sort_mem} -o {output.bam} 2>> {log}
            elif [ "{params.method}" = "bwamem" ]; then
                bwa mem -t {threads} {params.extra_args} {params.prefix} {input.reads} 2> {log} | \
                    samtools view -bS -h -@ {threads} 2>> {log} | \
                    samtools sort -@ {threads} -m {params.sort_mem} -o {output.bam} 2>> {log}
            elif [ "{params.method}" = "bwamem2" ]; then
                bwa-mem2 mem -t {threads} {params.extra_args} {params.prefix} {input.reads} 2> {log} | \
                    samtools view -bS -h -@ {threads} 2>> {log} | \
                    samtools sort -@ {threads} -m {params.sort_mem} -o {output.bam} 2>> {log}
            elif [ "{params.method}" = "strobealign" ]; then
                Length=$(seqkit head -n 1000 {input.reads[0]} | seqkit fx2tab -l | cut -f 2 | awk '{{if (length > max) max = length}} END {{print max}}')
                ScaledLength=$(scaled_length "$Length")
                strobealign --use-index -t {threads} -r "$ScaledLength" {params.extra_args} {params.ctg} {input.reads} 2> {log} | \
                    samtools sort -@ {threads} -m {params.sort_mem} -o {output.bam} 2>> {log}
            else
                echo "Unsupported multi mapping method: {params.method}" > {log}
                exit 1
            fi
            """

    rule b_sample_05_binning_m_depth:
        input:
            bam = path + 'results/b-sample/03_mapping/m/pairwise/' + base_sample_mapping_method + '/assembly_{sample}/read_{read_sample}.bam',
            ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
        output:
            depth = path + 'results/b-sample/05_binning_depth/m/pairwise/assembly_{sample}/read_{read_sample}.tsv',
        threads: config["Params_b_sample"]["05_binning_depth"]["threads"]
        conda: config["conda_envs"]["metalink-main"]
        params:
            sample = '{read_sample}.bam',
            tmp = path + 'results/b-sample/05_binning_depth/m/pairwise/assembly_{sample}/read_{read_sample}.coverm.tmp',
            method = config["Params_b_sample"]["05_binning_depth"]["method"],
            min_read_percent_identity = config["Params_b_sample"]["05_binning_depth"]["min_read_percent_identity"],
            min_read_aligned_length = config["Params_b_sample"]["05_binning_depth"]["min_read_aligned_length"],
            contig_end_exclusion = config["Params_b_sample"]["05_binning_depth"]["contig_end_exclusion"],
        log: path + 'logs/b-sample/05_binning_depth/m/pairwise/assembly_{sample}/read_{read_sample}.log'
        benchmark: path + 'benchmarks/b-sample/05_binning_depth/m/pairwise/assembly_{sample}/read_{read_sample}.benchmark'
        shell:
            r"""
            COVERM_EXIT=0
            coverm contig --bam-files {input.bam} --threads {threads} \
                --methods {params.method} length variance \
                --min-read-percent-identity {params.min_read_percent_identity} \
                --min-read-aligned-length {params.min_read_aligned_length} \
                --contig-end-exclusion {params.contig_end_exclusion} \
                --output-format dense --output-file {params.tmp} > {log} 2>&1 || COVERM_EXIT=$?
            if [ "$COVERM_EXIT" -ne 0 ]; then
                if grep -q "no found reference sequences" {log}; then
                    seqkit fx2tab -l -n -i -H -j {threads} {input.ctg} | \
                        awk -F'\t' -v min_len={multi_min_contig_length} 'BEGIN {{OFS="\t"; print "contigName", "contigLen", "totalAvgDepth"}} $2 ~ /^[0-9]+$/ && $2 >= min_len {{print $1, 0, $2, 0}}' > {params.tmp}
                else
                    exit "$COVERM_EXIT"
                fi
            fi
            awk -F'\t' -v sample="{params.sample}" -v min_len={multi_min_contig_length} \
                'BEGIN {{OFS="\t"; print "contigName", "contigLen", "totalAvgDepth", sample, sample "-var"}} \
                NR == 1 && $1 == "contigName" {{next}} \
                $3 ~ /^[0-9]+$/ && $3 >= min_len {{print $1, $3, $2, $2, $4}}' \
                {params.tmp} > {output.depth}
            rm -f {params.tmp}
            """
else:
    rule b_sample_05_binning_m_aemb:
        input:
            reads = lambda wildcards: multi_reads(wildcards.read_sample),
            ctg = path + 'results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa',
        output:
            aemb = path + 'results/b-sample/03_mapping/m/pairwise/strobealign_aemb/assembly_{sample}/read_{read_sample}.tsv',
        threads: config["Params_b_sample"]["05_binning_depth"]["threads"]
        conda: config["conda_envs"]["metalink-main"]
        params:
            extra_args = multi_aemb_extra_args,
        log: path + 'logs/b-sample/03_mapping/m/pairwise/strobealign_aemb/assembly_{sample}/read_{read_sample}.log'
        benchmark: path + 'benchmarks/b-sample/03_mapping/m/pairwise/strobealign_aemb/assembly_{sample}/read_{read_sample}.benchmark'
        shell:
            """
            strobealign --aemb -t {threads} {params.extra_args} {input.ctg} {input.reads} > {output.aemb} 2> {log}
            """

    rule b_sample_05_binning_m_depth:
        input:
            aemb = path + 'results/b-sample/03_mapping/m/pairwise/strobealign_aemb/assembly_{sample}/read_{read_sample}.tsv',
        output:
            depth = path + 'results/b-sample/05_binning_depth/m/pairwise/assembly_{sample}/read_{read_sample}.tsv',
        threads: 1
        conda: config["conda_envs"]["metalink-main"]
        params:
            ctg = path + 'results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa',
            sample = '{read_sample}.bam',
        log: path + 'logs/b-sample/05_binning_depth/m/pairwise/assembly_{sample}/read_{read_sample}.log'
        benchmark: path + 'benchmarks/b-sample/05_binning_depth/m/pairwise/assembly_{sample}/read_{read_sample}.benchmark'
        shell:
            """
            python {Dir_script_metalink}/binning_utils.py aemb-depth --fasta {params.ctg} --aemb {input.aemb} --sample {params.sample} --min-length {multi_min_contig_length} --output {output.depth} > {log} 2>&1
            """


rule b_sample_05_binning_m_depth_merge:
    input:
        depths = multi_group_depths,
    output:
        depth = path + 'results/b-sample/05_binning_depth/m/{group}/merged_{sample}/depth.tsv',
    threads: 1
    conda: config["conda_envs"]["metalink-main"]
    log: path + 'logs/b-sample/05_binning_depth/m/{group}/merged_{sample}/combined.log'
    shell:
        """
        python {Dir_script_metalink}/binning_utils.py depth-merge --depth {input.depths} --output {output.depth} > {log} 2>&1
        """


if 'metabat2' in multi_binning_options:
    rule b_sample_05_binning_m_metabat2:
        input:
            ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
            preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
            depth = path + 'results/b-sample/05_binning_depth/m/{group}/merged_{sample}/depth.tsv',
        output:
            mk = path + 'markers/b-sample/05_binning/m-metabat2/{group}/{sample}.mk',
            contig2bin = path + 'results/b-sample/05_binning/m-metabat2/{group}/{sample}/contig2bin.tsv',
        threads: config["Params_b_sample"]["05_binning"]["threads"]
        conda: config["conda_envs"]["metalink-metabat2"]
        params:
            root = lambda wildcards: multi_tool_root(wildcards, 'metabat2'),
            work = lambda wildcards: multi_tool_root(wildcards, 'metabat2') + wildcards.sample + '_work/',
            bins = lambda wildcards: multi_tool_root(wildcards, 'metabat2') + 'bins/',
            main_env = config["conda_envs"]["metalink-main"],
            tool_env = config["conda_envs"]["metalink-metabat2"],
            extra_args = metabat2_extra_args,
        log: path + 'logs/b-sample/05_binning/m-metabat2/{group}/{sample}.log'
        benchmark: path + 'benchmarks/b-sample/05_binning/m-metabat2/{group}/{sample}.benchmark'
        shell:
            """
            rm -rf {params.root} && mkdir -p {params.work}/metabat2_bins
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool m-metabat2 --sample {wildcards.sample} --group {wildcards.group} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.work}/metabat2_bins --pattern 'bin.*.fa' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "metabat2 -i {input.ctg} -a {input.depth} -o {params.work}/metabat2_bins/bin -t {threads} --unbinned {params.extra_args}" >> {log} 2>&1
            touch {output.mk}
            """


if 'maxbin2' in multi_binning_options:
    rule b_sample_05_binning_m_maxbin2:
        input:
            ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
            preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
            depth = path + 'results/b-sample/05_binning_depth/m/{group}/merged_{sample}/depth.tsv',
        output:
            mk = path + 'markers/b-sample/05_binning/m-maxbin2/{group}/{sample}.mk',
            contig2bin = path + 'results/b-sample/05_binning/m-maxbin2/{group}/{sample}/contig2bin.tsv',
        threads: config["Params_b_sample"]["05_binning"]["threads"]
        conda: config["conda_envs"]["metalink-maxbin2"]
        params:
            root = lambda wildcards: multi_tool_root(wildcards, 'maxbin2'),
            work = lambda wildcards: multi_tool_root(wildcards, 'maxbin2') + wildcards.sample + '_work/',
            bins = lambda wildcards: multi_tool_root(wildcards, 'maxbin2') + 'bins/',
            main_env = config["conda_envs"]["metalink-main"],
            tool_env = config["conda_envs"]["metalink-maxbin2"],
            extra_args = config["Params_b_sample"].get("05_binning", {}).get("m-maxbin2_extra_args", ""),
        log: path + 'logs/b-sample/05_binning/m-maxbin2/{group}/{sample}.log'
        benchmark: path + 'benchmarks/b-sample/05_binning/m-maxbin2/{group}/{sample}.benchmark'
        shell:
            """
            rm -rf {params.root} && mkdir -p {params.work}/maxbin2_out
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py depth-format --format maxbin2 --depth {input.depth} --output-dir {params.work}/abundance --abund-list {params.work}/abund_list.txt > {log} 2>&1
            cd {params.work}
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool m-maxbin2 --sample {wildcards.sample} --group {wildcards.group} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.work}/maxbin2_out --pattern 'bin.*.fasta' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "run_MaxBin.pl -contig {input.ctg} -markerset 107 -thread {threads} -out {params.work}/maxbin2_out/bin -abund_list {params.work}/abund_list.txt {params.extra_args}" >> {log} 2>&1
            touch {output.mk}
            """


if 'concoct' in multi_binning_options and binning_depth_source == 'bam':
    rule b_sample_05_binning_m_concoct:
        input:
            ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
            preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
            bams = multi_group_bams,
        output:
            mk = path + 'markers/b-sample/05_binning/m-concoct/{group}/{sample}.mk',
            contig2bin = path + 'results/b-sample/05_binning/m-concoct/{group}/{sample}/contig2bin.tsv',
        threads: config["Params_b_sample"]["05_binning"]["threads"]
        conda: config["conda_envs"]["metalink-concoct"]
        params:
            root = lambda wildcards: multi_tool_root(wildcards, 'concoct'),
            work = lambda wildcards: multi_tool_root(wildcards, 'concoct') + wildcards.sample + '_work/',
            bins = lambda wildcards: multi_tool_root(wildcards, 'concoct') + 'bins/',
            main_env = config["conda_envs"]["metalink-main"],
            tool_env = config["conda_envs"]["metalink-concoct"],
            extra_args = config["Params_b_sample"].get("05_binning", {}).get("m-concoct_extra_args", ""),
        log: path + 'logs/b-sample/05_binning/m-concoct/{group}/{sample}.log'
        benchmark: path + 'benchmarks/b-sample/05_binning/m-concoct/{group}/{sample}.benchmark'
        shell:
            """
            rm -rf {params.root} && mkdir -p {params.work}/concoct_output {params.work}/concoct_bins
            cut_up_fasta.py {input.ctg} -c 10000 -o 0 --merge_last -b {params.work}/contigs_10K.bed > {params.work}/contigs_10K.fa 2> {log}
            for bam in {input.bams}; do
                base=$(basename "$bam")
                ln -sf "$(readlink -f "$bam")" "{params.work}/$base"
                samtools index -@ {threads} -b "{params.work}/$base"
            done
            concoct_coverage_table.py {params.work}/contigs_10K.bed {params.work}/*.bam > {params.work}/coverage_table.tsv 2>> {log}
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool m-concoct --sample {wildcards.sample} --group {wildcards.group} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.work}/concoct_bins --pattern '*.fa' --bins-dir {params.bins} --contig2bin {output.contig2bin} --no-normalize --step "concoct -t {threads} --coverage_file {params.work}/coverage_table.tsv --composition_file {params.work}/contigs_10K.fa -b {params.work}/concoct_output/ {params.extra_args}" --step "merge_cutup_clustering.py {params.work}/concoct_output/clustering_gt*.csv > {params.work}/concoct_output/clustering_merged.csv" --step "python {Dir_script_metalink}/metawrap-scripts/split_concoct_bins.py {params.work}/concoct_output/clustering_merged.csv {input.ctg} {params.work}/concoct_bins" >> {log} 2>&1
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py normalize --input-dir {params.work}/concoct_bins --pattern '*.fa' --tool m-concoct --bins-dir {params.bins} --contig2bin {output.contig2bin} >> {log} 2>&1
            touch {output.mk}
            """

elif 'concoct' in multi_binning_options:
    rule b_sample_05_binning_m_concoct:
        input:
            ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
            preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
            depth = path + 'results/b-sample/05_binning_depth/m/{group}/merged_{sample}/depth.tsv',
        output:
            mk = path + 'markers/b-sample/05_binning/m-concoct/{group}/{sample}.mk',
            contig2bin = path + 'results/b-sample/05_binning/m-concoct/{group}/{sample}/contig2bin.tsv',
        threads: config["Params_b_sample"]["05_binning"]["threads"]
        conda: config["conda_envs"]["metalink-concoct"]
        params:
            root = lambda wildcards: multi_tool_root(wildcards, 'concoct'),
            work = lambda wildcards: multi_tool_root(wildcards, 'concoct') + wildcards.sample + '_work/',
            bins = lambda wildcards: multi_tool_root(wildcards, 'concoct') + 'bins/',
            main_env = config["conda_envs"]["metalink-main"],
            tool_env = config["conda_envs"]["metalink-concoct"],
            extra_args = config["Params_b_sample"].get("05_binning", {}).get("m-concoct_extra_args", ""),
        log: path + 'logs/b-sample/05_binning/m-concoct/{group}/{sample}.log'
        benchmark: path + 'benchmarks/b-sample/05_binning/m-concoct/{group}/{sample}.benchmark'
        shell:
            """
            rm -rf {params.root} && mkdir -p {params.work}/concoct_output {params.work}/concoct_bins
            cut_up_fasta.py {input.ctg} -c 10000 -o 0 --merge_last -b {params.work}/contigs_10K.bed > {params.work}/contigs_10K.fa 2> {log}
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py depth-format --format concoct --depth {input.depth} --output {params.work}/coverage_table.tsv --bed {params.work}/contigs_10K.bed >> {log} 2>&1
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool m-concoct --sample {wildcards.sample} --group {wildcards.group} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.work}/concoct_bins --pattern '*.fa' --bins-dir {params.bins} --contig2bin {output.contig2bin} --no-normalize --step "concoct -t {threads} --coverage_file {params.work}/coverage_table.tsv --composition_file {params.work}/contigs_10K.fa -b {params.work}/concoct_output/ {params.extra_args}" --step "merge_cutup_clustering.py {params.work}/concoct_output/clustering_gt*.csv > {params.work}/concoct_output/clustering_merged.csv" --step "python {Dir_script_metalink}/metawrap-scripts/split_concoct_bins.py {params.work}/concoct_output/clustering_merged.csv {input.ctg} {params.work}/concoct_bins" >> {log} 2>&1
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py normalize --input-dir {params.work}/concoct_bins --pattern '*.fa' --tool m-concoct --bins-dir {params.bins} --contig2bin {output.contig2bin} >> {log} 2>&1
            touch {output.mk}
            """


if 'metabinner' in multi_binning_options:
    rule b_sample_05_binning_m_metabinner:
        input:
            ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
            preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
            depth = path + 'results/b-sample/05_binning_depth/m/{group}/merged_{sample}/depth.tsv',
        output:
            mk = path + 'markers/b-sample/05_binning/m-metabinner/{group}/{sample}.mk',
            contig2bin = path + 'results/b-sample/05_binning/m-metabinner/{group}/{sample}/contig2bin.tsv',
        threads: config["Params_b_sample"]["05_binning"]["threads"]
        conda: config["conda_envs"]["metalink-metabinner"]
        params:
            root = lambda wildcards: multi_tool_root(wildcards, 'metabinner'),
            work = lambda wildcards: multi_tool_root(wildcards, 'metabinner') + wildcards.sample + '_work/',
            final = lambda wildcards: multi_tool_root(wildcards, 'metabinner') + wildcards.sample + '_work/metabinner_res/ensemble_res/greedy_cont_weight_3_mincomp_50.0_maxcont_15.0_bins/ensemble_3logtrans/addrefined2and3comps/greedy_cont_weight_3_mincomp_50.0_maxcont_15.0_bins/',
            bins = lambda wildcards: multi_tool_root(wildcards, 'metabinner') + 'bins/',
            main_env = config["conda_envs"]["metalink-main"],
            tool_env = config["conda_envs"]["metalink-metabinner"],
            min_contig_length = metabinner_min_contig_length,
            kmer_length = metabinner_kmer_length,
            extra_args = metabinner_run_extra_args,
        log: path + 'logs/b-sample/05_binning/m-metabinner/{group}/{sample}.log'
        benchmark: path + 'benchmarks/b-sample/05_binning/m-metabinner/{group}/{sample}.benchmark'
        shell:
            """
            rm -rf {params.root} && mkdir -p {params.work}
            ln -sf $(readlink -f {input.ctg}) {params.work}/assembly.fna
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py depth-format --format metabinner --depth {input.depth} --output {params.work}/coverage_profile.tsv --min-length {params.min_contig_length} > {log} 2>&1
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool m-metabinner --sample {wildcards.sample} --group {wildcards.group} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.final} --pattern '*.fna' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "python $(dirname $(which run_metabinner.sh))/gen_kmer.py {params.work}/assembly.fna {params.min_contig_length} {params.kmer_length}" --step "bash $(dirname $(which run_metabinner.sh))/run_metabinner.sh -a {params.work}/assembly.fna -o {params.work} -d {params.work}/coverage_profile.tsv -k {params.work}/assembly_kmer_{params.kmer_length}_f{params.min_contig_length}.csv -p $(dirname $(which run_metabinner.sh)) -t {threads} {params.extra_args}" >> {log} 2>&1
            touch {output.mk}
            """


if 'vamb' in multi_binning_options:
    rule b_sample_05_binning_m_vamb:
        input:
            ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
            preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
            depth = path + 'results/b-sample/05_binning_depth/m/{group}/merged_{sample}/depth.tsv',
        output:
            mk = path + 'markers/b-sample/05_binning/m-vamb/{group}/{sample}.mk',
            contig2bin = path + 'results/b-sample/05_binning/m-vamb/{group}/{sample}/contig2bin.tsv',
        threads: config["Params_b_sample"]["05_binning"]["threads"]
        conda: config["conda_envs"]["metalink-vamb"]
        params:
            root = lambda wildcards: multi_tool_root(wildcards, 'vamb'),
            work = lambda wildcards: multi_tool_root(wildcards, 'vamb') + wildcards.sample + '_work/',
            final = lambda wildcards: multi_tool_root(wildcards, 'vamb') + wildcards.sample + '_work/vamb/bins/',
            bins = lambda wildcards: multi_tool_root(wildcards, 'vamb') + 'bins/',
            main_env = config["conda_envs"]["metalink-main"],
            tool_env = config["conda_envs"]["metalink-vamb"],
            extra_args = vamb_extra_args,
        log: path + 'logs/b-sample/05_binning/m-vamb/{group}/{sample}.log'
        benchmark: path + 'benchmarks/b-sample/05_binning/m-vamb/{group}/{sample}.benchmark'
        shell:
            """
            rm -rf {params.root} && mkdir -p {params.work}
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py depth-format --format vamb --depth {input.depth} --output {params.work}/abundance.tsv > {log} 2>&1
            awk -F'\t' 'NR > 1 {{print $1}}' {input.depth} > {params.work}/depth_contigs.txt
            conda run -n {params.main_env} seqkit grep -f {params.work}/depth_contigs.txt {input.ctg} > {params.work}/contigs.depth_matched.fna 2>> {log}
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool m-vamb --sample {wildcards.sample} --group {wildcards.group} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.final} --pattern '*.fna' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "vamb bin default -p {threads} --outdir {params.work}/vamb --fasta {params.work}/contigs.depth_matched.fna --abundance_tsv {params.work}/abundance.tsv {params.extra_args}" >> {log} 2>&1
            touch {output.mk}
            """


if binning_depth_source == 'bam':
    if 'comebin' in multi_binning_options:
        rule b_sample_05_binning_m_comebin:
            input:
                ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
                preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
                bams = multi_group_bams,
            output:
                mk = path + 'markers/b-sample/05_binning/m-comebin/{group}/{sample}.mk',
                contig2bin = path + 'results/b-sample/05_binning/m-comebin/{group}/{sample}/contig2bin.tsv',
            threads: config["Params_b_sample"]["05_binning"]["threads"]
            conda: config["conda_envs"]["metalink-comebin"]
            params:
                root = lambda wildcards: multi_tool_root(wildcards, 'comebin'),
                work = lambda wildcards: multi_tool_root(wildcards, 'comebin') + wildcards.sample + '_work/',
                final = lambda wildcards: multi_tool_root(wildcards, 'comebin') + wildcards.sample + '_work/comebin_res/comebin_res_bins/',
                bins = lambda wildcards: multi_tool_root(wildcards, 'comebin') + 'bins/',
                main_env = config["conda_envs"]["metalink-main"],
                tool_env = config["conda_envs"]["metalink-comebin"],
                extra_args = comebin_extra_args,
            log: path + 'logs/b-sample/05_binning/m-comebin/{group}/{sample}.log'
            benchmark: path + 'benchmarks/b-sample/05_binning/m-comebin/{group}/{sample}.benchmark'
            shell:
                r"""
                rm -rf {params.root} && mkdir -p {params.work}/bam
                for bam in {input.bams}; do ln -sf $(readlink -f "$bam") {params.work}/bam/$(basename "$bam"); done
                conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool m-comebin --sample {wildcards.sample} --group {wildcards.group} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.final} --pattern '*.fa' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "run_comebin.sh -t {threads} -a {input.ctg} -p {params.work}/bam/ -o {params.work} {params.extra_args}" >> {log} 2>&1
                touch {output.mk}
                """

    if 'metadecoder' in multi_binning_options:
        rule b_sample_05_binning_m_metadecoder:
            input:
                ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
                preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
                bams = multi_group_bams,
            output:
                mk = path + 'markers/b-sample/05_binning/m-metadecoder/{group}/{sample}.mk',
                contig2bin = path + 'results/b-sample/05_binning/m-metadecoder/{group}/{sample}/contig2bin.tsv',
            threads: config["Params_b_sample"]["05_binning"]["threads"]
            conda: config["conda_envs"]["metalink-metadecoder"]
            params:
                root = lambda wildcards: multi_tool_root(wildcards, 'metadecoder'),
                work = lambda wildcards: multi_tool_root(wildcards, 'metadecoder') + wildcards.sample + '_work/',
                bins = lambda wildcards: multi_tool_root(wildcards, 'metadecoder') + 'bins/',
                main_env = config["conda_envs"]["metalink-main"],
                tool_env = config["conda_envs"]["metalink-metadecoder"],
                extra_args = metadecoder_extra_args,
            log: path + 'logs/b-sample/05_binning/m-metadecoder/{group}/{sample}.log'
            benchmark: path + 'benchmarks/b-sample/05_binning/m-metadecoder/{group}/{sample}.benchmark'
            shell:
                r"""
                rm -rf {params.root} && mkdir -p {params.work}/bam
                for bam in {input.bams}; do ln -sf $(readlink -f "$bam") {params.work}/bam/$(basename "$bam"); done
                cd {params.work}
                conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool m-metadecoder --sample {wildcards.sample} --group {wildcards.group} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.work} --pattern 'metadecoder.*.fasta' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "metadecoder coverage -b {params.work}/bam/*.bam -o {params.work}/metadecoder.coverage" --step "metadecoder seed --threads {threads} -f {input.ctg} -o {params.work}/metadecoder.seed" --step "metadecoder cluster -f {input.ctg} -c {params.work}/metadecoder.coverage -s {params.work}/metadecoder.seed -o {params.work}/metadecoder {params.extra_args}" >> {log} 2>&1
                touch {output.mk}
                """

    if 'metacat' in multi_binning_options:
        rule b_sample_05_binning_m_metacat:
            input:
                ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
                preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
                bams = multi_group_bams,
            output:
                mk = path + 'markers/b-sample/05_binning/m-metacat/{group}/{sample}.mk',
                contig2bin = path + 'results/b-sample/05_binning/m-metacat/{group}/{sample}/contig2bin.tsv',
            threads: config["Params_b_sample"]["05_binning"]["threads"]
            conda: config["conda_envs"]["metalink-metacat"]
            params:
                root = lambda wildcards: multi_tool_root(wildcards, 'metacat'),
                work = lambda wildcards: multi_tool_root(wildcards, 'metacat') + wildcards.sample + '_work/',
                bins = lambda wildcards: multi_tool_root(wildcards, 'metacat') + 'bins/',
                main_env = config["conda_envs"]["metalink-main"],
                tool_env = config["conda_envs"]["metalink-metacat"],
                extra_args = config["Params_b_sample"].get("05_binning", {}).get("m-metacat_extra_args", ""),
            log: path + 'logs/b-sample/05_binning/m-metacat/{group}/{sample}.log'
            benchmark: path + 'benchmarks/b-sample/05_binning/m-metacat/{group}/{sample}.benchmark'
            shell:
                r"""
                rm -rf {params.root} && mkdir -p {params.work}/bam
                for bam in {input.bams}; do ln -sf $(readlink -f "$bam") {params.work}/bam/$(basename "$bam"); done
                conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool m-metacat --sample {wildcards.sample} --group {wildcards.group} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.work} --pattern 'metacat*.fasta' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "MetaCAT coverage -tc {threads} -b {params.work}/bam/*.bam -o {params.work}/metacat.coverage" --step "MetaCAT seed -t {threads} -f {input.ctg} -o {params.work}/metacat.seed --temp {params.work}" --step "MetaCAT cluster -t {threads} -f {input.ctg} -c {params.work}/metacat.coverage -s {params.work}/metacat.seed -o {params.work}/metacat {params.extra_args}" >> {log} 2>&1
                touch {output.mk}
                """

    if 'semibin2' in multi_binning_options:
        rule b_sample_05_binning_m_semibin2:
            input:
                ctg = path + 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna',
                preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
                bams = multi_group_bams,
            output:
                mk = path + 'markers/b-sample/05_binning/m-semibin2/{group}/{sample}.mk',
                contig2bin = path + 'results/b-sample/05_binning/m-semibin2/{group}/{sample}/contig2bin.tsv',
            threads: config["Params_b_sample"]["05_binning"]["threads"]
            conda: config["conda_envs"]["metalink-semibin2"]
            params:
                root = lambda wildcards: multi_tool_root(wildcards, 'semibin2'),
                work = lambda wildcards: multi_tool_root(wildcards, 'semibin2') + wildcards.sample + '_work/',
                final = lambda wildcards: multi_tool_root(wildcards, 'semibin2') + wildcards.sample + '_work/output_bins/',
                bins = lambda wildcards: multi_tool_root(wildcards, 'semibin2') + 'bins/',
                tmp = lambda wildcards: multi_tool_root(wildcards, 'semibin2') + 'tmp/',
                main_env = config["conda_envs"]["metalink-main"],
                tool_env = config["conda_envs"]["metalink-semibin2"],
                extra_args = config["Params_b_sample"].get("05_binning", {}).get("m-semibin2_extra_args", ""),
            log: path + 'logs/b-sample/05_binning/m-semibin2/{group}/{sample}.log'
            benchmark: path + 'benchmarks/b-sample/05_binning/m-semibin2/{group}/{sample}.benchmark'
            shell:
                """
                rm -rf {params.root} && mkdir -p {params.work}
                conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool m-semibin2 --sample {wildcards.sample} --group {wildcards.group} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.final} --pattern '*.fa.gz' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "SemiBin2 single_easy_bin --threads {threads} -i {input.ctg} -b {input.bams} -o {params.work} --tmpdir {params.tmp} {params.extra_args}" >> {log} 2>&1
                touch {output.mk}
                """
else:
    if 'semibin2' in multi_binning_options:
        rule b_sample_05_binning_m_semibin2_split:
            input:
                ctg = path + 'results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa',
            output:
                split = path + 'results/b-sample/05_binning_depth/m-semibin2/{sample}/split/split_contigs.fna.gz',
            threads: 1
            conda: config["conda_envs"]["metalink-semibin2"]
            params:
                out = path + 'results/b-sample/05_binning_depth/m-semibin2/{sample}/split/',
            log: path + 'logs/b-sample/05_binning_depth/m-semibin2/{sample}/split.log'
            shell:
                """
                rm -rf {params.out} && mkdir -p {params.out}
                SemiBin2 split_contigs -i {input.ctg} -o {params.out} -m {multi_min_contig_length} > {log} 2>&1
                """

        rule b_sample_05_binning_m_semibin2_aemb:
            input:
                reads = lambda wildcards: multi_reads(wildcards.read_sample),
                split = path + 'results/b-sample/05_binning_depth/m-semibin2/{sample}/split/split_contigs.fna.gz',
            output:
                aemb = path + 'results/b-sample/05_binning_depth/m-semibin2/{sample}/{read_sample}.aemb.tsv',
            threads: config["Params_b_sample"]["05_binning_depth"]["threads"]
            conda: config["conda_envs"]["metalink-main"]
            params:
                extra_args = multi_aemb_extra_args,
            log: path + 'logs/b-sample/05_binning_depth/m-semibin2/{sample}/{read_sample}.aemb.log'
            shell:
                """
                strobealign --aemb -t {threads} {params.extra_args} {input.split} {input.reads} > {output.aemb} 2> {log}
                """

        rule b_sample_05_binning_m_semibin2:
            input:
                ctg = path + 'results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa',
                preflight = path + 'results/b-sample/05_binning_preflight/{sample}.tsv',
                abundances = multi_group_aemb,
            output:
                mk = path + 'markers/b-sample/05_binning/m-semibin2/{group}/{sample}.mk',
                contig2bin = path + 'results/b-sample/05_binning/m-semibin2/{group}/{sample}/contig2bin.tsv',
            threads: config["Params_b_sample"]["05_binning"]["threads"]
            conda: config["conda_envs"]["metalink-semibin2"]
            params:
                root = lambda wildcards: multi_tool_root(wildcards, 'semibin2'),
                work = lambda wildcards: multi_tool_root(wildcards, 'semibin2') + wildcards.sample + '_work/',
                final = lambda wildcards: multi_tool_root(wildcards, 'semibin2') + wildcards.sample + '_work/output_bins/',
                bins = lambda wildcards: multi_tool_root(wildcards, 'semibin2') + 'bins/',
                tmp = lambda wildcards: multi_tool_root(wildcards, 'semibin2') + 'tmp/',
                main_env = config["conda_envs"]["metalink-main"],
                tool_env = config["conda_envs"]["metalink-semibin2"],
                extra_args = config["Params_b_sample"].get("05_binning", {}).get("m-semibin2_extra_args", ""),
            log: path + 'logs/b-sample/05_binning/m-semibin2/{group}/{sample}.log'
            benchmark: path + 'benchmarks/b-sample/05_binning/m-semibin2/{group}/{sample}.benchmark'
            shell:
                """
                rm -rf {params.root} && mkdir -p {params.work}
                conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool m-semibin2 --sample {wildcards.sample} --group {wildcards.group} --preflight {input.preflight} --status {params.root}/status.tsv --log {log} --input-dir {params.final} --pattern '*.fa.gz' --bins-dir {params.bins} --contig2bin {output.contig2bin} --step "SemiBin2 single_easy_bin --threads {threads} -i {input.ctg} -a {input.abundances} -o {params.work} --tmpdir {params.tmp} {params.extra_args}" >> {log} 2>&1
                touch {output.mk}
                """


if contig_concatenated_binning_options:
    rule b_sample_05_binning_c_concat:
        input:
            fasta = lambda wildcards: [path + 'results/b-sample/03_assembly_filter/{0}/{0}.assembly_filter.fa'.format(sample)
                                       for sample in BINNING_GROUPS[wildcards.group]],
        output:
            ctg = path + 'results/b-sample/03_index/c/{group}/concat.fna',
        threads: 1
        conda: config["conda_envs"]["metalink-main"]
        params:
            samples = lambda wildcards: BINNING_GROUPS[wildcards.group],
        log: path + 'logs/b-sample/03_index/c/{group}/concat.log'
        shell:
            """
            python {Dir_script_metalink}/binning_utils.py concat-fasta --fasta {input.fasta} --samples {params.samples} --output {output.ctg} > {log} 2>&1
            """

    rule b_sample_05_binning_c_preflight:
        input:
            ctg = path + 'results/b-sample/03_index/c/{group}/concat.fna',
        output:
            stats = path + 'results/b-sample/05_binning_preflight/c/{group}.tsv',
        threads: 1
        conda: config["conda_envs"]["metalink-main"]
        log: path + 'logs/b-sample/05_binning_preflight/c/{group}.log'
        shell:
            """
            python {Dir_script_metalink}/binning_utils.py preflight --fasta {input.ctg} --output {output.stats} > {log} 2>&1
            """


    if binning_depth_source == 'bam':
        rule b_sample_05_binning_c_index:
            input:
                ctg = path + 'results/b-sample/03_index/c/{group}/concat.fna',
            output:
                mk = path + 'markers/b-sample/03_index/c/index/' + base_sample_mapping_method + '/{group}.mk',
            threads: config["Params_b_sample"]["03_mapping"]["threads"]
            conda: config["conda_envs"]["metalink-main"]
            params:
                method = base_sample_mapping_method,
                prefix = path + 'results/b-sample/03_index/c/{group}/index/' + base_sample_mapping_method + '/concat',
                reads = lambda wildcards: [multi_reads(sample)[0] for sample in BINNING_GROUPS[wildcards.group]],
            log: path + 'logs/b-sample/03_index/c/index/' + base_sample_mapping_method + '/{group}.log'
            shell:
                r"""
                mkdir -p $(dirname {params.prefix})
                if [ "{params.method}" = "minibwa" ]; then
                    minibwa index {input.ctg} {params.prefix} -t {threads} > {log} 2>&1
                elif [ "{params.method}" = "bwamem" ]; then
                    bwa index -p {params.prefix} {input.ctg} > {log} 2>&1
                elif [ "{params.method}" = "bwamem2" ]; then
                    bwa-mem2 index -p {params.prefix} {input.ctg} > {log} 2>&1
                elif [ "{params.method}" = "strobealign" ]; then
                    : > {log}
                    for fq in {params.reads}; do
                        Length=$(seqkit head -n 1000 "$fq" | seqkit fx2tab -l | cut -f 2 | awk '{{if (length > max) max = length}} END {{print max}}')
                        if   (( Length <= 70 )); then L=50; elif (( Length <= 90 )); then L=75; elif (( Length <= 110 )); then L=100; elif (( Length <= 135 )); then L=125; elif (( Length <= 175 )); then L=150; elif (( Length <= 375 )); then L=250; else L=400; fi
                        echo "$L"
                    done | sort -nu | while read -r L; do
                        strobealign --create-index -t {threads} -r "$L" {input.ctg} >> {log} 2>&1
                    done
                else
                    echo "Unsupported native mapping method: {params.method}" > {log}
                    exit 1
                fi
                touch {output.mk}
                """

        rule b_sample_05_binning_c_mapping:
            input:
                reads = lambda wildcards: multi_reads(wildcards.sample),
                mk = path + 'markers/b-sample/03_index/c/index/' + base_sample_mapping_method + '/{group}.mk',
                ctg = path + 'results/b-sample/03_index/c/{group}/concat.fna',
            output:
                bam = multi_bam_output(path + 'results/b-sample/03_mapping/c/' + base_sample_mapping_method + '/{group}/{sample}.bam'),
            threads: config["Params_b_sample"]["03_mapping"]["threads"]
            conda: config["conda_envs"]["metalink-main"]
            params:
                method = base_sample_mapping_method,
                prefix = path + 'results/b-sample/03_index/c/{group}/index/' + base_sample_mapping_method + '/concat',
                sort_mem = config["Params_b_sample"]["03_mapping"].get("samtools_sort_mem", "768M"),
                extra_args = config["Params_b_sample"]["03_mapping"].get("extra_args", ""),
            log: path + 'logs/b-sample/03_mapping/c/' + base_sample_mapping_method + '/{group}/{sample}.log'
            shell:
                r"""
                if [ "{params.method}" = "minibwa" ]; then
                    minibwa map -t {threads} {params.extra_args} {params.prefix} {input.reads} 2> {log} | samtools view -bS -h -@ {threads} 2>> {log} | samtools sort -@ {threads} -m {params.sort_mem} -o {output.bam} 2>> {log}
                elif [ "{params.method}" = "bwamem" ]; then
                    bwa mem -t {threads} {params.extra_args} {params.prefix} {input.reads} 2> {log} | samtools view -bS -h -@ {threads} 2>> {log} | samtools sort -@ {threads} -m {params.sort_mem} -o {output.bam} 2>> {log}
                elif [ "{params.method}" = "bwamem2" ]; then
                    bwa-mem2 mem -t {threads} {params.extra_args} {params.prefix} {input.reads} 2> {log} | samtools view -bS -h -@ {threads} 2>> {log} | samtools sort -@ {threads} -m {params.sort_mem} -o {output.bam} 2>> {log}
                elif [ "{params.method}" = "strobealign" ]; then
                    Length=$(seqkit head -n 1000 {input.reads[0]} | seqkit fx2tab -l | cut -f 2 | awk '{{if (length > max) max = length}} END {{print max}}')
                    if   (( Length <= 70 )); then L=50; elif (( Length <= 90 )); then L=75; elif (( Length <= 110 )); then L=100; elif (( Length <= 135 )); then L=125; elif (( Length <= 175 )); then L=150; elif (( Length <= 375 )); then L=250; else L=400; fi
                    strobealign --use-index -t {threads} -r "$L" {params.extra_args} {input.ctg} {input.reads} 2> {log} | samtools sort -@ {threads} -m {params.sort_mem} -o {output.bam} 2>> {log}
                else
                    echo "Unsupported native mapping method: {params.method}" > {log}
                    exit 1
                fi
                """

        rule b_sample_05_binning_c_depth:
            input:
                bam = path + 'results/b-sample/03_mapping/c/' + base_sample_mapping_method + '/{group}/{sample}.bam',
                ctg = path + 'results/b-sample/03_index/c/{group}/concat.fna',
            output:
                depth = path + 'results/b-sample/05_binning_depth/c/{group}/{sample}.tsv',
            threads: config["Params_b_sample"]["05_binning_depth"]["threads"]
            conda: config["conda_envs"]["metalink-main"]
            params:
                sample = '{sample}.bam',
                tmp = path + 'results/b-sample/05_binning_depth/c/{group}/{sample}.coverm.tmp',
                method = config["Params_b_sample"]["05_binning_depth"]["method"],
                min_read_percent_identity = config["Params_b_sample"]["05_binning_depth"]["min_read_percent_identity"],
                min_read_aligned_length = config["Params_b_sample"]["05_binning_depth"]["min_read_aligned_length"],
                contig_end_exclusion = config["Params_b_sample"]["05_binning_depth"]["contig_end_exclusion"],
            log: path + 'logs/b-sample/05_binning_depth/c/{group}/{sample}.log'
            shell:
                r"""
                COVERM_EXIT=0
                coverm contig --bam-files {input.bam} --threads {threads} --methods {params.method} length variance \
                    --min-read-percent-identity {params.min_read_percent_identity} --min-read-aligned-length {params.min_read_aligned_length} \
                    --contig-end-exclusion {params.contig_end_exclusion} --output-format dense --output-file {params.tmp} > {log} 2>&1 || COVERM_EXIT=$?
                if [ "$COVERM_EXIT" -ne 0 ]; then
                    if grep -q "no found reference sequences" {log}; then
                        seqkit fx2tab -l -n -i -H -j {threads} {input.ctg} | awk -F'\t' -v min_len={multi_min_contig_length} 'BEGIN {{OFS="\t"; print "contigName", "contigLen", "totalAvgDepth"}} $2 ~ /^[0-9]+$/ && $2 >= min_len {{print $1, 0, $2, 0}}' > {params.tmp}
                    else
                        exit "$COVERM_EXIT"
                    fi
                fi
                awk -F'\t' -v sample="{params.sample}" -v min_len={multi_min_contig_length} 'BEGIN {{OFS="\t"; print "contigName", "contigLen", "totalAvgDepth", sample, sample "-var"}} NR == 1 && $1 == "contigName" {{next}} $3 ~ /^[0-9]+$/ && $3 >= min_len {{print $1, $3, $2, $2, $4}}' {params.tmp} > {output.depth}
                rm -f {params.tmp}
                """
    else:
        rule b_sample_05_binning_c_aemb:
            input:
                reads = lambda wildcards: multi_reads(wildcards.sample),
                ctg = path + 'results/b-sample/03_index/c/{group}/concat.fna',
            output:
                aemb = path + 'results/b-sample/03_mapping/c/strobealign_aemb/{group}/{sample}.tsv',
            threads: config["Params_b_sample"]["05_binning_depth"]["threads"]
            conda: config["conda_envs"]["metalink-main"]
            params:
                extra_args = multi_aemb_extra_args,
            log: path + 'logs/b-sample/03_mapping/c/strobealign_aemb/{group}/{sample}.log'
            shell:
                """
                strobealign --aemb -t {threads} {params.extra_args} {input.ctg} {input.reads} > {output.aemb} 2> {log}
                """

        rule b_sample_05_binning_c_depth:
            input:
                aemb = path + 'results/b-sample/03_mapping/c/strobealign_aemb/{group}/{sample}.tsv',
                ctg = path + 'results/b-sample/03_index/c/{group}/concat.fna',
            output:
                depth = path + 'results/b-sample/05_binning_depth/c/{group}/{sample}.tsv',
            threads: 1
            conda: config["conda_envs"]["metalink-main"]
            params:
                sample = '{sample}.bam',
            log: path + 'logs/b-sample/05_binning_depth/c/{group}/{sample}.log'
            shell:
                """
                python {Dir_script_metalink}/binning_utils.py aemb-depth --fasta {input.ctg} --aemb {input.aemb} --sample {params.sample} --min-length {multi_min_contig_length} --output {output.depth} > {log} 2>&1
                """

    rule b_sample_05_binning_c_depth_merge:
        input:
            depths = lambda wildcards: [path + 'results/b-sample/05_binning_depth/c/{}/{}.tsv'.format(wildcards.group, sample)
                                        for sample in BINNING_GROUPS[wildcards.group]],
        output:
            depth = path + 'results/b-sample/05_binning_depth/c/{group}/merged/depth.tsv',
        threads: 1
        conda: config["conda_envs"]["metalink-main"]
        log: path + 'logs/b-sample/05_binning_depth/c/{group}/combined.log'
        shell:
            """
            python {Dir_script_metalink}/binning_utils.py depth-merge --depth {input.depths} --output {output.depth} > {log} 2>&1
            """


if 'vamb' in contig_concatenated_binning_options:
    rule b_sample_05_binning_c_vamb:
        input:
            ctg = path + 'results/b-sample/03_index/c/{group}/concat.fna',
            preflight = path + 'results/b-sample/05_binning_preflight/c/{group}.tsv',
            depth = path + 'results/b-sample/05_binning_depth/c/{group}/merged/depth.tsv',
        output:
            mk = path + 'markers/b-sample/05_binning/c-vamb/{group}.mk',
        threads: config["Params_b_sample"]["05_binning"]["threads"]
        conda: config["conda_envs"]["metalink-vamb"]
        params:
            root = path + 'results/b-sample/05_binning/c-vamb/{group}/{group}_work/',
            status = path + 'results/b-sample/05_binning/c-vamb/{group}/status.tsv',
            main_env = config["conda_envs"]["metalink-main"],
            tool_env = config["conda_envs"]["metalink-vamb"],
            extra_args = contig_concatenated_vamb_extra_args,
        log: path + 'logs/b-sample/05_binning/c-vamb/{group}.log'
        shell:
            """
            rm -rf {params.root} && mkdir -p {params.root}
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py depth-format --format vamb --depth {input.depth} --output {params.root}/abundance.tsv > {log} 2>&1
            awk -F'\t' 'NR > 1 {{print $1}}' {input.depth} > {params.root}/depth_contigs.txt
            conda run -n {params.main_env} seqkit grep -f {params.root}/depth_contigs.txt {input.ctg} > {params.root}/contigs.depth_matched.fna 2>> {log}
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool c-vamb --sample {wildcards.group} --group {wildcards.group} --preflight {input.preflight} --status {params.status} --log {log} --input-dir {params.root}/vamb/bins --pattern '*.fna' --no-normalize --step "vamb bin default -p {threads} -o=--- --outdir {params.root}/vamb --fasta {params.root}/contigs.depth_matched.fna --abundance_tsv {params.root}/abundance.tsv {params.extra_args}" >> {log} 2>&1
            touch {output.mk}
            """

    rule b_sample_05_binning_c_vamb_normalize:
        input:
            mk = path + 'markers/b-sample/05_binning/c-vamb/{group}.mk',
        output:
            mk = path + 'markers/b-sample/05_binning/c-vamb/{group}/{sample}.mk',
            contig2bin = path + 'results/b-sample/05_binning/c-vamb/{group}/{sample}/contig2bin.tsv',
        threads: 1
        conda: config["conda_envs"]["metalink-main"]
        params:
            root = lambda wildcards: contig_concatenated_tool_root(wildcards, 'vamb'),
            source = path + 'results/b-sample/05_binning/c-vamb/{group}/{group}_work/vamb/bins/',
            pattern = '{sample}---*.fna',
            bins = lambda wildcards: contig_concatenated_tool_root(wildcards, 'vamb') + 'bins/',
            strip_prefix = '{sample}---',
        log: path + 'logs/b-sample/05_binning/c-vamb/{group}/{sample}.normalize.log'
        shell:
            """
            rm -rf {params.root} && mkdir -p {params.root}
            python {Dir_script_metalink}/binning_utils.py normalize --input-dir {params.source} --pattern '{params.pattern}' --tool c-vamb --bins-dir {params.bins} --contig2bin {output.contig2bin} --strip-prefix '{params.strip_prefix}' > {log} 2>&1
            touch {output.mk}
            """


if 'semibin2' in contig_concatenated_binning_options and binning_depth_source == 'bam':
    rule b_sample_05_binning_c_semibin2:
        input:
            ctg = path + 'results/b-sample/03_index/c/{group}/concat.fna',
            preflight = path + 'results/b-sample/05_binning_preflight/c/{group}.tsv',
            bams = contig_concatenated_group_bams,
        output:
            mk = path + 'markers/b-sample/05_binning/c-semibin2/{group}.mk',
        threads: config["Params_b_sample"]["05_binning"]["threads"]
        conda: config["conda_envs"]["metalink-semibin2"]
        params:
            root = path + 'results/b-sample/05_binning/c-semibin2/{group}/{group}_work/',
            status = path + 'results/b-sample/05_binning/c-semibin2/{group}/status.tsv',
            main_env = config["conda_envs"]["metalink-main"],
            tool_env = config["conda_envs"]["metalink-semibin2"],
            tmp = path + 'results/b-sample/05_binning/c-semibin2/{group}/tmp/',
            extra_args = config["Params_b_sample"].get("05_binning", {}).get("c-semibin2_extra_args", ""),
        log: path + 'logs/b-sample/05_binning/c-semibin2/{group}.log'
        shell:
            """
            rm -rf {params.root} {params.tmp} && mkdir -p {params.root}
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool c-semibin2 --sample {wildcards.group} --group {wildcards.group} --preflight {input.preflight} --status {params.status} --log {log} --input-dir {params.root}/samples --pattern '*/output_bins/*.fa.gz' --no-normalize --step "SemiBin2 multi_easy_bin --threads {threads} -i {input.ctg} -b {input.bams} -o {params.root} -s=--- --tmpdir {params.tmp} {params.extra_args}" >> {log} 2>&1
            touch {output.mk}
            """


if 'semibin2' in contig_concatenated_binning_options and binning_depth_source != 'bam':
    rule b_sample_05_binning_c_semibin2_split:
        input:
            ctg = path + 'results/b-sample/03_index/c/{group}/concat.fna',
        output:
            split = path + 'results/b-sample/05_binning_depth/c-semibin2/{group}/split/split_contigs.fna.gz',
        threads: 1
        conda: config["conda_envs"]["metalink-semibin2"]
        params:
            out = path + 'results/b-sample/05_binning_depth/c-semibin2/{group}/split/',
        log: path + 'logs/b-sample/05_binning_depth/c-semibin2/{group}/split.log'
        shell:
            """
            rm -rf {params.out} && mkdir -p {params.out}
            SemiBin2 split_contigs -i {input.ctg} -o {params.out} -m {multi_min_contig_length} > {log} 2>&1
            """

    rule b_sample_05_binning_c_semibin2_aemb:
        input:
            reads = lambda wildcards: multi_reads(wildcards.sample),
            split = path + 'results/b-sample/05_binning_depth/c-semibin2/{group}/split/split_contigs.fna.gz',
        output:
            aemb = path + 'results/b-sample/05_binning_depth/c-semibin2/{group}/{sample}.aemb.tsv',
        threads: config["Params_b_sample"]["05_binning_depth"]["threads"]
        conda: config["conda_envs"]["metalink-main"]
        params:
            extra_args = multi_aemb_extra_args,
        log: path + 'logs/b-sample/05_binning_depth/c-semibin2/{group}/{sample}.aemb.log'
        shell:
            """
            strobealign --aemb -t {threads} {params.extra_args} {input.split} {input.reads} > {output.aemb} 2> {log}
            """

    rule b_sample_05_binning_c_semibin2:
        input:
            ctg = path + 'results/b-sample/03_index/c/{group}/concat.fna',
            preflight = path + 'results/b-sample/05_binning_preflight/c/{group}.tsv',
            abundances = contig_concatenated_group_aemb,
        output:
            mk = path + 'markers/b-sample/05_binning/c-semibin2/{group}.mk',
        threads: config["Params_b_sample"]["05_binning"]["threads"]
        conda: config["conda_envs"]["metalink-semibin2"]
        params:
            root = path + 'results/b-sample/05_binning/c-semibin2/{group}/{group}_work/',
            status = path + 'results/b-sample/05_binning/c-semibin2/{group}/status.tsv',
            main_env = config["conda_envs"]["metalink-main"],
            tool_env = config["conda_envs"]["metalink-semibin2"],
            tmp = path + 'results/b-sample/05_binning/c-semibin2/{group}/tmp/',
            extra_args = config["Params_b_sample"].get("05_binning", {}).get("c-semibin2_extra_args", ""),
        log: path + 'logs/b-sample/05_binning/c-semibin2/{group}.log'
        shell:
            """
            rm -rf {params.root} {params.tmp} && mkdir -p {params.root}
            conda run -n {params.main_env} python {Dir_script_metalink}/binning_utils.py run-binner --tool-env {params.tool_env} --tool c-semibin2 --sample {wildcards.group} --group {wildcards.group} --preflight {input.preflight} --status {params.status} --log {log} --input-dir {params.root}/samples --pattern '*/output_bins/*.fa.gz' --no-normalize --step "SemiBin2 multi_easy_bin --threads {threads} -i {input.ctg} -a {input.abundances} -o {params.root} -s=--- --tmpdir {params.tmp} {params.extra_args}" >> {log} 2>&1
            touch {output.mk}
            """


if 'semibin2' in contig_concatenated_binning_options:
    rule b_sample_05_binning_c_semibin2_normalize:
        input:
            mk = path + 'markers/b-sample/05_binning/c-semibin2/{group}.mk',
        output:
            mk = path + 'markers/b-sample/05_binning/c-semibin2/{group}/{sample}.mk',
            contig2bin = path + 'results/b-sample/05_binning/c-semibin2/{group}/{sample}/contig2bin.tsv',
        threads: 1
        conda: config["conda_envs"]["metalink-main"]
        params:
            root = lambda wildcards: contig_concatenated_tool_root(wildcards, 'semibin2'),
            source = path + 'results/b-sample/05_binning/c-semibin2/{group}/{group}_work/samples/{sample}/output_bins/',
            bins = lambda wildcards: contig_concatenated_tool_root(wildcards, 'semibin2') + 'bins/',
        log: path + 'logs/b-sample/05_binning/c-semibin2/{group}/{sample}.normalize.log'
        shell:
            """
            rm -rf {params.root} && mkdir -p {params.root}
            python {Dir_script_metalink}/binning_utils.py normalize --input-dir {params.source} --pattern '*.fa.gz' --tool c-semibin2 --bins-dir {params.bins} --contig2bin {output.contig2bin} > {log} 2>&1
            touch {output.mk}
            """


if contig_concatenated_binning_options:
    rule b_sample_12_delete_c_binning_intermediate:
        input:
            mk = lambda wildcards: [
                path + 'markers/b-sample/08_bin_prodigal/{}.mk'.format(sample)
                for sample in BINNING_GROUPS[wildcards.group]
            ],
        output:
            mk = path + 'markers/b-sample/12_delete_c_binning_intermediate/{group}.mk'
        threads: 1
        priority: 100
        params:
            binning = path + 'results/b-sample/05_binning/',
            group = '{group}',
        log:
            path + 'logs/b-sample/12_delete_c_binning_intermediate/{group}.log'
        benchmark:
            path + 'benchmarks/b-sample/12_delete_c_binning_intermediate/{group}.benchmark'
        shell:
            r"""
            {{
            for group_dir in {params.binning}/c-*/{params.group}; do
                if [ -d "$group_dir" ]; then
                    find "$group_dir" -type d \( -name '*_work' -o -name tmp \) -prune -exec rm -rf {{}} +
                fi
            done
            touch {output.mk}
            }} > {log} 2>&1
            """
