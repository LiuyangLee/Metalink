'''
/*
 * @Date: 2022-12-04 17:15:47
 * @LastEditors: LiuyangLi
 * @LastEditTime: 2024-10-25 16:57:02
 * @FilePath: b-pass_assembly.smk
 * @Description: base mode (use externally provided contigs)
 */
'''
import os
import sys

Dir_script_metalink = config["Directory"]["script"]["metalink"]
kegg_modules_ko_info_path = config["Directory"]["script"]["kegg_modules_ko_info_path"]
kraken2_taxonomy_db = config["Directory"]["database"]["kraken2_taxonomy_db"]

_PMR_SKIP_BASE_MAPPING = config.get('mode') == 'pmr' and config.get('skip_level', 0) >= 3

folder_checks = [
                path + 'results/',
                path + 'results/b-sample/',
                path + 'results/b-sample/03_assembly_filter/',
                path + 'results/b-sample/07_contigs/'
                ]
if not _PMR_SKIP_BASE_MAPPING:
    folder_checks.extend([
        path + 'results/b-sample/03_index/',
        path + 'results/b-sample/03_mapping/',
    ])
if RUN_PROJECT_LEVEL:
    folder_checks.append(path + 'results/b-project/')
if (
    config.get('mode') in ('b', 'cr', 'vcr', 'mcr', 'vmcr')
    or (config.get('mode') != 'pmr' and RUN_PROJECT_LEVEL)
):
    folder_checks.append(path + 'results/b-sample/04_bam_summary/')

for item in folder_checks:
    if not os.path.isdir(item): os.mkdir(item)


base_sample_mapping_method = config["Params_b_sample"]["03_mapping"]["method"]
#base_sample_mapping_method=bwamem,bwamem2,strobealign,minibwa
def _base_get_mk(wildcards, rule_type):
    if base_sample_mapping_method == "strobealign":
        if rule_type == "index":
            return rules.b_sample_03_index_strobealign.output.mk
        else:
            return rules.b_sample_03_mapping_strobealign.output.mk
    elif base_sample_mapping_method == "bwamem":
        if rule_type == "index":
            return rules.b_sample_03_index_bwamem.output.mk
        else:
            return rules.b_sample_03_mapping_bwamem.output.mk
    elif base_sample_mapping_method == "bwamem2":
        if rule_type == "index":
            return rules.b_sample_03_index_bwamem2.output.mk
        else:
            return rules.b_sample_03_mapping_bwamem2.output.mk
    elif base_sample_mapping_method == "minibwa":
        if rule_type == "index":
            return rules.b_sample_03_index_minibwa.output.mk
        else:
            return rules.b_sample_03_mapping_minibwa.output.mk
    else:
        raise ValueError(f"Unknown mapping method: {base_sample_mapping_method}")

base_get_03_mapping_rule_mk = lambda wc: _base_get_mk(wc, "mapping")

rule b_sample_03_assembly_filter:
    input:
        path = lambda wildcards: SAMPLE_PATHS[wildcards.sample]["contig_file"],
    output:
        mk = path + 'markers/b-sample/03_assembly_filter/{sample}.mk',
        fa = path + 'results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa',
    threads: config["Params_b_sample"]["03_mapping"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    priority: 80
    params:
        min_contig_length = config["Params_b_sample"]["07_contigs_depth"]["min_contig_length"],
    log:
        path + 'logs/b-sample/03_assembly_filter/{sample}.assembly_filter.log'
    benchmark:
        path + 'benchmarks/b-sample/03_assembly_filter/{sample}.assembly_filter.benchmark'
    shell:
        """
        seqkit seq --remove-gaps --threads {threads} -m {params.min_contig_length} {input.path} \
            | awk -F' ' '{{print $1}}' > {output.fa} 2> {log}
        touch {output.mk}
        """

rule b_sample_03_index_bwamem:
    input:
        assembly_filter = path + 'results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa',
    output:
        mk = path + 'markers/b-sample/03_index/bwamem/{sample}.mk',
        fa = path + 'results/b-sample/03_index/bwamem/{sample}.assembly_filter.fna',
    params:
        contigs_map = path + 'results/b-sample/03_index/bwamem/{sample}.assembly_filter.fna',
        prefix      = path + 'results/b-sample/03_index/bwamem/{sample}.assembly_filter',
    conda: config["conda_envs"]["metalink-main"]
    priority: 60
    threads: config["Params_b_sample"]["03_mapping"]["threads"]
    log:
        path + 'logs/b-sample/03_index/bwamem/{sample}.03_index.log'
    benchmark:
        path + 'benchmarks/b-sample/03_index/bwamem/{sample}.03_index.benchmark'
    shell:
        """
        mkdir -p $(dirname {params.contigs_map}) 2> {log}
        ln -sf {input.assembly_filter} {params.contigs_map} 2>> {log}
        bwa index -p {params.prefix} {params.contigs_map} 2>> {log}
        touch {output.mk}
        """

rule b_sample_03_mapping_bwamem:
    input:
        r1 = path + 'results/b-sample/01_trim/{sample}_trimmed_1.fastq.gz',
        r2 = path + 'results/b-sample/01_trim/{sample}_trimmed_2.fastq.gz',
        mk = path + 'markers/b-sample/03_index/bwamem/{sample}.mk',
    output:
        bam = path + 'results/b-sample/03_mapping/s/bwamem/{sample}.bam',
        mk = path + 'markers/b-sample/03_mapping/s/bwamem/{sample}.mk',
    params:
        prefix = path + 'results/b-sample/03_index/bwamem/{sample}.assembly_filter',
        sort_mem = config["Params_b_sample"]["03_mapping"].get("samtools_sort_mem", "2G"),
        mapping_extra_args = config["Params_b_sample"]["03_mapping"]["extra_args"],
    conda: config["conda_envs"]["metalink-main"]
    priority: 60
    threads: config["Params_b_sample"]["03_mapping"]["threads"]
    log:
        path + 'logs/b-sample/03_mapping/s/bwamem/{sample}.03_mapping.log'
    benchmark:
        path + 'benchmarks/b-sample/03_mapping/s/bwamem/{sample}.03_mapping.benchmark'
    shell:
        """
        (bwa mem -t {threads} {params.mapping_extra_args} {params.prefix} {input.r1} {input.r2} \
            2> {log} \
            | samtools view -bS -h -@ {threads} \
            2>> {log} \
            | samtools sort -@ {threads} -m {params.sort_mem} \
            -o {output.bam}) >> {log} 2>&1
        touch {output.mk}
        """


rule b_sample_03_index_bwamem2:
    input:
        assembly_filter = path + 'results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa',
    output:
        mk = path + 'markers/b-sample/03_index/bwamem2/{sample}.mk',
        fa = path + 'results/b-sample/03_index/bwamem2/{sample}.assembly_filter.fna',
    params:
        contigs_map = path + 'results/b-sample/03_index/bwamem2/{sample}.assembly_filter.fna',
        prefix      = path + 'results/b-sample/03_index/bwamem2/{sample}.assembly_filter',
    conda: config["conda_envs"]["metalink-main"]
    priority: 60
    threads: config["Params_b_sample"]["03_mapping"]["threads"]
    log:
        path + 'logs/b-sample/03_index/bwamem2/{sample}.03_index.log'
    benchmark:
        path + 'benchmarks/b-sample/03_index/bwamem2/{sample}.03_index.benchmark'
    shell:
        """
        mkdir -p $(dirname {params.contigs_map}) 2> {log}
        ln -sf {input.assembly_filter} {params.contigs_map} 2>> {log}
        bwa-mem2 index -p {params.prefix} {params.contigs_map} >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_03_mapping_bwamem2:
    input:
        r1 = path + 'results/b-sample/01_trim/{sample}_trimmed_1.fastq.gz',
        r2 = path + 'results/b-sample/01_trim/{sample}_trimmed_2.fastq.gz',
        mk = path + 'markers/b-sample/03_index/bwamem2/{sample}.mk',
    output:
        bam = path + 'results/b-sample/03_mapping/s/bwamem2/{sample}.bam',
        mk = path + 'markers/b-sample/03_mapping/s/bwamem2/{sample}.mk',
    params:
        prefix = path + 'results/b-sample/03_index/bwamem2/{sample}.assembly_filter',
        sort_mem = config["Params_b_sample"]["03_mapping"].get("samtools_sort_mem", "2G"),
        mapping_extra_args = config["Params_b_sample"]["03_mapping"]["extra_args"],
    conda: config["conda_envs"]["metalink-main"]
    priority: 60
    threads: config["Params_b_sample"]["03_mapping"]["threads"]
    log:
        path + 'logs/b-sample/03_mapping/s/bwamem2/{sample}.03_mapping.log'
    benchmark:
        path + 'benchmarks/b-sample/03_mapping/s/bwamem2/{sample}.03_mapping.benchmark'
    shell:
        """
        (bwa-mem2 mem -t {threads} {params.mapping_extra_args} {params.prefix} {input.r1} {input.r2} \
            2> {log} \
            | samtools view -bS -h -@ {threads} \
            2>> {log} \
            | samtools sort -@ {threads} -m {params.sort_mem} \
            -o {output.bam}) >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_03_index_minibwa:
    input:
        assembly_filter = path + 'results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa',
    output:
        mk = path + 'markers/b-sample/03_index/minibwa/{sample}.mk',
        fa = path + 'results/b-sample/03_index/minibwa/{sample}.assembly_filter.fna',
    params:
        contigs_map = path + 'results/b-sample/03_index/minibwa/{sample}.assembly_filter.fna',
        prefix      = path + 'results/b-sample/03_index/minibwa/{sample}.assembly_filter',
    conda: config["conda_envs"]["metalink-main"]
    priority: 60
    threads: config["Params_b_sample"]["03_mapping"]["threads"]
    log:
        path + 'logs/b-sample/03_index/minibwa/{sample}.03_index.log'
    benchmark:
        path + 'benchmarks/b-sample/03_index/minibwa/{sample}.03_index.benchmark'
    shell:
        """
        mkdir -p $(dirname {params.contigs_map}) 2> {log}
        ln -sf {input.assembly_filter} {params.contigs_map} 2>> {log}
        minibwa index {params.contigs_map} {params.prefix} -t {threads} 2>> {log}
        touch {output.mk}
        """

rule b_sample_03_mapping_minibwa:
    input:
        r1 = path + 'results/b-sample/01_trim/{sample}_trimmed_1.fastq.gz',
        r2 = path + 'results/b-sample/01_trim/{sample}_trimmed_2.fastq.gz',
        mk = path + 'markers/b-sample/03_index/minibwa/{sample}.mk',
    output:
        bam = path + 'results/b-sample/03_mapping/s/minibwa/{sample}.bam',
        mk = path + 'markers/b-sample/03_mapping/s/minibwa/{sample}.mk',
    params:
        prefix = path + 'results/b-sample/03_index/minibwa/{sample}.assembly_filter',
        sort_mem = config["Params_b_sample"]["03_mapping"].get("samtools_sort_mem", "2G"),
        mapping_extra_args = config["Params_b_sample"]["03_mapping"]["extra_args"],
    conda: config["conda_envs"]["metalink-main"]
    priority: 60
    threads: config["Params_b_sample"]["03_mapping"]["threads"]
    log:
        path + 'logs/b-sample/03_mapping/s/minibwa/{sample}.03_mapping.log'
    benchmark:
        path + 'benchmarks/b-sample/03_mapping/s/minibwa/{sample}.03_mapping.benchmark'
    shell:
        """
        (minibwa map -t {threads} {params.mapping_extra_args} \
            {params.prefix} \
            {input.r1} {input.r2} \
            2> {log} \
            | samtools view -bS -h -@ {threads} \
            2>> {log} \
            | samtools sort -@ {threads} -m {params.sort_mem} \
            -o {output.bam}) >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_03_index_strobealign:
    priority: 60
    input:
        assembly_filter = path + 'results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa',
        r1 = expand(path + 'results/b-sample/01_trim/{sample}_trimmed_1.fastq.gz', sample=SAMPLE_INDEX),
    output:
        mk = path + 'markers/b-sample/03_index/strobealign/{sample}.mk',
        fa = path + 'results/b-sample/03_index/strobealign/{sample}.assembly_filter.fna',
    params:
        contigs_map = path + 'results/b-sample/03_index/strobealign/{sample}.assembly_filter.fna',
        len_lst     = path + 'results/b-sample/03_index/strobealign/{sample}.unique_scaled_length.txt',
    conda: config["conda_envs"]["metalink-main"]
    threads: config["Params_b_sample"]["03_mapping"]["threads"]
    log:
        path + 'logs/b-sample/03_index/strobealign/{sample}.03_index.log'
    benchmark:
        path + 'benchmarks/b-sample/03_index/strobealign/{sample}.03_index.benchmark'
    shell:
        """
        mkdir -p $(dirname {params.contigs_map}) 2> {log}
        ln -sf {input.assembly_filter} {params.contigs_map} 2>> {log}

        function process_number() {{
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

        for fq in {input.r1}
        do
            Length=`seqkit head -n 1000 $fq \
                |seqkit fx2tab -l | cut -f 2 | awk '{{ if (length > max) max = length }} END {{ print max }}'`
            ScaledLength=$(process_number $Length)
            echo $ScaledLength
        done > {params.len_lst} 2>> {log}

        sort -nu {params.len_lst} -o {params.len_lst} 2>> {log}

        for L in $(cat {params.len_lst}); do
            strobealign --create-index -t {threads} -r $L {params.contigs_map}
        done >> {log} 2>&1

        touch {output.mk}
        """

rule b_sample_03_mapping_strobealign:
    input:
        r1 = path + 'results/b-sample/01_trim/{sample}_trimmed_1.fastq.gz',
        r2 = path + 'results/b-sample/01_trim/{sample}_trimmed_2.fastq.gz',
        mk = path + 'markers/b-sample/03_index/strobealign/{sample}.mk',
    output:
        bam = path + 'results/b-sample/03_mapping/s/strobealign/{sample}.bam',
        mk = path + 'markers/b-sample/03_mapping/s/strobealign/{sample}.mk',
    params:
        contigs_map = path + 'results/b-sample/03_index/strobealign/{sample}.assembly_filter.fna',
        sort_mem = config["Params_b_sample"]["03_mapping"].get("samtools_sort_mem", "2G"),
        mapping_extra_args = config["Params_b_sample"]["03_mapping"]["extra_args"],
    conda: config["conda_envs"]["metalink-main"]
    priority: 60
    threads: config["Params_b_sample"]["03_mapping"]["threads"]
    log:
        path + 'logs/b-sample/03_mapping/s/strobealign/{sample}.03_mapping.log'
    benchmark:
        path + 'benchmarks/b-sample/03_mapping/s/strobealign/{sample}.03_mapping.benchmark'
    shell:
        """
        function process_number() {{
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
        Length=`seqkit head -n 1000 {input.r1} | seqkit fx2tab -l | cut -f 2 | awk '{{ if (length > max) max = length }} END {{ print max }}'`
        ScaledLength=$(process_number $Length)
        (strobealign --use-index -t {threads} -r $ScaledLength {params.mapping_extra_args} {params.contigs_map} {input.r1} {input.r2} \
            2> {log} \
            | samtools sort -@ {threads} -m {params.sort_mem} -o {output.bam}) >> {log} 2>&1
        touch {output.mk}
        """

rule b_sample_04_bam_summary:
    priority: 80
    input:
        bam_raw = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
    output:
        stat_raw = path + 'results/b-sample/04_bam_summary/{sample}.contigs_bam_stats.tsv',
    threads: config["Params_b_sample"]["03_mapping"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/b-sample/04_bam_summary/{sample}.bam_summary.log'
    benchmark:
        path + 'benchmarks/b-sample/04_bam_summary/{sample}.bam_summary.benchmark'
    shell:
        """
        samtools flagstat {input.bam_raw} > {output.stat_raw} 2> {log}
        """

rule b_sample_07_contigs_pyrodigal:
    priority: 80
    input:
        assembly_filter = path + 'results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa',
        mk1 = [] if _PMR_SKIP_BASE_MAPPING else base_get_03_mapping_rule_mk,
        bam = [] if _PMR_SKIP_BASE_MAPPING else path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
    output:
        contigs_fna = path + 'results/b-sample/07_contigs/contigs_fna/{sample}.fna',
        protein_ffn = path + 'results/b-sample/07_contigs/contigs_protein_ffn/{sample}.ffn',
        protein_faa = path + 'results/b-sample/07_contigs/contigs_protein_faa/{sample}.faa',
        binette_protein_faa = path + 'results/b-sample/07_contigs/contigs_protein_faa/{sample}.binette.faa',
        length = path + 'results/b-sample/07_contigs/contigs_ffn_length/{sample}',
        assembly_filter_depth = path + 'results/b-sample/07_contigs/contigs_filter_depth/{sample}',
        ORF_loci = path + 'results/b-sample/07_contigs/contigs_orf_loci/{sample}',
    conda: config["conda_envs"]["metalink-main"]
    threads: config["Params_b_sample"]["07_contigs_depth"]["threads"]
    params:
        sample='{sample}',
        ctg = path + ('results/b-sample/03_assembly_filter/{sample}/{sample}.assembly_filter.fa' if _PMR_SKIP_BASE_MAPPING else 'results/b-sample/03_index/' + base_sample_mapping_method + '/{sample}.assembly_filter.fna'),
        assembly_filter_depth = path + 'results/b-sample/07_contigs/contigs_filter_depth/{sample}.tmp',
        method = config["Params_b_sample"]["07_contigs_depth"]["method"],
        min_read_percent_identity = config["Params_b_sample"]["07_contigs_depth"]["min_read_percent_identity"],
        min_read_aligned_length = config["Params_b_sample"]["07_contigs_depth"]["min_read_aligned_length"],
        contig_end_exclusion = config["Params_b_sample"]["07_contigs_depth"]["contig_end_exclusion"],
        min_contig_length = config["Params_b_sample"]["07_contigs_depth"]["min_contig_length"],
        extra_args = config["Params_b_sample"]["07_contigs_depth"]["extra_args"],
        skip_base_mapping = _PMR_SKIP_BASE_MAPPING,
    log:
        path + 'logs/b-sample/07_contigs_prodigal/{sample}.log'
    shell:
        """
        if [ -s {params.ctg} ]; then
            rm -f {output.contigs_fna} {output.protein_ffn} {output.protein_faa} {output.binette_protein_faa} {output.length} {output.assembly_filter_depth} {output.ORF_loci} {params.assembly_filter_depth}
            sed -e "s|^>|>{params.sample}---|" {params.ctg} > {output.contigs_fna}
            pyrodigal {params.extra_args} \
                -p meta \
                -j {threads} \
                -i {output.contigs_fna} \
                -d {output.protein_ffn} \
                -a {output.protein_faa} -o /dev/null
            sed -e "s|^>{params.sample}---|>|" {output.protein_faa} > {output.binette_protein_faa}
            seqkit fx2tab -l -n -i -H -j {threads} {output.protein_ffn} > {output.length}
            if [ "{params.skip_base_mapping}" = "True" ]; then
                seqkit fx2tab -l -n -i -H -j {threads} {params.ctg} | \
                    awk -F'\t' -v min_len={params.min_contig_length} 'BEGIN {{OFS="\t"; print "contigName", "contigLen", "totalAvgDepth"}} $2 ~ /^[0-9]+$/ && $2 >= min_len {{print "{params.sample}---" $1, $2, 0}}' > {output.assembly_filter_depth}
            else
                COVERM_EXIT=0
                coverm contig \
                    --bam-files {input.bam} \
                    --threads {threads} \
                    --methods {params.method} length \
                    --min-read-percent-identity {params.min_read_percent_identity} \
                    --min-read-aligned-length {params.min_read_aligned_length} \
                    --contig-end-exclusion {params.contig_end_exclusion} \
                    --output-format dense \
                    --output-file {params.assembly_filter_depth} || COVERM_EXIT=$?
                if [ $COVERM_EXIT -ne 0 ]; then
                    if grep -q "no found reference sequences" {log}; then
                        echo "CoverM: no reference sequences available; writing a zero-depth table."
                        seqkit fx2tab -l -n -i -H -j {threads} {params.ctg} | \
                            awk -F'\t' -v min_len={params.min_contig_length} 'BEGIN {{OFS="\t"; print "contigName", "contigLen", "totalAvgDepth"}} $2 ~ /^[0-9]+$/ && $2 >= min_len {{print $1, $2, 0}}' > {params.assembly_filter_depth}
                    else
                        echo "CoverM failed with exit code $COVERM_EXIT."
                        exit $COVERM_EXIT
                    fi
                fi
                awk -F'\t' -v min_len={params.min_contig_length} 'BEGIN {{OFS="\t"}} NR == 1 {{print "contigName", "contigLen", "totalAvgDepth"; next}} $3 >= min_len {{print $1, $3, $2}}' {params.assembly_filter_depth} | sed -e "s|^|{params.sample}---|" > {output.assembly_filter_depth}
            fi
            awk 'BEGIN {{OFS="\t"; print "ORF_name", "start", "end", "strand"}}
            />/ {{
                split($0, parts, " # ")
                orf_name = parts[1]
                sub(/^>/, "", orf_name)
                print orf_name, parts[2], parts[3], parts[4]
            }}' {output.protein_faa} > {output.ORF_loci}
            rm -f {params.assembly_filter_depth}
        else
            echo "The assembly_filter is empty, pass."
            touch {output.contigs_fna} {output.protein_ffn} {output.protein_faa} {output.binette_protein_faa} {output.length} {output.assembly_filter_depth} {output.ORF_loci}
        fi >{log} 2>&1
        """

if config["Params_b_sample"]["09_gene_depth"]["gene_depth_source"] == "orf":
    rule b_sample_07_contigs_orf_depth:
        input:
            bam = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
            ORF_loci = path + 'results/b-sample/07_contigs/contigs_orf_loci/{sample}',
        output:
            orf_depth = path + 'results/b-sample/07_contigs/contigs_orf_depth/{sample}',
        params:
            sample = '{sample}',
            min_read_percent_identity = config["Params_b_sample"]["09_gene_depth"]["min_read_percent_identity"],
            min_read_aligned_length = config["Params_b_sample"]["09_gene_depth"]["min_read_aligned_length"],
        conda: config["conda_envs"]["metalink-main"]
        threads: config["Params_b_sample"]["07_contigs_depth"]["threads"]
        log:
            path + 'logs/b-sample/07_contigs_orf_depth/{sample}.log'
        benchmark:
            path + 'benchmarks/b-sample/07_contigs_orf_depth/{sample}.benchmark'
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
                    --contig-prefix "{params.sample}---" \
                    --out {output.orf_depth} > {log} 2>&1
            else
                echo "BAM or ORF_loci missing/empty; writing empty ORF depth file." > {log}
                printf 'qaccver\tORFLen\tAvg_fold\n' > {output.orf_depth}
            fi
            """

rule b_project_03_contigs_stats:
    input:
        contigs_fna = expand(path + 'results/b-sample/07_contigs/contigs_fna/{sample}.fna', sample=SAMPLE_INDEX),
    output:
        mk = path + 'markers/b-project/03_contigs_stats/{project}/03_contigs_stats.mk',
    threads: config["Params_b_project"]["03_contigs_stats"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    params:
        out_path = path + 'results/b-project/03_contigs_stats/{project}/',
        genometype_1 = 'fna',
        genometype_2 = 'ffn',
        in_path_1 = path + 'results/b-sample/07_contigs/contigs_fna/',
        in_path_2 = path + 'results/b-sample/07_contigs/contigs_protein_ffn/',
        output_1 = path +'results/b-project/03_contigs_stats/{project}/03_contigs_stats.tsv',
        output_2 = path + 'results/b-project/03_contigs_stats/{project}/03_contigs_ffn_stats.tsv',
    priority: 80
    log:
        path + 'logs/b-project/03_contigs_stats/{project}/03_contigs_stats.log'
    benchmark:
        path + 'benchmarks/b-project/03_contigs_stats/{project}/03_contigs_stats.benchmark'
    shell:
        """
        mkdir -p {params.out_path}
        python {Dir_script_metalink}/fasta_stat.py -i {params.in_path_1} -x {params.genometype_1} -o {params.output_1} > {log} 2>&1
        python {Dir_script_metalink}/fasta_stat_faa.py -i {params.in_path_2} -x {params.genometype_2} -o {params.output_2} >> {log} 2>&1
        touch {output.mk}
        """

rule b_project_04_merge_reads_contigs_stats:
    input:
        raw   = path + "results/b-project/01_cat_raw_stats/{project}/01_raw_reads_stats.tsv",
        clean = path + "results/b-project/02_cat_trimmed_stats/{project}/02_clean_reads_stats.tsv",
        ctg   = path + "markers/b-project/03_contigs_stats/{project}/03_contigs_stats.mk",
    output:
        reads              = temp(path + "results/b-project/04_merge_reads_contigs_stats/{project}/04_reads_stats.tsv"),
        reads_contigs      = temp(path + "results/b-project/04_merge_reads_contigs_stats/{project}/04_reads_contigs_stats.tsv"),
        reads_contigs_ffn  = path + "results/b-project/04_merge_reads_contigs_stats/{project}/04_reads_contigs_ffn_stats.tsv",
    params:
        ctg_tsv = path +'results/b-project/03_contigs_stats/{project}/03_contigs_stats.tsv',
        ctg_ffn = path + 'results/b-project/03_contigs_stats/{project}/03_contigs_ffn_stats.tsv',
    threads: config["Params_b_project"]["04_merge_reads_contigs_stats"]["threads"]
    log:
        path + "logs/b-project/04_merge_reads_contigs_stats/{project}/04_merge_reads_contigs_stats.log"
    benchmark:
        path + "benchmarks/b-project/04_merge_reads_contigs_stats/{project}/04_merge_reads_contigs_stats.benchmark"
    conda: config["conda_envs"]["metalink-main"]
    shell:
        """
        python3 -c '
import pandas as pd
def merge_and_save(left_path, right_path, out_path, on="ID"):
    left = pd.read_csv(left_path, sep="\t")
    right = pd.read_csv(right_path, sep="\t")
    merged = left.merge(right, on=on, how="outer", suffixes=("", "_drop"))
    merged = merged.loc[:, ~merged.columns.str.endswith("_drop")]
    merged.to_csv(out_path, sep="\t", index=False)
merge_and_save("{input.raw}", "{input.clean}", "{output.reads}")
merge_and_save("{output.reads}", "{params.ctg_tsv}", "{output.reads_contigs}")
merge_and_save("{output.reads_contigs}", "{params.ctg_ffn}", "{output.reads_contigs_ffn}")
' > {log} 2>&1
        """


rule b_project_04_bam_summary:
    """Aggregate per-sample contigs BAM flagstat files into a project-level
    mapping summary table and figure."""
    input:
        expand(path + 'results/b-sample/04_bam_summary/{sample}.contigs_bam_stats.tsv', sample=SAMPLE_INDEX),
    output:
        tsv = path + 'results/b-project/04_bam_summary/{project}.bam_mapping_summary.tsv',
        pdf = path + 'results/b-project/04_bam_summary/{project}.bam_mapping_summary.pdf',
    params:
        in_dir = path + 'results/b-sample/04_bam_summary/',
    threads: 1
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/b-project/04_bam_summary/{project}.bam_summary.log'
    benchmark:
        path + 'benchmarks/b-project/04_bam_summary/{project}.bam_summary.benchmark'
    shell:
        """
        Rscript {Dir_script_metalink}/summarize_bam_flagstat.cmd.R \
            --input_dir {params.in_dir} \
            --out_tsv {output.tsv} \
            --out_pdf {output.pdf} > {log} 2>&1
        """
