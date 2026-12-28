'''
/*
 * @Date: 2022-12-04 17:15:47
 * @LastEditors: LiuyangLi
 * @LastEditTime: 2024-07-20 13:03:29
 * @FilePath: vmcr.smk
 * @Description:
 */
'''

import os
import sys

Dir_script_metalink = config["Directory"]["script"]["metalink"]
kegg_modules_ko_info_path = config["Directory"]["script"]["kegg_modules_ko_info_path"]
taxid_tax_path = config["Directory"]["database"]["taxid_tax_path"]
taxid_fun_path = config["Directory"]["database"]["taxid_fun_path"]
KO_length_ref_path = config["Directory"]["script"]["KO_length_ref_path"]
MAGs_taxonomy_classify_method = config["Params_m_sample"]["02_taxonomy"]["MAGs_taxonomy_classify_method"]
MAGs_function_classify_method = config["Params_m_sample"]["08_function"]["MAGs_function_classify_method"]
gene_depth_source = config["Params_b_sample"]["09_gene_depth"]["gene_depth_source"]
contigs_taxonomy_classify_method = config["Params_c_sample"]["01_taxonomy"]["contigs_taxonomy_classify_method"]
contigs_function_classify_method = config["Params_c_sample"]["02_function"]["contigs_function_classify_method"]


reads_function_classify_method = config["Params_vmcr_sample"]["04_function"]["reads_function_classify_method"]

folder_checks = [
                path + 'results/',
                path + 'results/vmcr-sample/',
                path + 'results/vmcr-sample/04_function/'
                ]
if reads_function_classify_method == 'emapper':
    folder_checks.extend([
        path + 'results/vmcr-sample/04_function/emapper/',
        path + 'results/vmcr-sample/04_function/emapper/annotations',
    ])
if RUN_PROJECT_LEVEL:
    folder_checks.append(path + 'results/vmcr-project/')
for item in folder_checks:
    if not os.path.isdir(item): os.mkdir(item)

base_sample_mapping_method = config["Params_b_sample"]["03_mapping"]["method"]
#base_sample_mapping_method=bwamem,bwamem2,strobealign,minibwa
#reads_function_classify_method=kraken2,emapper
def get_vmcr_sample_04_function_classify_rule_mk(wildcards):
    if reads_function_classify_method == "kraken2":
        return rules.vmcr_sample_04_function_kraken2.output.mk
    elif reads_function_classify_method == "emapper":
        return rules.vmcr_sample_04_function_emapper.output.mk
    else:
        raise ValueError(f"Unknown reads_function_classify_method: {reads_function_classify_method}")


rule vmcr_sample_01_unmapped_reads_trim_merge:
    input:
        stat_raw = path + 'results/b-sample/04_bam_summary/{sample}.contigs_bam_stats.tsv',
    output:
        unmapped_r1 = path + 'results/vmcr-sample/01_unmapped_reads/{sample}_unmapped_1.fastq.gz',
        unmapped_r2 = path + 'results/vmcr-sample/01_unmapped_reads/{sample}_unmapped_2.fastq.gz',
        unmapped_s  = path + 'results/vmcr-sample/01_unmapped_reads/{sample}_unmapped_s.fastq.gz',
        json = path + 'results/vmcr-sample/01_unmapped_reads_json/{sample}_fastp.json',
        html = path + 'results/vmcr-sample/01_unmapped_reads_html/{sample}_fastp.html',
        fna = temp(path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.fna'),
        unmapped_merged  = temp(path + 'results/vmcr-sample/01_unmapped_reads/{sample}_unmapped_merged.fastq.gz'),
        unmapped_unmerged_r1  = temp(path + 'results/vmcr-sample/01_unmapped_reads/{sample}_unmapped_unmerged_1.fastq.gz'),
        unmapped_unmerged_r2  = temp(path + 'results/vmcr-sample/01_unmapped_reads/{sample}_unmapped_unmerged_2.fastq.gz'),
    threads: config["Params_vmcr_sample"]["01_unmapped_reads_trim_merge"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    params:
        bam = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
        length_required = config["Params_vmcr_sample"]["01_unmapped_reads_trim_merge"]["length_required"],
        n_base_limit = config["Params_vmcr_sample"]["01_unmapped_reads_trim_merge"]["n_base_limit"],
        compression = config["Params_vmcr_sample"]["01_unmapped_reads_trim_merge"]["compression"],
        fastp_extra_args = config["Params_vmcr_sample"]["01_unmapped_reads_trim_merge"]["extra_args"],
    priority: 1
    log:
        path + 'logs/vmcr-sample/01_unmapped_reads/{sample}.log'
    benchmark:
        path + 'benchmarks/vmcr-sample/01_unmapped_reads/{sample}.benchmark'
    shell:
        """
        samtools view -@ {threads} -f 4 -F 256 -b {params.bam} | \
            samtools sort -@ {threads} -n -o - | \
            samtools fastq -@ {threads} -1 {output.unmapped_r1} -2 {output.unmapped_r2} -s {output.unmapped_s} -0 /dev/null -n 2>> {log}
        if [ -s {output.unmapped_r1} ]; then
            fastp \
                -i {output.unmapped_r1} \
                -I {output.unmapped_r2} \
                --merge \
                --merged_out {output.unmapped_merged} \
                -o {output.unmapped_unmerged_r1} \
                -O {output.unmapped_unmerged_r2} \
                -j {output.json} \
                -h {output.html} \
                --thread={threads} \
                --length_required={params.length_required} \
                --n_base_limit={params.n_base_limit} \
                --compression={params.compression} {params.fastp_extra_args} >> {log} 2>&1
            seqkit fq2fa -j {threads} {output.unmapped_merged} > {output.fna} 2>> {log}
            seqkit fq2fa -j {threads} {output.unmapped_unmerged_r1} | sed 's|^>|>F---|g' >> {output.fna} 2>> {log}
            seqkit fq2fa -j {threads} {output.unmapped_unmerged_r2} | sed 's|^>|>R---|g' >> {output.fna} 2>> {log}
        else
            echo "unmapped_r1 and unmapped_r2 empty/missing for {wildcards.sample}; skip vmcr_sample_01_unmapped_reads_trim_merge." >>{log}
            touch {output.json} {output.html} {output.fna} {output.unmapped_merged} {output.unmapped_unmerged_r1} {output.unmapped_unmerged_r2}
        fi
        seqkit fq2fa -j {threads} {output.unmapped_s} >> {output.fna} 2>> {log}
        """

rule vmcr_sample_02_FragGeneScanRs:
    input:
        fna = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.fna',
    output:
        fna = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.fna.gz',
        ffn = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.ffn.gz',
        faa = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.faa.gz',
        ffn_length = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.ffn_length.gz',
    threads: config["Params_vmcr_sample"]["02_FragGeneScanRs"]["threads"]
    priority: 2
    params:
        model = config["Params_vmcr_sample"]["02_FragGeneScanRs"]["model"],
        ffn = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.ffn',
        faa = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.faa',
        ffn_length = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.ffn_length',
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-sample/02_FragGeneScanRs/{sample}.log'
    benchmark:
        path + 'benchmarks/vmcr-sample/02_FragGeneScanRs/{sample}.benchmark'
    shell:
        """
        if [ -s {input.fna} ]; then
            FragGeneScanRs -p {threads} -w 0 -t {params.model} \
                -s {input.fna} \
                -n {params.ffn} \
                -a {params.faa} 2> {log}
            seqkit fx2tab -l -n -i -H -j {threads} {params.ffn} > {params.ffn_length} 2>> {log}
            pigz -p {threads} -f {input.fna} 2>> {log}
            pigz -p {threads} -f {params.faa} 2>> {log}
            pigz -p {threads} -f {params.ffn} 2>> {log}
            pigz -p {threads} -f {params.ffn_length} 2>> {log}
        else
            echo "unmapped_both_merge_unmerge.fna empty/missing for {wildcards.sample}; skip vmcr_sample_02_FragGeneScanRs." >>{log}
            touch {output.fna} {output.ffn} {output.faa} {output.ffn_length}
        fi
        """

rule vmcr_sample_02_FragGeneScanRs_stats:
    input:
        fna = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.fna.gz',
        ffn = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.ffn.gz',
        faa = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.faa.gz',
    output:
        fna = path + 'results/vmcr-sample/02_FragGeneScanRs_stats/{sample}_unmapped_both_merge_unmerge.fna.stats',
        ffn = path + 'results/vmcr-sample/02_FragGeneScanRs_stats/{sample}_unmapped_both_merge_unmerge.ffn.stats',
        faa = path + 'results/vmcr-sample/02_FragGeneScanRs_stats/{sample}_unmapped_both_merge_unmerge.faa.stats',
    conda: config["conda_envs"]["metalink-main"]
    threads: config["Params_vmcr_sample"]["02_FragGeneScanRs_stats"]["threads"]
    log:
        path + 'logs/vmcr-sample/02_FragGeneScanRs_stats/{sample}.compute_trimmed_stats.log'
    benchmark:
        path + 'benchmarks/vmcr-sample/02_FragGeneScanRs_stats/{sample}.compute_trimmed_stats.benchmark'
    shell:
        """
        seqkit stat -T -b -j {threads} {input.fna} > {output.fna} 2> {log}
        seqkit stat -T -b -j {threads} {input.ffn} > {output.ffn} 2>> {log}
        seqkit stat -T -b -j {threads} {input.faa} > {output.faa} 2>> {log}
        """

rule vmcr_sample_04_function_kraken2:
    priority: 20
    input:
        ffn = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.ffn.gz',
    output:
        kraken_report = path + 'results/vmcr-sample/04_function/kraken2/{sample}.kraken2.report.tsv',
        detail = path + 'results/vmcr-sample/04_function/kraken2/{sample}.kraken2.annotations.gz',
        mk = path + 'markers/vmcr-sample/04_function/kraken2/{sample}.mk',
    threads: config["Params_vmcr_sample"]["04_function"]["threads"]
    params:
        databases_path = config["Directory"]["database"]["kraken2_function_db"],
        confidence = config["Params_vmcr_sample"]["04_function_kraken2"]["confidence"],
        detail = path + 'results/vmcr-sample/04_function/kraken2/{sample}.kraken2.read2classification.tsv',
        tmp = path + 'results/vmcr-sample/04_function/kraken2/{sample}.kraken2.read2classification.tsv.gz',
        extra_args = config["Params_vmcr_sample"]["04_function_kraken2"]["extra_args"],
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-sample/04_function/kraken2/{sample}.log'
    benchmark:
        path + 'benchmarks/vmcr-sample/04_function/kraken2/{sample}.benchmark'
    shell:
        """
        if [ -s {input.ffn} ]; then
            kraken2 {params.extra_args} --threads {threads} \
                --db {params.databases_path} \
                --use-names \
                --confidence {params.confidence} \
                --report {output.kraken_report} \
                {input.ffn} 1> {params.detail} 2> {log}
            pigz -f -p {threads} {params.detail} > {params.tmp} 2>> {log}
            mv {params.tmp} {output.detail}
        else
            echo "unmapped_both_merge_unmerge.ffn.gz empty/missing for {wildcards.sample}; skip vmcr_sample_04_function_kraken2." >>{log}
            touch {output.kraken_report}
            echo "" | pigz -c > {output.detail}
        fi
        touch {output.mk}
        """

rule vmcr_sample_04_function_emapper:
    priority: 20
    input:
        faa = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.faa.gz',
    output:
        faa = temp(path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.faa'),
        mk = path + 'markers/vmcr-sample/04_function/emapper/{sample}.mk',
    threads: config["Params_vmcr_sample"]["04_function"]["threads"]
    conda: config["conda_envs"]["metalink-annotation"]
    params:
        seed_ortholog_evalue = config["Params_vmcr_sample"]["04_function_emapper"]["seed_ortholog_evalue"],
        method = config["Params_vmcr_sample"]["04_function_emapper"]["method"],
        query_cover = config["Params_vmcr_sample"]["04_function_emapper"]["query_cover"],
        data_dir = config["Directory"]["database"]["eggnog_db"],
        out = path + 'results/vmcr-sample/04_function/emapper/annotations/{sample}',
        extra_args = config["Params_vmcr_sample"]["04_function_emapper"]["extra_args"],
    log:
        path + 'logs/vmcr-sample/04_function/emapper/{sample}.log'
    benchmark:
        path + 'benchmarks/vmcr-sample/04_function/emapper/{sample}.benchmark'
    shell:
        """
        if [ -s {input.faa} ]; then
            pigz -d --keep -p {threads} -f {input.faa} > {output.faa} 2> {log}
            emapper.py \
                -i {output.faa} \
                --cpu {threads} \
                --seed_ortholog_evalue {params.seed_ortholog_evalue} \
                -m {params.method} \
                --query_cover {params.query_cover} \
                --data_dir {params.data_dir} \
                -o {params.out} --override {params.extra_args} >> {log} 2>&1
            pigz -p {threads} -r -f {params.out}.emapper.annotations {params.out}.emapper.hits {params.out}.emapper.seed_orthologs 2>> {log}
        else
            echo "unmapped_both_merge_unmerge.faa.gz empty/missing for {wildcards.sample}; skip vmcr_sample_04_function_emapper." >>{log}
            touch {output.faa}
        fi
        touch {output.mk}
        """

rule vmcr_sample_04_function_done:
    priority: 20
    input:
        mk = get_vmcr_sample_04_function_classify_rule_mk,
    output:
        mk = path + 'markers/vmcr-sample/04_function/classify_done/{sample}.mk'
    shell:
        "cp {input.mk} {output.mk}"

rule vmcr_sample_03_taxonomy_kraken2_paired:
    priority: 10
    resources: kraken2_taxonomy=1
    input:
        unmapped_r1 = path + 'results/vmcr-sample/01_unmapped_reads/{sample}_unmapped_1.fastq.gz',
        unmapped_r2 = path + 'results/vmcr-sample/01_unmapped_reads/{sample}_unmapped_2.fastq.gz',
    output:
        kraken_report = path + 'results/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_paired/{sample}.kraken2.report.tsv',
        detail = path + 'results/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_paired/{sample}.kraken2.read2classification.tsv.gz',
    threads: config["Params_vmcr_sample"]["03_taxonomy"]["threads"]
    params:
        databases_path = config["Directory"]["database"]["kraken2_taxonomy_db"],
        confidence = config["Params_vmcr_sample"]["03_taxonomy_kraken2"]["confidence"],
        detail = path + 'results/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_paired/{sample}.kraken2.read2classification.tsv',
        extra_args = config["Params_vmcr_sample"]["03_taxonomy_kraken2"]["extra_args"],
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_paired/{sample}.log'
    benchmark:
        path + 'benchmarks/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_paired/{sample}.benchmark'
    shell:
        """
        if [ -s {input.unmapped_r1} ]; then
            kraken2 {params.extra_args} --threads {threads} \
                --db {params.databases_path} \
                --use-names \
                --confidence {params.confidence} \
                --report {output.kraken_report} \
                --paired {input.unmapped_r1} {input.unmapped_r2} \
                1> {params.detail} 2> {log}
            pigz -f -p {threads} {params.detail} > {output.detail} 2>> {log}
        else
            echo "unmapped_1.fastq.gz empty/missing for {wildcards.sample}; skip vmcr_sample_03_taxonomy_kraken2_paired." >>{log}
            touch {output.kraken_report}
            echo "" | pigz -c > {output.detail}
        fi
        """

rule vmcr_sample_03_taxonomy_kraken2_singleton:
    priority: 10
    resources: kraken2_taxonomy=1
    input:
        unmapped_s  = path + 'results/vmcr-sample/01_unmapped_reads/{sample}_unmapped_s.fastq.gz',
    output:
        kraken_report = path + 'results/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_singleton/{sample}.kraken2.report.tsv',
        detail = path + 'results/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_singleton/{sample}.kraken2.read2classification.tsv.gz',
    threads: config["Params_vmcr_sample"]["03_taxonomy"]["threads"]
    params:
        databases_path = config["Directory"]["database"]["kraken2_taxonomy_db"],
        confidence = config["Params_vmcr_sample"]["03_taxonomy_kraken2"]["confidence"],
        detail = path + 'results/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_singleton/{sample}.kraken2.read2classification.tsv',
        extra_args = config["Params_vmcr_sample"]["03_taxonomy_kraken2"]["extra_args"],
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_singleton/{sample}.log'
    benchmark:
        path + 'benchmarks/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_singleton/{sample}.benchmark'
    shell:
        """
        if [ -s {input.unmapped_s} ]; then
            kraken2 {params.extra_args} --threads {threads} \
                --db {params.databases_path} \
                --use-names \
                --confidence {params.confidence} \
                --report {output.kraken_report} \
                {input.unmapped_s} 1> {params.detail} 2> {log}
            pigz -f -p {threads} {params.detail} > {output.detail} 2>> {log}
        else
            echo "unmapped_s.fastq.gz empty/missing for {wildcards.sample}; skip vmcr_sample_03_taxonomy_kraken2_singleton." >>{log}
            touch {output.kraken_report}
            echo "" | pigz -c > {output.detail}
        fi
        """

rule vmcr_sample_05_merge_tax_fun_depth:
    priority: 30
    input:
        MAGs_tax_detail = path + 'results/m-sample/09_summary/{sample}/mMAG_summary_info.tsv',
        MAGs_fun_mk = path + 'markers/m-sample/08_function/classify_done/{sample}.mk',
        MAGs_ffn_length = path + 'results/b-sample/08_gather_bin_high_quality/bin_ffn_length/{sample}',
        contigs_tax_mk = path + 'markers/c-sample/01_taxonomy/classify_done/{sample}.mk',
        contigs_fun_mk = path + 'markers/c-sample/02_function/classify_done/{sample}.mk',
        contigs_depth = path + 'results/b-sample/07_contigs/contigs_filter_depth/{sample}',
        contigs_ffn_length = path + 'results/b-sample/07_contigs/contigs_ffn_length/{sample}',
        reads_paired_tax_detail = path + 'results/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_paired/{sample}.kraken2.read2classification.tsv.gz',
        reads_singleton_tax_detail = path + 'results/vmcr-sample/03_taxonomy/kraken2/unmapped_reads_singleton/{sample}.kraken2.read2classification.tsv.gz',
        reads_ffn_length = path + 'results/vmcr-sample/02_FragGeneScanRs/{sample}_unmapped_both_merge_unmerge.ffn_length.gz',
        reads_length = path + 'results/b-sample/01_trim_stats/{sample}_trimmed_1.fastq.stats',
        reads_fun_mk = path + 'markers/vmcr-sample/04_function/classify_done/{sample}.mk',
        contigs_orf_loci = path + 'results/b-sample/07_contigs/contigs_orf_loci/{sample}',
        mags_ORF_loci = path + 'results/b-sample/08_gather_bin_high_quality/bin_orf_loci/{sample}',
        vMAGs_summar_mk = path + 'markers/v-sample/10_summary/{sample}.mk',
        bin_orf_depth = path + 'results/b-sample/08_gather_bin_high_quality/bin_orf_depth/{sample}' if gene_depth_source == "orf" else [],
        contigs_orf_depth = path + 'results/b-sample/07_contigs/contigs_orf_depth/{sample}' if gene_depth_source == "orf" else [],
        viral_orf_depth = path + 'results/v-sample/10_summary/{sample}/viral_orf_depth.tsv' if gene_depth_source == "orf" else [],
    output:
        summary_Tax = path + 'results/vmcr-sample/05_merge_tax_fun_depth/summary/{sample}.summary_Tax.tsv',
        summary_ORF_KO = path + 'results/vmcr-sample/05_merge_tax_fun_depth/summary/{sample}.summary_ORF_KO.tsv',
        summary_ORF_Tax_KO = path + 'results/vmcr-sample/05_merge_tax_fun_depth/summary/{sample}.summary_ORF_Tax_KO.tsv',
        summary_ORF_Source = path + 'results/vmcr-sample/05_merge_tax_fun_depth/summary/{sample}.summary_ORF_Source.tsv',
        summary_ORF_Tax_Source = path + 'results/vmcr-sample/05_merge_tax_fun_depth/summary/{sample}.summary_ORF_Tax_Source.tsv',
        KO_depth = path + 'results/vmcr-sample/05_merge_tax_fun_depth/KO_depth/{sample}.KO_depth.tsv',
        Taxa_abundance = path + 'results/vmcr-sample/05_merge_tax_fun_depth/Taxa_abundance/{sample}.Taxa_abundance.tsv',
        KO_Taxa_SumCoverage = path + 'results/vmcr-sample/05_merge_tax_fun_depth/KO_Taxa_SumCoverage/{sample}.KO_Taxa_SumCoverage.Taxa.tsv',
        KO_Taxa_RelativeAbundance = path + 'results/vmcr-sample/05_merge_tax_fun_depth/KO_Taxa_RelativeAbundance/{sample}.KO_Taxa_RelativeAbundance.Taxa.tsv',
        mode_flag = path + 'results/vmcr-sample/05_merge_tax_fun_depth/mode/{sample}.mode.tsv',
    params:
        taxid_tax = taxid_tax_path,
        taxid_fun = taxid_fun_path,
        in_KO_length_ref = KO_length_ref_path,
        MAGs_taxonomy_classify_method = MAGs_taxonomy_classify_method,
        MAGs_function_classify_method = MAGs_function_classify_method,
        contigs_taxonomy_classify_method = contigs_taxonomy_classify_method,
        contigs_function_classify_method = contigs_function_classify_method,
        reads_function_classify_method = reads_function_classify_method,
        MAGs_tax_detail = path + 'results/vmcr-sample/05_merge_tax_fun_depth/{sample}.mMAG_summary_info.filter.tsv',
        MAGs_fun_detail = path + 'results/m-sample/08_function/' + MAGs_function_classify_method + '/annotations/{sample}.' + MAGs_function_classify_method + '.annotations.gz',
        contigs_tax_detail = path + 'results/c-sample/01_taxonomy/' + contigs_taxonomy_classify_method + '/{sample}.' + contigs_taxonomy_classify_method + '.contig2classification.tsv',
        contigs_fun_detail = path + 'results/c-sample/02_function/' + contigs_function_classify_method + '/annotations/{sample}.' + contigs_function_classify_method + '.annotations.gz',
        vMAGs_tax_detail = path + 'results/v-sample/10_summary/{sample}/vMAG_summary_info.tsv',
        vMAGs_tax_detail_filter = path + 'results/vmcr-sample/05_merge_tax_fun_depth/{sample}.vMAG_summary_info.filter.tsv',
        vMAGs_ffn_length = path + 'results/v-sample/10_summary/{sample}/Virus_annotation_results.tsv',
        vMAGs_contig_length = path + 'results/v-sample/10_summary/{sample}/final_virus.contig_length.txt',
        reads_fun_detail = path + 'results/vmcr-sample/04_function/' + reads_function_classify_method + '/{sample}.' + reads_function_classify_method + '.annotations.gz',
        merge_detail = path + 'results/vmcr-sample/05_merge_tax_fun_depth/detail_for_each_seq/{sample}.detail_for_each_seq.tsv',
        quality_method = config["Params_b_sample"]["06_bin_checkm"].get("quality_method", "checkm2"),
        MAGs_min_completeness1 = config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["MAGs_min_completeness1"],
        MAGs_max_contamination1 = config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["MAGs_max_contamination1"],
        MAGs_min_completeness2 = config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["MAGs_min_completeness2"],
        MAGs_max_contamination2 = config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["MAGs_max_contamination2"],
        read_type = READ_TYPE,
        minORFLen = config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["minORFLen"],
        checkv_quality = config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["checkv_quality"],
        KO_mode = config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["KO_mode"],
        min_KO_num_in_one_taxon = config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["min_KO_num_in_one_taxon"],
        rank = ",".join(RANKS),
        mc_consistency = path + 'results/vmcr-sample/05_merge_tax_fun_depth/MAG_contig_consistency/{sample}.mc_consistency.tsv',
        vc_consistency = path + 'results/vmcr-sample/05_merge_tax_fun_depth/MAG_contig_consistency/{sample}.vc_consistency.tsv',
        vmc_consistency = path + 'results/vmcr-sample/05_merge_tax_fun_depth/MAG_contig_consistency/{sample}.vmc_consistency.tsv',
        out_CAMI_format = path + 'results/vmcr-sample/05_merge_tax_fun_depth/Taxa_abundance/{sample}.Taxa_abundance.CAMI_format.tsv',
        CAMI_format_output = config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["CAMI_format_output"],
        output_detail = config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["output_detail"],
        mMAG_orf_depth_arg = lambda wc: f"--in_mMAG_orf_depth {path}results/b-sample/08_gather_bin_high_quality/bin_orf_depth/{wc.sample}" if gene_depth_source == "orf" else "",
        contig_orf_depth_arg = lambda wc: f"--in_contig_orf_depth {path}results/b-sample/07_contigs/contigs_orf_depth/{wc.sample}" if gene_depth_source == "orf" else "",
        viral_orf_depth_arg = lambda wc: f"--in_viral_orf_depth {path}results/v-sample/10_summary/{wc.sample}/viral_orf_depth.tsv" if gene_depth_source == "orf" else "",
    threads: config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-sample/05_merge_tax_fun_depth/{sample}.log'
    benchmark:
        path + 'benchmarks/vmcr-sample/05_merge_tax_fun_depth/{sample}.benchmark'
    shell:
        """
        echo "Start vmcr_sample_05_merge_tax_fun_depth for {wildcards.sample}" > {log}
        mkdir -p $(dirname {params.mc_consistency}) 2>{log}

        reads_miss=""
        for f in {input.reads_paired_tax_detail} {input.reads_singleton_tax_detail} \
                {params.reads_fun_detail} {input.reads_ffn_length} {input.reads_length}; do
            [ -s "$f" ] || reads_miss="$reads_miss $f"
        done

        contigs_miss=""
        for f in {params.contigs_tax_detail} {params.contigs_fun_detail} \
                {input.contigs_ffn_length} {input.contigs_depth}; do
            [ -s "$f" ] || contigs_miss="$contigs_miss $f"
        done

        mMAGs_miss=""
        for f in {input.MAGs_tax_detail} {params.MAGs_fun_detail} \
                {input.MAGs_ffn_length}; do
            [ -s "$f" ] || mMAGs_miss="$mMAGs_miss $f"
        done

        if [ -n "$mMAGs_miss" ]; then
            echo "mMAGs inputs missing/empty; passing mMAGs-related processes for {wildcards.sample}" >> {log}
        else
            echo "Filtering mMAGs for {wildcards.sample}" >> {log}
            Rscript {Dir_script_metalink}/MAGs_m_quality_filter.cmd.R \
                --MAGs_taxonomy_classify_method {params.MAGs_taxonomy_classify_method} \
                --quality_method {params.quality_method} \
                --in_MAGs_tax_detail {input.MAGs_tax_detail} \
                --MAGs_min_completeness1 {params.MAGs_min_completeness1} \
                --MAGs_max_contamination1 {params.MAGs_max_contamination1} \
                --MAGs_min_completeness2 {params.MAGs_min_completeness2} \
                --MAGs_max_contamination2 {params.MAGs_max_contamination2} \
                --out_MAGs_tax_detail {params.MAGs_tax_detail} >>{log} 2>&1

            for f in {params.MAGs_tax_detail}; do
                [ -s "$f" ] || mMAGs_miss="$mMAGs_miss $f"
            done
        fi

        vMAGs_miss=""
        for f in {input.contigs_orf_loci} {input.mags_ORF_loci} \
                {params.vMAGs_tax_detail} {params.vMAGs_ffn_length} {params.vMAGs_contig_length}; do
            [ -s "$f" ] || vMAGs_miss="$vMAGs_miss $f"
        done

        if [ -n "$vMAGs_miss" ]; then
            echo "vMAGs inputs missing/empty; passing vMAGs-related processes for {wildcards.sample}" >> {log}
        else
            echo "Filtering vMAGs for {wildcards.sample}" >> {log}
            Rscript {Dir_script_metalink}/MAGs_v_quality_filter.cmd.R \
                --in_vMAGs_tax_detail {params.vMAGs_tax_detail} \
                --checkv_quality {params.checkv_quality} \
                --out_vMAGs_tax_detail {params.vMAGs_tax_detail_filter} >>{log} 2>&1

            for f in {params.vMAGs_tax_detail_filter}; do
                [ -s "$f" ] || vMAGs_miss="$vMAGs_miss $f"
            done
        fi

        if [ -n "$vMAGs_miss" ] && [ -n "$reads_miss" ] && [ -n "$contigs_miss" ] && [ -n "$mMAGs_miss" ]; then
            echo "ERROR: reads, contigs, mMAGs and vMAGs inputs all missing/empty for {wildcards.sample}; cannot merge taxonomy/function/depth." >> {log}
            echo "  missing/empty reads inputs:$reads_miss" >> {log}
            echo "  missing/empty contigs inputs:$contigs_miss" >> {log}
            echo "  missing/empty mMAGs inputs:$mMAGs_miss" >> {log}
            echo "  missing/empty vMAGs inputs:$vMAGs_miss" >> {log}
            echo "ERROR [vmcr_sample_05_merge_tax_fun_depth] sample {wildcards.sample}: reads, contigs, mMAGs and vMAGs inputs all missing/empty; check upstream results. See log: {log}" >&2
            exit 1
        elif [ -n "$vMAGs_miss" ] && [ -n "$mMAGs_miss" ] && [ -n "$reads_miss" ] && [ -z "$contigs_miss" ]; then
            echo "No vMAGs, mMAGs and reads, but contigs present; running contigs-only merge." >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.c.cmd.R \
                {params.contig_orf_depth_arg} \
                --in_taxid_tax {params.taxid_tax} \
                --in_taxid_fun {params.taxid_fun} \
                --contigs_taxonomy_classify_method {params.contigs_taxonomy_classify_method} \
                --contigs_function_classify_method {params.contigs_function_classify_method} \
                --in_contig_tax_detail {params.contigs_tax_detail} \
                --in_contig_fun_detail {params.contigs_fun_detail} \
                --in_contig_ffn_length {input.contigs_ffn_length} \
                --in_contig_depth {input.contigs_depth} \
                --in_read_length {input.reads_length} \
                --minORFLen {params.minORFLen} \
                --KO_mode {params.KO_mode} \
                --min_KO_num_in_one_taxon {params.min_KO_num_in_one_taxon} \
                --rank {params.rank} \
                --sample_name {wildcards.sample} \
                --summary_Tax {output.summary_Tax} \
                --summary_ORF_KO {output.summary_ORF_KO} \
                --summary_ORF_Tax_KO {output.summary_ORF_Tax_KO} \
                --summary_ORF_Source {output.summary_ORF_Source} \
                --summary_ORF_Tax_Source {output.summary_ORF_Tax_Source} \
                --out_Taxa_abundance {output.Taxa_abundance} \
                --out_KO_eggnog_depth {output.KO_depth} \
                --out_KO_Taxa_SumCoverage_wide {output.KO_Taxa_SumCoverage} \
                --out_KO_Taxa_RelativeAbundance_wide {output.KO_Taxa_RelativeAbundance} \
                --CAMI_format_output {params.CAMI_format_output} \
                --out_CAMI_format {params.out_CAMI_format} \
                --output_detail {params.output_detail} \
                --threads {threads} \
                --detail {params.merge_detail} \
                --out_mode_flag {output.mode_flag} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi

        elif [ -n "$vMAGs_miss" ] && [ -n "$mMAGs_miss" ] && [ -z "$reads_miss" ] && [ -n "$contigs_miss" ]; then
            echo "No vMAGs, mMAGs and contigs, but reads present; running reads-only merge." >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.r.cmd.R \
                --reads_function_classify_method {params.reads_function_classify_method} \
                --in_read_paired_tax_detail {input.reads_paired_tax_detail} \
                --in_read_singleton_tax_detail {input.reads_singleton_tax_detail} \
                --in_taxid_tax {params.taxid_tax} \
                --in_taxid_fun {params.taxid_fun} \
                --in_KO_length_ref {params.in_KO_length_ref} \
                --in_read_fun_detail {params.reads_fun_detail} \
                --in_read_ffn_length {input.reads_ffn_length} \
                --sample_name {wildcards.sample} \
                --read_type {params.read_type} \
                --KO_mode {params.KO_mode} \
                --min_KO_num_in_one_taxon {params.min_KO_num_in_one_taxon} \
                --rank {params.rank} \
                --minORFLen {params.minORFLen} \
                --summary_Tax {output.summary_Tax} \
                --summary_ORF_KO {output.summary_ORF_KO} \
                --summary_ORF_Tax_KO {output.summary_ORF_Tax_KO} \
                --summary_ORF_Source {output.summary_ORF_Source} \
                --summary_ORF_Tax_Source {output.summary_ORF_Tax_Source} \
                --out_Taxa_abundance {output.Taxa_abundance} \
                --out_KO_eggnog_depth {output.KO_depth} \
                --out_KO_Taxa_SumCoverage_wide {output.KO_Taxa_SumCoverage} \
                --out_KO_Taxa_RelativeAbundance_wide {output.KO_Taxa_RelativeAbundance} \
                --CAMI_format_output {params.CAMI_format_output} \
                --out_CAMI_format {params.out_CAMI_format} \
                --output_detail {params.output_detail} \
                --threads {threads} \
                --detail {params.merge_detail} \
                --out_mode_flag {output.mode_flag} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi

        elif [ -n "$vMAGs_miss" ] && [ -n "$mMAGs_miss" ] && [ -z "$reads_miss" ] && [ -z "$contigs_miss" ]; then
            echo "No vMAGs and mMAGs, but reads and contigs present; running contigs-reads merge." >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.cr.cmd.R \
                {params.contig_orf_depth_arg} \
                --in_taxid_tax {params.taxid_tax} \
                --in_taxid_fun {params.taxid_fun} \
                --in_KO_length_ref {params.in_KO_length_ref} \
                --contigs_taxonomy_classify_method {params.contigs_taxonomy_classify_method} \
                --contigs_function_classify_method {params.contigs_function_classify_method} \
                --in_contig_tax_detail {params.contigs_tax_detail} \
                --in_contig_fun_detail {params.contigs_fun_detail} \
                --reads_function_classify_method {params.reads_function_classify_method} \
                --in_read_paired_tax_detail {input.reads_paired_tax_detail} \
                --in_read_singleton_tax_detail {input.reads_singleton_tax_detail} \
                --in_read_fun_detail {params.reads_fun_detail} \
                --in_contig_ffn_length {input.contigs_ffn_length} \
                --in_read_ffn_length {input.reads_ffn_length} \
                --in_contig_depth {input.contigs_depth} \
                --in_read_length {input.reads_length} \
                --sample_name {wildcards.sample} \
                --read_type {params.read_type} \
                --KO_mode {params.KO_mode} \
                --min_KO_num_in_one_taxon {params.min_KO_num_in_one_taxon} \
                --rank {params.rank} \
                --minORFLen {params.minORFLen} \
                --summary_Tax {output.summary_Tax} \
                --summary_ORF_KO {output.summary_ORF_KO} \
                --summary_ORF_Tax_KO {output.summary_ORF_Tax_KO} \
                --summary_ORF_Source {output.summary_ORF_Source} \
                --summary_ORF_Tax_Source {output.summary_ORF_Tax_Source} \
                --out_Taxa_abundance {output.Taxa_abundance} \
                --out_KO_eggnog_depth {output.KO_depth} \
                --out_KO_Taxa_SumCoverage_wide {output.KO_Taxa_SumCoverage} \
                --out_KO_Taxa_RelativeAbundance_wide {output.KO_Taxa_RelativeAbundance} \
                --CAMI_format_output {params.CAMI_format_output} \
                --out_CAMI_format {params.out_CAMI_format} \
                --output_detail {params.output_detail} \
                --threads {threads} \
                --detail {params.merge_detail} \
                --out_mode_flag {output.mode_flag} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi

        elif [ -n "$vMAGs_miss" ] && [ -z "$mMAGs_miss" ] && [ -z "$contigs_miss" ] && [ -n "$reads_miss" ]; then
            echo "mMAGs and contigs present, vMAGs and reads missing; running mMAGs-contigs merge." >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.mc.cmd.R \
                {params.mMAG_orf_depth_arg} \
                {params.contig_orf_depth_arg} \
                --in_taxid_tax {params.taxid_tax} \
                --in_taxid_fun {params.taxid_fun} \
                --MAGs_taxonomy_classify_method {params.MAGs_taxonomy_classify_method} \
                --MAGs_function_classify_method {params.MAGs_function_classify_method} \
                --in_MAGs_tax_detail {params.MAGs_tax_detail} \
                --in_MAGs_fun_detail {params.MAGs_fun_detail} \
                --contigs_taxonomy_classify_method {params.contigs_taxonomy_classify_method} \
                --contigs_function_classify_method {params.contigs_function_classify_method} \
                --in_contig_tax_detail {params.contigs_tax_detail} \
                --in_contig_fun_detail {params.contigs_fun_detail} \
                --in_contig_ffn_length {input.contigs_ffn_length} \
                --in_MAGs_ffn_length {input.MAGs_ffn_length} \
                --in_contig_depth {input.contigs_depth} \
                --in_read_length {input.reads_length} \
                --minORFLen {params.minORFLen} \
                --KO_mode {params.KO_mode} \
                --min_KO_num_in_one_taxon {params.min_KO_num_in_one_taxon} \
                --rank {params.rank} \
                --sample_name {wildcards.sample} \
                --summary_Tax {output.summary_Tax} \
                --summary_ORF_KO {output.summary_ORF_KO} \
                --summary_ORF_Tax_KO {output.summary_ORF_Tax_KO} \
                --summary_ORF_Source {output.summary_ORF_Source} \
                --summary_ORF_Tax_Source {output.summary_ORF_Tax_Source} \
                --out_Taxa_abundance {output.Taxa_abundance} \
                --out_KO_eggnog_depth {output.KO_depth} \
                --out_KO_Taxa_SumCoverage_wide {output.KO_Taxa_SumCoverage} \
                --out_KO_Taxa_RelativeAbundance_wide {output.KO_Taxa_RelativeAbundance} \
                --out_mc_consistency {params.mc_consistency} \
                --CAMI_format_output {params.CAMI_format_output} \
                --out_CAMI_format {params.out_CAMI_format} \
                --output_detail {params.output_detail} \
                --threads {threads} \
                --detail {params.merge_detail} \
                --out_mode_flag {output.mode_flag} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi

        elif [ -n "$vMAGs_miss" ] && [ -z "$mMAGs_miss" ] && [ -z "$contigs_miss" ] && [ -z "$reads_miss" ]; then
            echo "mMAGs, contigs and reads present, vMAGs missing;; running mMAGs-contigs-reads merge." >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.mcr.cmd.R \
                {params.mMAG_orf_depth_arg} \
                {params.contig_orf_depth_arg} \
                --in_taxid_tax {params.taxid_tax} \
                --in_taxid_fun {params.taxid_fun} \
                --in_KO_length_ref {params.in_KO_length_ref} \
                --MAGs_taxonomy_classify_method {params.MAGs_taxonomy_classify_method} \
                --MAGs_function_classify_method {params.MAGs_function_classify_method} \
                --in_MAGs_tax_detail {params.MAGs_tax_detail} \
                --in_MAGs_fun_detail {params.MAGs_fun_detail} \
                --contigs_taxonomy_classify_method {params.contigs_taxonomy_classify_method} \
                --contigs_function_classify_method {params.contigs_function_classify_method} \
                --in_contig_tax_detail {params.contigs_tax_detail} \
                --in_contig_fun_detail {params.contigs_fun_detail} \
                --reads_function_classify_method {params.reads_function_classify_method} \
                --in_read_paired_tax_detail {input.reads_paired_tax_detail} \
                --in_read_singleton_tax_detail {input.reads_singleton_tax_detail} \
                --in_read_fun_detail {params.reads_fun_detail} \
                --in_MAGs_ffn_length {input.MAGs_ffn_length} \
                --in_contig_ffn_length {input.contigs_ffn_length} \
                --in_read_ffn_length {input.reads_ffn_length} \
                --in_contig_depth {input.contigs_depth} \
                --sample_name {wildcards.sample} \
                --in_read_length {input.reads_length} \
                --read_type {params.read_type} \
                --KO_mode {params.KO_mode} \
                --min_KO_num_in_one_taxon {params.min_KO_num_in_one_taxon} \
                --rank {params.rank} \
                --minORFLen {params.minORFLen} \
                --summary_Tax {output.summary_Tax} \
                --summary_ORF_KO {output.summary_ORF_KO} \
                --summary_ORF_Tax_KO {output.summary_ORF_Tax_KO} \
                --summary_ORF_Source {output.summary_ORF_Source} \
                --summary_ORF_Tax_Source {output.summary_ORF_Tax_Source} \
                --out_Taxa_abundance {output.Taxa_abundance} \
                --out_KO_eggnog_depth {output.KO_depth} \
                --out_KO_Taxa_SumCoverage_wide {output.KO_Taxa_SumCoverage} \
                --out_KO_Taxa_RelativeAbundance_wide {output.KO_Taxa_RelativeAbundance} \
                --out_mc_consistency {params.mc_consistency} \
                --CAMI_format_output {params.CAMI_format_output} \
                --out_CAMI_format {params.out_CAMI_format} \
                --output_detail {params.output_detail} \
                --threads {threads} \
                --detail {params.merge_detail} \
                --out_mode_flag {output.mode_flag} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi

        elif [ -z "$vMAGs_miss" ] && [ -n "$mMAGs_miss" ] && [ -n "$reads_miss" ] && [ -z "$contigs_miss" ]; then
            echo "No mMAGs and reads, but vMAGs and contigs present; running vMAGs-contigs merge." >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.vc.cmd.R \
                {params.contig_orf_depth_arg} \
                {params.viral_orf_depth_arg} \
                --in_taxid_tax {params.taxid_tax} \
                --in_taxid_fun {params.taxid_fun} \
                --contigs_taxonomy_classify_method {params.contigs_taxonomy_classify_method} \
                --contigs_function_classify_method {params.contigs_function_classify_method} \
                --in_contig_tax_detail {params.contigs_tax_detail} \
                --in_contig_fun_detail {params.contigs_fun_detail} \
                --in_contig_ffn_length {input.contigs_ffn_length} \
                --in_contig_depth {input.contigs_depth} \
                --in_contigs_orf_loci {input.contigs_orf_loci} \
                --in_vMAGs_tax_detail {params.vMAGs_tax_detail_filter} \
                --in_vMAGs_ffn_length {params.vMAGs_ffn_length} \
                --in_vMAGs_contig_length {params.vMAGs_contig_length} \
                --sample_name {wildcards.sample} \
                --in_read_length {input.reads_length} \
                --KO_mode {params.KO_mode} \
                --min_KO_num_in_one_taxon {params.min_KO_num_in_one_taxon} \
                --rank {params.rank} \
                --minORFLen {params.minORFLen} \
                --summary_Tax {output.summary_Tax} \
                --summary_ORF_KO {output.summary_ORF_KO} \
                --summary_ORF_Tax_KO {output.summary_ORF_Tax_KO} \
                --summary_ORF_Source {output.summary_ORF_Source} \
                --summary_ORF_Tax_Source {output.summary_ORF_Tax_Source} \
                --out_Taxa_abundance {output.Taxa_abundance} \
                --out_KO_eggnog_depth {output.KO_depth} \
                --out_KO_Taxa_SumCoverage_wide {output.KO_Taxa_SumCoverage} \
                --out_KO_Taxa_RelativeAbundance_wide {output.KO_Taxa_RelativeAbundance} \
                --out_vc_consistency {params.vc_consistency} \
                --CAMI_format_output {params.CAMI_format_output} \
                --out_CAMI_format {params.out_CAMI_format} \
                --output_detail {params.output_detail} \
                --threads {threads} \
                --detail {params.merge_detail} \
                --out_mode_flag {output.mode_flag} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi

        elif [ -z "$vMAGs_miss" ] && [ -n "$mMAGs_miss" ] && [ -z "$reads_miss" ] && [ -z "$contigs_miss" ]; then
            echo "No mMAGs, but vMAGs, reads and contigs present; running vMAGs-contigs-reads merge." >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.vcr.cmd.R \
                {params.contig_orf_depth_arg} \
                {params.viral_orf_depth_arg} \
                --in_taxid_tax {params.taxid_tax} \
                --in_taxid_fun {params.taxid_fun} \
                --in_KO_length_ref {params.in_KO_length_ref} \
                --contigs_taxonomy_classify_method {params.contigs_taxonomy_classify_method} \
                --contigs_function_classify_method {params.contigs_function_classify_method} \
                --in_contig_tax_detail {params.contigs_tax_detail} \
                --in_contig_fun_detail {params.contigs_fun_detail} \
                --reads_function_classify_method {params.reads_function_classify_method} \
                --in_read_paired_tax_detail {input.reads_paired_tax_detail} \
                --in_read_singleton_tax_detail {input.reads_singleton_tax_detail} \
                --in_read_fun_detail {params.reads_fun_detail} \
                --in_contig_ffn_length {input.contigs_ffn_length} \
                --in_read_ffn_length {input.reads_ffn_length} \
                --in_contig_depth {input.contigs_depth} \
                --in_contigs_orf_loci {input.contigs_orf_loci} \
                --in_vMAGs_tax_detail {params.vMAGs_tax_detail_filter} \
                --in_vMAGs_ffn_length {params.vMAGs_ffn_length} \
                --in_vMAGs_contig_length {params.vMAGs_contig_length} \
                --sample_name {wildcards.sample} \
                --in_read_length {input.reads_length} \
                --read_type {params.read_type} \
                --KO_mode {params.KO_mode} \
                --min_KO_num_in_one_taxon {params.min_KO_num_in_one_taxon} \
                --rank {params.rank} \
                --minORFLen {params.minORFLen} \
                --summary_Tax {output.summary_Tax} \
                --summary_ORF_KO {output.summary_ORF_KO} \
                --summary_ORF_Tax_KO {output.summary_ORF_Tax_KO} \
                --summary_ORF_Source {output.summary_ORF_Source} \
                --summary_ORF_Tax_Source {output.summary_ORF_Tax_Source} \
                --out_Taxa_abundance {output.Taxa_abundance} \
                --out_KO_eggnog_depth {output.KO_depth} \
                --out_KO_Taxa_SumCoverage_wide {output.KO_Taxa_SumCoverage} \
                --out_KO_Taxa_RelativeAbundance_wide {output.KO_Taxa_RelativeAbundance} \
                --out_vc_consistency {params.vc_consistency} \
                --CAMI_format_output {params.CAMI_format_output} \
                --out_CAMI_format {params.out_CAMI_format} \
                --output_detail {params.output_detail} \
                --threads {threads} \
                --detail {params.merge_detail} \
                --out_mode_flag {output.mode_flag} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi

        elif [ -z "$vMAGs_miss" ] && [ -z "$mMAGs_miss" ] && [ -z "$contigs_miss" ] && [ -n "$reads_miss" ]; then
            echo "vMAGs, mMAGs and contigs present, reads missing; running vMAGs-mMAGs-contigs merge." >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.vmc.cmd.R \
                {params.mMAG_orf_depth_arg} \
                {params.contig_orf_depth_arg} \
                {params.viral_orf_depth_arg} \
                --in_taxid_tax {params.taxid_tax} \
                --in_taxid_fun {params.taxid_fun} \
                --MAGs_taxonomy_classify_method {params.MAGs_taxonomy_classify_method} \
                --MAGs_function_classify_method {params.MAGs_function_classify_method} \
                --in_MAGs_tax_detail {params.MAGs_tax_detail} \
                --in_MAGs_fun_detail {params.MAGs_fun_detail} \
                --contigs_taxonomy_classify_method {params.contigs_taxonomy_classify_method} \
                --contigs_function_classify_method {params.contigs_function_classify_method} \
                --in_contig_tax_detail {params.contigs_tax_detail} \
                --in_contig_fun_detail {params.contigs_fun_detail} \
                --in_MAGs_ffn_length {input.MAGs_ffn_length} \
                --in_contig_ffn_length {input.contigs_ffn_length} \
                --in_contig_depth {input.contigs_depth} \
                --in_contigs_orf_loci {input.contigs_orf_loci} \
                --in_mags_ORF_loci {input.mags_ORF_loci} \
                --in_vMAGs_tax_detail {params.vMAGs_tax_detail_filter} \
                --in_vMAGs_ffn_length {params.vMAGs_ffn_length} \
                --in_vMAGs_contig_length {params.vMAGs_contig_length} \
                --sample_name {wildcards.sample} \
                --in_read_length {input.reads_length} \
                --KO_mode {params.KO_mode} \
                --min_KO_num_in_one_taxon {params.min_KO_num_in_one_taxon} \
                --rank {params.rank} \
                --minORFLen {params.minORFLen} \
                --summary_Tax {output.summary_Tax} \
                --summary_ORF_KO {output.summary_ORF_KO} \
                --summary_ORF_Tax_KO {output.summary_ORF_Tax_KO} \
                --summary_ORF_Source {output.summary_ORF_Source} \
                --summary_ORF_Tax_Source {output.summary_ORF_Tax_Source} \
                --out_Taxa_abundance {output.Taxa_abundance} \
                --out_KO_eggnog_depth {output.KO_depth} \
                --out_KO_Taxa_SumCoverage_wide {output.KO_Taxa_SumCoverage} \
                --out_KO_Taxa_RelativeAbundance_wide {output.KO_Taxa_RelativeAbundance} \
                --out_mc_consistency {params.mc_consistency} \
                --out_vmc_consistency {params.vmc_consistency} \
                --CAMI_format_output {params.CAMI_format_output} \
                --out_CAMI_format {params.out_CAMI_format} \
                --output_detail {params.output_detail} \
                --threads {threads} \
                --detail {params.merge_detail} \
                --out_mode_flag {output.mode_flag} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi

        elif [ -z "$vMAGs_miss" ] && [ -z "$mMAGs_miss" ] && [ -z "$contigs_miss" ] && [ -z "$reads_miss" ]; then
            echo "All inputs present; running full vMAGs-mMAGs-contigs-reads merge." >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.vmcr.cmd.R \
                {params.mMAG_orf_depth_arg} \
                {params.contig_orf_depth_arg} \
                {params.viral_orf_depth_arg} \
                --in_taxid_tax {params.taxid_tax} \
                --in_taxid_fun {params.taxid_fun} \
                --in_KO_length_ref {params.in_KO_length_ref} \
                --MAGs_taxonomy_classify_method {params.MAGs_taxonomy_classify_method} \
                --MAGs_function_classify_method {params.MAGs_function_classify_method} \
                --in_MAGs_tax_detail {params.MAGs_tax_detail} \
                --in_MAGs_fun_detail {params.MAGs_fun_detail} \
                --contigs_taxonomy_classify_method {params.contigs_taxonomy_classify_method} \
                --contigs_function_classify_method {params.contigs_function_classify_method} \
                --in_contig_tax_detail {params.contigs_tax_detail} \
                --in_contig_fun_detail {params.contigs_fun_detail} \
                --reads_function_classify_method {params.reads_function_classify_method} \
                --in_read_paired_tax_detail {input.reads_paired_tax_detail} \
                --in_read_singleton_tax_detail {input.reads_singleton_tax_detail} \
                --in_read_fun_detail {params.reads_fun_detail} \
                --in_MAGs_ffn_length {input.MAGs_ffn_length} \
                --in_contig_ffn_length {input.contigs_ffn_length} \
                --in_read_ffn_length {input.reads_ffn_length} \
                --in_contig_depth {input.contigs_depth} \
                --in_contigs_orf_loci {input.contigs_orf_loci} \
                --in_mags_ORF_loci {input.mags_ORF_loci} \
                --in_vMAGs_tax_detail {params.vMAGs_tax_detail_filter} \
                --in_vMAGs_ffn_length {params.vMAGs_ffn_length} \
                --in_vMAGs_contig_length {params.vMAGs_contig_length} \
                --sample_name {wildcards.sample} \
                --in_read_length {input.reads_length} \
                --read_type {params.read_type} \
                --KO_mode {params.KO_mode} \
                --min_KO_num_in_one_taxon {params.min_KO_num_in_one_taxon} \
                --rank {params.rank} \
                --minORFLen {params.minORFLen} \
                --summary_Tax {output.summary_Tax} \
                --summary_ORF_KO {output.summary_ORF_KO} \
                --summary_ORF_Tax_KO {output.summary_ORF_Tax_KO} \
                --summary_ORF_Source {output.summary_ORF_Source} \
                --summary_ORF_Tax_Source {output.summary_ORF_Tax_Source} \
                --out_Taxa_abundance {output.Taxa_abundance} \
                --out_KO_eggnog_depth {output.KO_depth} \
                --out_KO_Taxa_SumCoverage_wide {output.KO_Taxa_SumCoverage} \
                --out_KO_Taxa_RelativeAbundance_wide {output.KO_Taxa_RelativeAbundance} \
                --out_mc_consistency {params.mc_consistency} \
                --out_vmc_consistency {params.vmc_consistency} \
                --CAMI_format_output {params.CAMI_format_output} \
                --out_CAMI_format {params.out_CAMI_format} \
                --output_detail {params.output_detail} \
                --threads {threads} \
                --detail {params.merge_detail} \
                --out_mode_flag {output.mode_flag} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi

        else
            echo "Error: Detect mMAGs/vMAGs but no available contigs for {wildcards.sample}" >> {log}
            exit 1
        fi
        """

rule vmcr_sample_05_visualize:
    priority: 40
    input:
        summary_Tax = path + 'results/vmcr-sample/05_merge_tax_fun_depth/summary/{sample}.summary_Tax.tsv',
        summary_ORF_KO = path + 'results/vmcr-sample/05_merge_tax_fun_depth/summary/{sample}.summary_ORF_KO.tsv',
        summary_ORF_Tax_KO = path + 'results/vmcr-sample/05_merge_tax_fun_depth/summary/{sample}.summary_ORF_Tax_KO.tsv',
        mode_flag = path + 'results/vmcr-sample/05_merge_tax_fun_depth/mode/{sample}.mode.tsv',
    output:
        mk = path + 'markers/vmcr-sample/05_visualize/{sample}.mk',
    params:
        prefix = path + 'results/vmcr-sample/05_visualization/{sample}',
    threads: 1
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-sample/05_visualize/{sample}.log'
    benchmark:
        path + 'benchmarks/vmcr-sample/05_visualize/{sample}.benchmark'
    shell:
        """
        mkdir -p $(dirname {params.prefix}) 2>>{log}
        missing=""
        for f in {input.summary_Tax} {input.summary_ORF_KO} {input.summary_ORF_Tax_KO}; do
            [ -s "$f" ] || missing="$missing $f"
        done
        if [ -n "$missing" ]; then
            echo "Missing/empty summary inputs:$missing; skip visualization for {wildcards.sample}" >>{log}
        else
            tax_format=$(cat {input.mode_flag})
            echo "All summary files non-empty, running visualization with TaxFormat $tax_format." >>{log}
            Rscript {Dir_script_metalink}/plot_summary.cmd.R \
                --TaxFormat $tax_format \
                -t {input.summary_Tax} \
                -k {input.summary_ORF_KO} \
                -a {input.summary_ORF_Tax_KO} \
                -o {params.prefix} \
                -f pdf \
                -s 15 \
                -w 10 -h 6 >>{log} 2>&1
        fi
        touch {output.mk}
        """

rule vmcr_sample_06_module_completeness:
    priority: 40
    input:
        KO_Taxa_RelativeAbundance = path + 'results/vmcr-sample/05_merge_tax_fun_depth/KO_Taxa_RelativeAbundance/{sample}.KO_Taxa_RelativeAbundance.Taxa.tsv',
    output:
        mk = path + 'markers/vmcr-sample/06_module_completeness/{sample}.{rank}.mk',
    params:
        KO_Taxa_RelativeAbundance_ranked = path + 'results/vmcr-sample/05_merge_tax_fun_depth/KO_Taxa_RelativeAbundance/{sample}.KO_Taxa_RelativeAbundance.Taxa.{rank}.tsv',
        KO_Taxa_SumCoverage_ranked = path + 'results/vmcr-sample/05_merge_tax_fun_depth/KO_Taxa_SumCoverage/{sample}.KO_Taxa_SumCoverage.Taxa.{rank}.tsv',
        KO_Taxa_SumCoverage = path + 'results/vmcr-sample/05_merge_tax_fun_depth/KO_Taxa_SumCoverage/{sample}.KO_Taxa_SumCoverage.Taxa.tsv',
        Module_Taxa_RA = path + 'results/vmcr-sample/06_module_completeness/{sample}/{rank}/',
        pathway_split = "TRUE",
        min_KO_num_in_one_taxon = config["Params_vmcr_sample"]["06_mclink_taxon"]["min_KO_num_in_one_taxon"],
        min_mean_KO_RA_in_one_taxon = config["Params_vmcr_sample"]["06_mclink_taxon"]["min_mean_KO_RA_in_one_taxon"],
        completeness_threshold = config["Params_vmcr_sample"]["06_mclink_taxon"]["completeness_threshold"],
        plus_scale_method = config["Params_vmcr_sample"]["06_mclink_taxon"]["plus_scale_method"],
        comma_scale_method = config["Params_vmcr_sample"]["06_mclink_taxon"]["comma_scale_method"],
        TopN = config["Params_vmcr_sample"]["06_mclink_taxon"]["TopN"],
    threads: config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-sample/06_module_completeness/{sample}.{rank}.log'
    benchmark:
        path + 'benchmarks/vmcr-sample/06_module_completeness/{sample}.{rank}.benchmark'
    shell:
        """
        mkdir -p {params.Module_Taxa_RA} 2> {log}
        if [ -s {input.KO_Taxa_RelativeAbundance} ]; then
            echo "KO_Taxa_RelativeAbundance non-empty, running mclink." >> {log}
            if [ -f "{params.KO_Taxa_RelativeAbundance_ranked}" ]; then
                inputfile="{params.KO_Taxa_RelativeAbundance_ranked}"
            else
                inputfile="{input.KO_Taxa_RelativeAbundance}"
            fi
            covfile=""
            if [ -f "{params.KO_Taxa_SumCoverage_ranked}" ]; then
                covfile="{params.KO_Taxa_SumCoverage_ranked}"
            elif [ -s "{params.KO_Taxa_SumCoverage}" ]; then
                covfile="{params.KO_Taxa_SumCoverage}"
            fi
            f_arg=""
            [ -n "$covfile" ] && f_arg="-f $covfile"
            bash {Dir_script_metalink}/mclink-scripts/mclink.taxa.sh \
                -c {threads} \
                -i $inputfile \
                $f_arg \
                -k {kegg_modules_ko_info_path} \
                -s {Dir_script_metalink}/mclink-scripts \
                -p {params.pathway_split} \
                -n {params.min_KO_num_in_one_taxon} \
                -a {params.min_mean_KO_RA_in_one_taxon} \
                -t {params.TopN} \
                -e {params.completeness_threshold} \
                -l {params.plus_scale_method} \
                -m {params.comma_scale_method} \
                -o {params.Module_Taxa_RA} >>{log} 2>&1
        else
            echo "KO_Taxa_RelativeAbundance empty/missing for {wildcards.sample}; skip vmcr_sample_03_module_completeness." >>{log}
        fi
        touch {output.mk}
        """

rule vmcr_project_00_FragGeneScanRs_stats:
    input:
        faa = expand(path + 'results/vmcr-sample/02_FragGeneScanRs_stats/{sample}_unmapped_both_merge_unmerge.faa.stats', sample=SAMPLE_INDEX),
        fna = expand(path + 'results/vmcr-sample/02_FragGeneScanRs_stats/{sample}_unmapped_both_merge_unmerge.fna.stats', sample=SAMPLE_INDEX),
        ffn = expand(path + 'results/vmcr-sample/02_FragGeneScanRs_stats/{sample}_unmapped_both_merge_unmerge.ffn.stats', sample=SAMPLE_INDEX),
    output:
        faa = temp(path + 'results/vmcr-project/00_FragGeneScanRs_stats/{project}/02_FGS_faa_stats.tsv'),
        fna = temp(path + 'results/vmcr-project/00_FragGeneScanRs_stats/{project}/02_FGS_fna_stats.tsv'),
        ffn = temp(path + 'results/vmcr-project/00_FragGeneScanRs_stats/{project}/02_FGS_ffn_stats.tsv'),
        merged_stats = path + 'results/vmcr-project/00_FragGeneScanRs_stats/{project}/02_FGS_stats.tsv',
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-project/00_FragGeneScanRs_stats/{project}/02_cat_FGS_stats.log',
    benchmark:
        path + 'benchmarks/vmcr-project/00_FragGeneScanRs_stats/{project}/02_cat_FGS_stats.benchmark'
    shell:
        """
        # Process faa.stats files
        for file1 in {input.faa}; do
            if [ -s {output.faa} ]; then
                :
            else
                echo -e "ID\tformat_faa\ttype_faa\tnum_seqs_faa\tsum_len_faa\tmin_len_faa\tavg_len_faa\tmax_len_faa" > {output.faa}
            fi
            sed 1d $file1 | awk -F '\\t' 'BEGIN {{OFS="\\t"}} {{gsub("_unmapped_both_merge_unmerge.faa.gz", "", $1); print}}' >> {output.faa}
        done 2> {log}

        # Process fna.stats files
        for file1 in {input.fna}; do
            if [ -s {output.fna} ]; then
                :
            else
                echo -e "ID\tformat_fna\ttype_fna\tnum_seqs_fna\tsum_len_fna\tmin_len_fna\tavg_len_fna\tmax_len_fna" > {output.fna}
            fi
            sed 1d $file1 | awk -F '\\t' 'BEGIN {{OFS="\\t"}} {{gsub("_unmapped_both_merge_unmerge.fna.gz", "", $1); print}}' >> {output.fna}
        done 2>> {log}

        # Process ffn.stats files
        for file1 in {input.ffn}; do
            if [ -s {output.ffn} ]; then
                :
            else
                echo -e "ID\tformat_ffn\ttype_ffn\tnum_seqs_ffn\tsum_len_ffn\tmin_len_ffn\tavg_len_ffn\tmax_len_ffn" > {output.ffn}
            fi
            sed 1d $file1 | awk -F '\\t' 'BEGIN {{OFS="\\t"}} {{gsub("_unmapped_both_merge_unmerge.ffn.gz", "", $1); print}}' >> {output.ffn}
        done 2>> {log}

        # Merge all three stats files
        python -c '
import pandas as pd
df_fna = pd.read_csv("{output.fna}", sep="\\t", header=0)
df_faa = pd.read_csv("{output.faa}", sep="\\t", header=0)
df_ffn = pd.read_csv("{output.ffn}", sep="\\t", header=0)
merged_df = df_fna.merge(df_faa, on="ID", how="outer").merge(df_ffn, on="ID", how="outer")
merged_df.to_csv("{output.merged_stats}", index=False, sep="\\t")
' 2>> {log}
        """

rule vmcr_project_01_cat_Taxa_abundance_dcast:
    input:
        Taxa_abundance = expand(path + 'results/vmcr-sample/05_merge_tax_fun_depth/Taxa_abundance/{sample}.Taxa_abundance.tsv', sample=SAMPLE_INDEX),
    output:
        out_long = path + 'results/vmcr-project/01_Taxa_Sample/{project}/Taxa_Sample.long.tsv',
    params:
        tmp_dir = path + 'results/vmcr-project/tmp/{project}/',
        prefix_wide = path + 'results/vmcr-project/01_Taxa_Sample/{project}/Taxa_Sample.wide.tsv',
    conda: config["conda_envs"]["metalink-main"]
    threads: config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["threads"]
    log: path + 'logs/vmcr-project/01_cat_Taxa_abundance_dcast/{project}.log'
    benchmark:
        path + 'benchmarks/vmcr-project/01_cat_Taxa_abundance_dcast/{project}.benchmark'
    shell:
        """
        mkdir -p {params.tmp_dir}
        printf '%s\\n' {input.Taxa_abundance} > {params.tmp_dir}/Taxa_abundance.sample.list.raw 2> {log}

        > {params.tmp_dir}/Taxa_abundance.sample.list
        while IFS= read -r file; do
            if [ -s "$file" ]; then
                printf '%s\\n' "$file" >> {params.tmp_dir}/Taxa_abundance.sample.list
            else
                echo "[WARNING] File missing or empty, skipped: $file" >> {log}
            fi
        done < {params.tmp_dir}/Taxa_abundance.sample.list.raw
        Rscript {Dir_script_metalink}/cat_KO_depth_dcast.cmd.R \
            --sample_tsv_list {params.tmp_dir}/Taxa_abundance.sample.list \
            --id_var Taxonomy \
            --value_var Taxa_ReadCount,Taxa_RelativeAbundance \
            --out_long {output.out_long} \
            --out_wide {params.prefix_wide} \
            --threads {threads} \
            > {log} 2>&1
        """

rule vmcr_project_01_Taxa_visualize:
    input:
        out_long = path + 'results/vmcr-project/01_Taxa_Sample/{project}/Taxa_Sample.long.tsv',
    output:
        mk = path + 'markers/vmcr-project/01_Taxa_visualization/{project}.mk',
    params:
        prefix = path + 'results/vmcr-project/01_Taxa_visualization/{project}',
        prefix_wide = path + 'results/vmcr-project/01_Taxa_Sample/{project}/Taxa_Sample.Taxa_ReadCount.wide.tsv',
        TopN = config["Params_vmcr_project"]["01_Taxa_visualize"]["TopN"],
    threads: 1
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-project/01_Taxa_visualization/{project}.log'
    benchmark:
        path + 'benchmarks/vmcr-project/01_Taxa_visualization/{project}.benchmark'
    shell:
        """
        mkdir -p $(dirname {params.prefix}) 2>>{log}
        missing=""
        for f in {input.out_long} {params.prefix_wide}; do
            [ -s "$f" ] || missing="$missing $f"
        done
        if [ -n "$missing" ]; then
            echo "Missing/empty inputs:$missing; skip vmcr project_01_Taxa_visualize for {wildcards.project}" >>{log}
        else
            echo "All input files non-empty, running vmcr project_01_Taxa_visualize." >>{log}
            Rscript {Dir_script_metalink}/plot_bar.cmd.R \
                --Type Taxa \
                --TopN {params.TopN} \
                --Input {params.prefix_wide} \
                --Output {params.prefix} >>{log} 2>&1
        fi
        touch {output.mk}
        """

rule vmcr_project_02_cat_KO_depth_dcast:
    input:
        KO_depth = expand(path + 'results/vmcr-sample/05_merge_tax_fun_depth/KO_depth/{sample}.KO_depth.tsv', sample=SAMPLE_INDEX),
    output:
        out_long = path + 'results/vmcr-project/02_KO_Sample/{project}/KO_Sample.long.tsv',
    params:
        tmp_dir = path + 'results/vmcr-project/tmp/{project}/',
        prefix_wide = path + 'results/vmcr-project/02_KO_Sample/{project}/KO_Sample.wide.tsv',
    threads: config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-project/02_cat_KO_depth_dcast/{project}.log'
    benchmark:
        path + 'benchmarks/vmcr-project/02_cat_KO_depth_dcast/{project}.benchmark'
    shell:
        """
        mkdir -p {params.tmp_dir}
        printf '%s\\n' {input.KO_depth} > {params.tmp_dir}/KO_depth.sample.list.raw 2> {log}

        > {params.tmp_dir}/KO_depth.sample.list
        while IFS= read -r file; do
            if [ -s "$file" ]; then
                printf '%s\\n' "$file" >> {params.tmp_dir}/KO_depth.sample.list
            else
                echo "[WARNING] File missing or empty, skipped: $file" >> {log}
            fi
        done < {params.tmp_dir}/KO_depth.sample.list.raw
        Rscript {Dir_script_metalink}/cat_KO_depth_dcast.cmd.R \
            --sample_tsv_list {params.tmp_dir}/KO_depth.sample.list \
            --id_var KO \
            --value_var KO_SumCoverage,KO_RelativeAbundance,KO_ORFNum \
            --out_long {output.out_long} \
            --out_wide {params.prefix_wide} \
            --threads  {threads} \
            > {log} 2>&1
        """

rule vmcr_project_03_community_module:
    input:
        out_long = path + 'results/vmcr-project/02_KO_Sample/{project}/KO_Sample.long.tsv',
    output:
        mk = path + 'markers/vmcr-project/03_community_module/{project}.mk',
    params:
        wide_RelativeAbundance = path + 'results/vmcr-project/02_KO_Sample/{project}/KO_Sample.KO_RelativeAbundance.wide.tsv',
        wide_SumCoverage = path + 'results/vmcr-project/02_KO_Sample/{project}/KO_Sample.KO_SumCoverage.wide.tsv',
        pathway_split = "TRUE",
        community_output = path + 'results/vmcr-project/03_Module_Sample/{project}/',
        min_sample_num_per_KO = config["Params_vmcr_project"]["03_mclink_sample"]["min_sample_num_per_KO"],
        preva = config["Params_vmcr_project"]["03_mclink_sample"]["preva"],
        abund = config["Params_vmcr_project"]["03_mclink_sample"]["abund"],
        completeness_threshold = config["Params_vmcr_project"]["03_mclink_sample"]["completeness_threshold"],
        plus_scale_method = config["Params_vmcr_project"]["03_mclink_sample"]["plus_scale_method"],
        comma_scale_method = config["Params_vmcr_project"]["03_mclink_sample"]["comma_scale_method"],
    threads: config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-project/03_community_module/{project}.log'
    benchmark:
        path + 'benchmarks/vmcr-project/03_community_module/{project}.benchmark'
    shell:
        """
        mkdir -p {params.community_output} 2> {log}
        if [ -s {params.wide_RelativeAbundance} ] && [ -s {params.wide_SumCoverage} ]; then
            echo "KO_Sample.KO_RelativeAbundance.wide.tsv and KO_Sample.KO_SumCoverage.wide.tsv non-empty, running mclink with -f." >> {log}
            bash {Dir_script_metalink}/mclink-scripts/mclink.sample.sh \
                -c {threads} \
                -i {params.wide_RelativeAbundance} \
                -f {params.wide_SumCoverage} \
                -k {kegg_modules_ko_info_path} \
                -s {Dir_script_metalink}/mclink-scripts \
                -p {params.pathway_split} \
                -n {params.min_sample_num_per_KO} \
                -r {params.preva} \
                -a {params.abund} \
                -e {params.completeness_threshold} \
                -l {params.plus_scale_method} \
                -m {params.comma_scale_method} \
                -o {params.community_output} >>{log} 2>&1
        elif [ -s {params.wide_RelativeAbundance} ]; then
            echo "KO_Sample.KO_SumCoverage.wide.tsv empty/missing, running mclink without -f." >> {log}
            bash {Dir_script_metalink}/mclink-scripts/mclink.sample.sh \
                -c {threads} \
                -i {params.wide_RelativeAbundance} \
                -k {kegg_modules_ko_info_path} \
                -s {Dir_script_metalink}/mclink-scripts \
                -p {params.pathway_split} \
                -n {params.min_sample_num_per_KO} \
                -r {params.preva} \
                -a {params.abund} \
                -e {params.completeness_threshold} \
                -l {params.plus_scale_method} \
                -m {params.comma_scale_method} \
                -o {params.community_output} >>{log} 2>&1
        else
            echo "KO_Sample.KO_RelativeAbundance.wide.tsv empty/missing for {wildcards.project}; skip MAGs_project_03_community_module." >>{log}
        fi
        touch {output.mk}
        """

rule vmcr_project_03_Fun_visualize:
    input:
        mk = path + 'markers/vmcr-project/03_community_module/{project}.mk',
    output:
        mk = path + 'markers/vmcr-project/03_Fun_visualization/{project}.mk',
    params:
        prefix = path + 'results/vmcr-project/03_Fun_visualization/{project}',
        prefix_wide = path + 'results/vmcr-project/03_Module_Sample/{project}/SumCoverage/mc_abundance_filtered_by_completeness.tsv',
        TopN = config["Params_vmcr_project"]["03_Fun_visualize"]["TopN"],
    threads: 1
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-project/03_Fun_visualization/{project}.log'
    benchmark:
        path + 'benchmarks/vmcr-project/03_Fun_visualization/{project}.benchmark'
    shell:
        """
        mkdir -p $(dirname {params.prefix}) 2>>{log}
        missing=""
        for f in {params.prefix_wide}; do
            [ -s "$f" ] || missing="$missing $f"
        done
        if [ -n "$missing" ]; then
            echo "Missing/empty inputs:$missing; skip vmcr project_03_Fun_visualize for {wildcards.project}" >>{log}
        else
            echo "All input files non-empty, running vmcr project_03_Fun_visualize." >>{log}
            Rscript {Dir_script_metalink}/plot_bar.cmd.R \
                --Type Module \
                --TopN {params.TopN} \
                --Input {params.prefix_wide} \
                --Output {params.prefix} >>{log} 2>&1
        fi
        touch {output.mk}
        """

rule vmcr_project_05_merge_tax_KO_depth:
    input:
        ko_depth = expand(path + 'results/vmcr-sample/05_merge_tax_fun_depth/KO_depth/{sample}.KO_depth.tsv', sample=SAMPLE_INDEX),
    output:
        out_long = path + 'results/vmcr-project/05_merge_tax_KO_depth/{project}/{rank}.mean.long.tsv',
    params:
        detail = lambda wc: expand(path + 'results/vmcr-sample/05_merge_tax_fun_depth/detail_for_each_seq/{sample}.detail_for_each_{rank}.tsv', sample=SAMPLE_INDEX, rank=wc.rank),  # 只展开当前 rank
        tmp_dir = path + 'results/vmcr-project/tmp/{project}/',
        prefix_wide = path + 'results/vmcr-project/05_merge_tax_KO_depth/{project}/{rank}.wide.tsv',
        preva = config["Params_vmcr_project"]["05_merge_tax_KO_depth"]["preva"],
        abund = config["Params_vmcr_project"]["05_merge_tax_KO_depth"]["abund"],
    threads: config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-project/05_merge_tax_KO_depth/{project}/{rank}.log'
    benchmark:
        path + 'benchmarks/vmcr-project/05_merge_tax_KO_depth/{project}/{rank}.benchmark'
    shell:
        """
        mkdir -p {params.tmp_dir}
        printf '%s\\n' {params.detail} > {params.tmp_dir}/detail_for_each_{wildcards.rank}.sample.list.raw 2> {log}

        > {params.tmp_dir}/detail_for_each_{wildcards.rank}.sample.list
        while IFS= read -r file; do
            if [ -s "$file" ]; then
                printf '%s\\n' "$file" >> {params.tmp_dir}/detail_for_each_{wildcards.rank}.sample.list
            else
                echo "[WARNING] File missing or empty, skipped: $file" >> {log}
            fi
        done < {params.tmp_dir}/detail_for_each_{wildcards.rank}.sample.list.raw
        Rscript {Dir_script_metalink}/cat_KO_depth_mean.cmd.R\
            --sample_tsv_list {params.tmp_dir}/detail_for_each_{wildcards.rank}.sample.list \
            --id_var KO,{wildcards.rank} \
            --value_var ORF_Num,Taxa_KO_SumCoverage,Taxa_KO_RelativeAbundance \
            --out_long {output.out_long} \
            --out_wide {params.prefix_wide} \
            --min_prevalence {params.preva} \
            --min_abundance {params.abund} \
            --threads  {threads} \
            > {log} 2>&1
        """

rule vmcr_project_05_merge_tax_Module_RelativeAbundance:
    input:
        mk = lambda wc: expand(path + 'markers/vmcr-sample/06_module_completeness/{sample}.{rank}.mk', sample=SAMPLE_INDEX, rank=wc.rank),
    output:
        out_long = path + 'results/vmcr-project/05_merge_tax_Module_RelativeAbundance/{project}/{rank}.mean.long.tsv',
    params:
        detail = lambda wc: expand(path + 'results/vmcr-sample/06_module_completeness/{sample}/{rank}/RelativeAbundance/mc_abundance.tsv', sample=SAMPLE_INDEX, rank=wc.rank),
        prefix_wide = path + 'results/vmcr-project/05_merge_tax_Module_RelativeAbundance/{project}/{rank}.wide.tsv',
        tmp_dir = path + 'results/vmcr-project/tmp/{project}/',
        preva = config["Params_vmcr_project"]["05_merge_tax_Module_RelativeAbundance"]["preva"],
        abund = config["Params_vmcr_project"]["05_merge_tax_Module_RelativeAbundance"]["abund"],
    threads: config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-project/05_merge_tax_Module_RelativeAbundance/{project}/{rank}.log'
    benchmark:
        path + 'benchmarks/vmcr-project/05_merge_tax_Module_RelativeAbundance/{project}/{rank}.benchmark'
    shell:
        """
        mkdir -p {params.tmp_dir}
        printf '%s\n' {params.detail} > {params.tmp_dir}/mc_abundance_RA_{wildcards.rank}.sample.list.raw 2> {log}

        > {params.tmp_dir}/mc_abundance_RA_{wildcards.rank}.sample.list
        while IFS= read -r file; do
            if [ -s "$file" ]; then
                printf '%s\n' "$file" >> {params.tmp_dir}/mc_abundance_RA_{wildcards.rank}.sample.list
            else
                echo "[WARNING] File missing or empty, skipped: $file" >> {log}
            fi
        done < {params.tmp_dir}/mc_abundance_RA_{wildcards.rank}.sample.list.raw

        Rscript {Dir_script_metalink}/cat_Module_depth_mean.cmd.R\
            --sample_tsv_list {params.tmp_dir}/mc_abundance_RA_{wildcards.rank}.sample.list \
            --id_var Module_Entry,{wildcards.rank} \
            --value_var Taxa_Module_RelativeAbundance \
            --out_long {output.out_long} \
            --out_wide {params.prefix_wide} \
            --min_prevalence {params.preva} \
            --min_abundance {params.abund} \
            --threads {threads} \
            >> {log} 2>&1
        """

rule vmcr_project_05_merge_tax_Module_SumCoverage:
    input:
        mk = lambda wc: expand(path + 'markers/vmcr-sample/06_module_completeness/{sample}.{rank}.mk', sample=SAMPLE_INDEX, rank=wc.rank),
    output:
        out_long = path + 'results/vmcr-project/05_merge_tax_Module_SumCoverage/{project}/{rank}.mean.long.tsv',
    params:
        detail = lambda wc: expand(path + 'results/vmcr-sample/06_module_completeness/{sample}/{rank}/SumCoverage/mc_abundance.tsv', sample=SAMPLE_INDEX, rank=wc.rank),
        prefix_wide = path + 'results/vmcr-project/05_merge_tax_Module_SumCoverage/{project}/{rank}.wide.tsv',
        tmp_dir = path + 'results/vmcr-project/tmp/{project}/',
        preva = config["Params_vmcr_project"]["05_merge_tax_Module_SumCoverage"]["preva"],
        abund = config["Params_vmcr_project"]["05_merge_tax_Module_SumCoverage"]["abund"],
    threads: config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-project/05_merge_tax_Module_SumCoverage/{project}/{rank}.log'
    benchmark:
        path + 'benchmarks/vmcr-project/05_merge_tax_Module_SumCoverage/{project}/{rank}.benchmark'
    shell:
        """
        mkdir -p {params.tmp_dir}
        printf '%s\n' {params.detail} > {params.tmp_dir}/mc_abundance_SC_{wildcards.rank}.sample.list.raw 2> {log}

        > {params.tmp_dir}/mc_abundance_SC_{wildcards.rank}.sample.list
        while IFS= read -r file; do
            if [ -s "$file" ]; then
                printf '%s\n' "$file" >> {params.tmp_dir}/mc_abundance_SC_{wildcards.rank}.sample.list
            else
                echo "[WARNING] File missing or empty, skipped: $file" >> {log}
            fi
        done < {params.tmp_dir}/mc_abundance_SC_{wildcards.rank}.sample.list.raw

        Rscript {Dir_script_metalink}/cat_Module_depth_mean.cmd.R\
            --sample_tsv_list {params.tmp_dir}/mc_abundance_SC_{wildcards.rank}.sample.list \
            --id_var Module_Entry,{wildcards.rank} \
            --value_var Taxa_Module_SumCoverage \
            --out_long {output.out_long} \
            --out_wide {params.prefix_wide} \
            --min_prevalence {params.preva} \
            --min_abundance {params.abund} \
            --threads {threads} \
            >> {log} 2>&1
        """

rule vmcr_project_06_module_completeness:
    input:
        KO_Taxa_RelativeAbundance = path + 'results/vmcr-project/05_merge_tax_KO_depth/{project}/{rank}.mean.long.tsv',
    output:
        mk = path + 'markers/vmcr-project/06_module_completeness/{project}/{rank}.mk',
    params:
        KO_Taxa_RelativeAbundance_ranked = path + 'results/vmcr-project/05_merge_tax_KO_depth/{project}/{rank}.Taxa_KO_RelativeAbundance.mean.wide.tsv',
        KO_Taxa_SumCoverage_ranked = path + 'results/vmcr-project/05_merge_tax_KO_depth/{project}/{rank}.Taxa_KO_SumCoverage.mean.wide.tsv',
        Module_Taxa_RA = path + 'results/vmcr-project/06_module_completeness/{project}/{rank}/',
        pathway_split = "TRUE",
        min_KO_num_in_one_taxon = config["Params_vmcr_project"]["06_mclink_taxon"]["min_KO_num_in_one_taxon"],
        min_mean_KO_RA_in_one_taxon = config["Params_vmcr_project"]["06_mclink_taxon"]["min_mean_KO_RA_in_one_taxon"],
        completeness_threshold = config["Params_vmcr_project"]["06_mclink_taxon"]["completeness_threshold"],
        plus_scale_method = config["Params_vmcr_project"]["06_mclink_taxon"]["plus_scale_method"],
        comma_scale_method = config["Params_vmcr_project"]["06_mclink_taxon"]["comma_scale_method"],
        TopN = config["Params_vmcr_project"]["06_mclink_taxon"]["TopN"],
    threads: config["Params_vmcr_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/vmcr-project/06_module_completeness/{project}/{rank}.log'
    benchmark:
        path + 'benchmarks/vmcr-project/06_module_completeness/{project}/{rank}.benchmark'
    shell:
        """
        mkdir -p {params.Module_Taxa_RA} 2> {log}
        if [ -s {input.KO_Taxa_RelativeAbundance} ]; then
            echo "KO_Taxa_RelativeAbundance non-empty, running mclink." >> {log}
            if [ -f "{params.KO_Taxa_RelativeAbundance_ranked}" ]; then
                inputfile="{params.KO_Taxa_RelativeAbundance_ranked}"
            else
                inputfile="{input.KO_Taxa_RelativeAbundance}"
            fi
            f_arg=""
            if [ -s "{params.KO_Taxa_SumCoverage_ranked}" ]; then
                f_arg="-f {params.KO_Taxa_SumCoverage_ranked}"
            fi
            bash {Dir_script_metalink}/mclink-scripts/mclink.taxa.sh \
                -c {threads} \
                -i $inputfile \
                $f_arg \
                -k {kegg_modules_ko_info_path} \
                -s {Dir_script_metalink}/mclink-scripts \
                -p {params.pathway_split} \
                -n {params.min_KO_num_in_one_taxon} \
                -a {params.min_mean_KO_RA_in_one_taxon} \
                -t {params.TopN} \
                -e {params.completeness_threshold} \
                -l {params.plus_scale_method} \
                -m {params.comma_scale_method} \
                -o {params.Module_Taxa_RA} >>{log} 2>&1
        else
            echo "KO_Taxa_RelativeAbundance empty/missing for {wildcards.project}; skip vmcr_project_module_completeness." >>{log}
        fi
        touch {output.mk}
        """
