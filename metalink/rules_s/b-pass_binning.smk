'''
/*
 * @Date: 2022-12-04 17:15:47
 * @LastEditors: LiuyangLi
 * @LastEditTime: 2024-10-25 16:57:02
 * @FilePath: b-pass_binning.smk
 * @Description: base mode (use externally provided bins)
 */
'''
import os
import sys

Dir_script_metalink = config["Directory"]["script"]["metalink"]
kegg_modules_ko_info_path = config["Directory"]["script"]["kegg_modules_ko_info_path"]
kraken2_taxonomy_db = config["Directory"]["database"]["kraken2_taxonomy_db"]
bin_quality_method = config["Params_b_sample"]["06_bin_checkm"].get("quality_method", "checkm2")
primary_qc_stats_dir = "checkm2_stats" if bin_quality_method == "checkm2" else "checkm_stats"
_PMR_SKIP_BASE_MAPPING = config.get('mode') == 'pmr' and config.get('skip_level', 0) >= 3

folder_checks = [
                path + 'results/',
                path + 'results/b-sample/',
                path + 'results/b-sample/06_bin_checkm2/',
                path + 'results/b-sample/08_gather_bin_high_quality/',
                path + 'results/b-sample/08_gather_bin_high_quality/bin_genome_fna_renamed/',
                path + 'results/b-sample/08_gather_bin_high_quality/' + primary_qc_stats_dir + '/'
                ]
if RUN_PROJECT_LEVEL:
    folder_checks.append(path + 'results/b-project/')
if bin_quality_method == 'checkm_checkm2':
    folder_checks.append(path + 'results/b-sample/06_bin_checkm/')

for item in folder_checks:
    if not os.path.isdir(item): os.mkdir(item)

rule b_sample_06_bin_checkm:
    input:
        in_path = lambda wildcards: SAMPLE_PATHS[wildcards.sample]["mMAG_dir"],
    output:
        mk = path + 'markers/b-sample/06_bin_checkm/{sample}.mk',
        report = path + 'results/b-sample/06_bin_checkm2/{sample}/quality_report.tsv',
    threads: config["Params_b_sample"]["06_bin_checkm"]["threads"]
    conda:
        config["conda_envs"]["metalink-binning"]
    params:
        quality_method = bin_quality_method,
        out_path = path + 'results/b-sample/06_bin_checkm/{sample}/' if bin_quality_method == 'checkm_checkm2' else path + 'results/b-sample/06_bin_checkm2/{sample}/',
        checkm2_path = path + 'results/b-sample/06_bin_checkm2/{sample}/',
        stats = path + 'results/b-sample/06_bin_checkm/{sample}/checkm_bins.Chdb.tsv' if bin_quality_method == 'checkm_checkm2' else path + 'results/b-sample/06_bin_checkm2/{sample}/checkm_bins.Chdb.tsv',
        checkm2_env = config["conda_envs"]["metalink-checkm2"],
        checkm2_db = config["Directory"]["database"]["checkm2_db"],
        genometype = 'fa',
    priority: 60
    log:
        path + 'logs/b-sample/06_bin_checkm/{sample}.bin_checkm.log'
    benchmark:
        path + 'benchmarks/b-sample/06_bin_checkm/{sample}.bin_checkm.benchmark'
    shell:
        r"""
        if [ -d "{input.in_path}" ] && [ -n "$(find -L {input.in_path} -maxdepth 1 -type f \( -name '*.fasta' -o -name '*.fa' -o -name '*.fna' \) -print -quit)" ]; then
            echo "Found bins in {input.in_path}, running quality method {params.quality_method}..." > {log}
            rm -rf {params.out_path} {params.checkm2_path} 2>> {log}
            mkdir -p {params.checkm2_path} 2>> {log}
            if [ "{params.quality_method}" = "checkm_checkm2" ]; then
                mkdir -p {params.out_path} 2>> {log}
                checkm lineage_wf -x {params.genometype} {input.in_path} {params.out_path} -t {threads} --pplacer_threads {threads} >> {log} 2>&1
                checkm qa --tab_table {params.out_path}/lineage.ms {params.out_path} -f {params.stats} -t {threads} -o 2 >> {log} 2>&1
            fi
            conda run -n {params.checkm2_env} checkm2 predict --input {input.in_path} --output-directory {params.checkm2_path} --threads {threads} --database_path {params.checkm2_db} -x {params.genometype} --force >> {log} 2>&1
        else
            echo "No bins (.fasta/.fa/.fna) found in {input.in_path}, skipping quality assessment." >> {log}
            mkdir -p {params.checkm2_path}
            printf 'Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes\n' > {output.report}
        fi
        touch {output.mk}
        """

if config["Params_b_sample"]["06_bin_gunc"].get("enable", True):
    rule b_sample_06_bin_gunc:
        input:
            mk = path + 'markers/b-sample/06_bin_checkm/{sample}.mk',
        output:
            mk = path + 'markers/b-sample/06_bin_gunc/{sample}.mk',
            report = path + 'results/b-sample/06_bin_gunc/{sample}/GUNC.progenomes_3.maxCSS_level.tsv',
        threads: config["Params_b_sample"]["06_bin_gunc"]["threads"]
        conda:
            config["conda_envs"]["metalink-gunc"]
        params:
            input_dir = lambda wildcards: SAMPLE_PATHS[wildcards.sample]["mMAG_dir"],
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
        mk_4 = path + 'markers/b-sample/06_bin_checkm/{sample}.mk',
        gunc_mk = path + 'markers/b-sample/06_bin_gunc/{sample}.mk' if config["Params_b_sample"]["06_bin_gunc"].get("enable", True) else [],
    output:
        tsv = path + 'results/b-sample/08_gather_bin_high_quality/' + primary_qc_stats_dir + '/{sample}.csv',
        report = path + 'results/b-sample/08_gather_bin_high_quality/checkm2_stats/{sample}.quality_report.tsv',
    params:
        sample = '{sample}',
        quality_method = bin_quality_method,
        input_bin_dir = lambda wildcards: SAMPLE_PATHS[wildcards.sample]["mMAG_dir"],
        min_completeness = config["Params_b_sample"]["06_bin_checkm"].get("min_completeness", 50),
        max_contamination = config["Params_b_sample"]["06_bin_checkm"].get("max_contamination", 10),
        min_quality_score = config["Params_b_sample"]["06_bin_checkm"].get("min_quality_score", 0),
        checkm_stats = path + 'results/b-sample/06_bin_checkm/{sample}/checkm_bins.Chdb.tsv' if bin_quality_method == 'checkm_checkm2' else path + 'results/b-sample/06_bin_checkm2/{sample}/checkm_bins.Chdb.tsv',
        quality_report = path + 'results/b-sample/06_bin_checkm2/{sample}/quality_report.tsv',
        gunc_report = path + 'results/b-sample/06_bin_gunc/{sample}/GUNC.progenomes_3.maxCSS_level.tsv' if config["Params_b_sample"]["06_bin_gunc"].get("enable", True) else "",
        gunc_report_arg = "--gunc-report " + path + 'results/b-sample/06_bin_gunc/{sample}/GUNC.progenomes_3.maxCSS_level.tsv' if config["Params_b_sample"]["06_bin_gunc"].get("enable", True) else "",
        bin_gunc_enable = config["Params_b_sample"]["06_bin_gunc"].get("enable", True),
        checkm2_out = path + 'results/b-sample/08_gather_bin_high_quality/checkm2_stats/{sample}.csv',
        bin_high_quality = path + 'results/b-sample/08_gather_bin_high_quality/bin_genome_fna_raw/{sample}/',
        bin_high_quality_renamed = path + 'results/b-sample/08_gather_bin_high_quality/bin_genome_fna_renamed/{sample}/',
    threads: config["Params_b_sample"]["08_bin_pyrodigal"]["threads"]
    conda:
        config["conda_envs"]["metalink-main"]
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
            python {Dir_script_metalink}/gather_bins_checkm2.py {params.sample} {params.quality_report} {params.input_bin_dir} {params.bin_high_quality} {params.bin_high_quality_renamed} {output.tsv} {output.report} {params.min_completeness} {params.max_contamination} {params.min_quality_score} --no-add-name {params.gunc_report_arg} --gunc-enable {params.bin_gunc_enable} >> {log} 2>&1
        elif [ "{params.quality_method}" = "checkm_checkm2" ] && [ -s "{params.checkm_stats}" ] && [ -s "{params.quality_report}" ]; then
            python {Dir_script_metalink}/gather_bins_checkm.py {params.sample} {params.checkm_stats} {params.input_bin_dir} {params.bin_high_quality} {params.bin_high_quality_renamed} {output.tsv} {params.min_completeness} {params.max_contamination} {params.min_quality_score} --no-add-name {params.gunc_report_arg} --gunc-enable {params.bin_gunc_enable} >> {log} 2>&1
            python {Dir_script_metalink}/gather_bins_checkm2.py {params.sample} {params.quality_report} {params.input_bin_dir} {params.bin_high_quality} {params.bin_high_quality_renamed} {params.checkm2_out} {output.report} {params.min_completeness} {params.max_contamination} {params.min_quality_score} {output.tsv} --no-add-name {params.gunc_report_arg} --gunc-enable {params.bin_gunc_enable} >> {log} 2>&1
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
    conda:
        config["conda_envs"]["metalink-main"]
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

        find -L {params.bin_high_quality_renamed} -maxdepth 1 -type f \( -name "*.fa" -o -name "*.fasta" -o -name "*.fna" \) | while IFS= read -r genome; do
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

if config["Params_b_sample"]["09_gene_depth"]["gene_depth_source"] == "orf" and not _PMR_SKIP_BASE_MAPPING:
    rule b_sample_08_bin_orf_depth:
        input:
            bam = path + 'results/b-sample/03_mapping/s/' + base_sample_mapping_method + '/{sample}.bam',
            ORF_loci = path + 'results/b-sample/08_gather_bin_high_quality/bin_orf_loci/{sample}',
        output:
            orf_depth = path + 'results/b-sample/08_gather_bin_high_quality/bin_orf_depth/{sample}',
        conda: config["conda_envs"]["metalink-main"]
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
