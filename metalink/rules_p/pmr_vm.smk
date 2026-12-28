'''
/*
 * @Date: 2026-09-20
 * @LastEditors: LiuyangLi
 * @LastEditTime: 2026-09-20
 * @FilePath: pmr_vm.smk
 * @Description: merged-reference reads chain for pmr --mags vm: one shared reference, BAM or AEMB quantification, and one integrated downstream chain (no m/v split).
 */
'''
import os
import sys

Dir_script_metalink = config["Directory"]["script"]["metalink"]
kegg_modules_ko_info_path = config["Directory"]["script"]["kegg_modules_ko_info_path"]
taxid_tax_path = config["Directory"]["database"]["taxid_tax_path"]
taxid_fun_path = config["Directory"]["database"]["taxid_fun_path"]
MAGs_taxonomy_classify_method = config["Params_m_sample"]["02_taxonomy"]["MAGs_taxonomy_classify_method"]
MAGs_function_classify_method = config["Params_m_sample"]["08_function"]["MAGs_function_classify_method"]
gene_depth_source = config["Params_b_sample"]["09_gene_depth"]["gene_depth_source"]

folder_checks = [
                path + 'results/',
                path + 'results/pmr_vm-sample/',
                path + 'results/pmr_vm-project/',
                ]
for item in folder_checks:
    if not os.path.isdir(item): os.mkdir(item)

pmr_vm_sample_mapping_method = config["Params_pmr_vm_sample"].get("03_mapping", {}).get("method", "minibwa")
pmr_vm_depth_prefix = '03_aemb' if pmr_depth_source == 'aemb' else '03_coverm'
pmr_vm_mags_depth_path = path + 'results/pmr_vm-sample/' + pmr_vm_depth_prefix + '_MAGs/{project}/{sample}.tsv'
pmr_vm_contigs_depth_path = path + 'results/pmr_vm-sample/' + pmr_vm_depth_prefix + '_contigs/{project}/{sample}.tsv'
pmr_vm_orf_depth_path = path + 'results/pmr_vm-sample/' + ('03_aemb_orf_depth' if pmr_depth_source == 'aemb' else '03_orf_depth') + '/{project}/{sample}'
#pmr_vm_sample_mapping_method=bwamem,bwamem2,strobealign,minibwa
def _pmr_vm_get_mk(wildcards, rule_type):
    if pmr_vm_sample_mapping_method == "strobealign":
        if rule_type == "index":
            return rules.pmr_vm_project_03_index_strobealign.output.mk
        else:
            return rules.pmr_vm_sample_03_mapping_strobealign.output.mk
    elif pmr_vm_sample_mapping_method == "bwamem":
        if rule_type == "index":
            return rules.pmr_vm_project_03_index_bwamem.output.mk
        else:
            return rules.pmr_vm_sample_03_mapping_bwamem.output.mk
    elif pmr_vm_sample_mapping_method == "bwamem2":
        if rule_type == "index":
            return rules.pmr_vm_project_03_index_bwamem2.output.mk
        else:
            return rules.pmr_vm_sample_03_mapping_bwamem2.output.mk
    elif pmr_vm_sample_mapping_method == "minibwa":
        if rule_type == "index":
            return rules.pmr_vm_project_03_index_minibwa.output.mk
        else:
            return rules.pmr_vm_sample_03_mapping_minibwa.output.mk
    else:
        raise ValueError(f"Unknown mapping method: {pmr_vm_sample_mapping_method}")

pmr_vm_get_03_mapping_rule_mk = lambda wc: _pmr_vm_get_mk(wc, "mapping")

pmr_vm_drep_ani = config["Params_pmr_vm_project"]["02_quality_gate"].get("drep_ani", 95)
pmr_vm_drep_suffix = "99" if pmr_vm_drep_ani == 99 else "95"
pmr_vm_drep_dir = path + 'results/m-project/01_drep_project_' + pmr_vm_drep_suffix + '/{project}/dereplicated_genomes/'
pmr_vm_drep_rep_col = "dRep_" + pmr_vm_drep_suffix + "_representative"
pmr_vm_drep_mk = path + 'markers/m-project/01_drep_project_' + pmr_vm_drep_suffix + '/{project}.mk'


def _pmr_vm_project_07_iphop_get_suffix():
    # custom_MAGs_dir still belongs to Params_v_project (v-p chain); pmr_vm mirrors
    # the same four-way dispatch. pmr --mags vm runs both m-p (dRep products) and
    # v-p, so all four branches (none/auto_drep99/auto_drep95/custom) are allowed.
    custom = config["Params_v_project"]["07_iPHoP"]["custom_MAGs_dir"]
    if custom == "none":
        return "none"
    if custom in ("auto_drep99", "auto_drep95"):
        return custom
    if not os.path.isdir(custom):
        raise ValueError(f"[ERROR] custom_MAGs_dir '{custom}' does not exist or is not a directory.")
    fna_files = [f for f in os.listdir(custom) if f.endswith('.fna')]
    if not fna_files:
        raise ValueError(f"[ERROR] custom_MAGs_dir '{custom}' contains no *.fna files.")
    return "custom"

pmr_vm_iphop_suffix = _pmr_vm_project_07_iphop_get_suffix()




def pmr_vm_summary_input(wildcards):
    # the project-level vMAG_summary_info.tsv is a side effect of the
    # v_project_10_summary_* rules (only their mk is a declared output), so a
    # fresh DAG has no producer for it: depend on the tsv once it exists, and
    # on the summary marker otherwise.
    f = path + 'results/v-project/10_summary/' + pmr_vm_iphop_suffix + '/{project}/vMAG_summary_info.tsv'.format(project=wildcards.project)
    if os.path.exists(f):
        return f
    return path + 'markers/v-project/10_summary/' + pmr_vm_iphop_suffix + '/{project}.mk'.format(project=wildcards.project)

# the mask_viral marker ({project}.mask_viral.mk) also matches the gate
# marker pattern ({project}.mk); prefer mask_viral for such files
ruleorder: pmr_vm_project_02_mask_viral > pmr_vm_project_02_quality_gate

rule pmr_vm_project_02_quality_gate:
    input:
        m_tax = path + 'results/m-project/04_summary/{project}/mMAG_summary_info.tsv',
        v_tax = lambda wildcards: pmr_vm_summary_input(wildcards),
        # declare the project vclust output so the gate cannot read the
        # clusters_fna directory before v_project_01_vclust has filled it
        vclust_fna = path + 'results/v-project/06_vclust/{project}/vMAGs_vclust.fna',
    output:
        m_filter = path + 'results/pmr_vm-project/02_quality_gate/{project}.mMAG_summary_info.filter.tsv',
        v_filter = path + 'results/pmr_vm-project/02_quality_gate/{project}.vMAG_summary_info.filter.tsv',
        m_genome_list = path + 'results/pmr_vm-project/02_quality_gate/{project}.mMAGs_dRep.gated.list',
        v_genome_list = path + 'results/pmr_vm-project/02_quality_gate/{project}.vMAGs_gated.list',
        gated_fna = path + 'results/pmr_vm-project/02_quality_gate/{project}.vMAGs_vclust.gated.fna',
        mk = path + 'markers/pmr_vm-project/02_quality_gate/{project}.mk',
    params:
        MAGs_taxonomy_classify_method = MAGs_taxonomy_classify_method,
        quality_method = config["Params_b_sample"]["06_bin_checkm"].get("quality_method", "checkm2"),
        MAGs_min_completeness1 = config["Params_pmr_vm_project"]["02_quality_gate"]["MAGs_min_completeness1"],
        MAGs_max_contamination1 = config["Params_pmr_vm_project"]["02_quality_gate"]["MAGs_max_contamination1"],
        MAGs_min_completeness2 = config["Params_pmr_vm_project"]["02_quality_gate"]["MAGs_min_completeness2"],
        MAGs_max_contamination2 = config["Params_pmr_vm_project"]["02_quality_gate"]["MAGs_max_contamination2"],
        checkv_quality = config["Params_pmr_vm_project"]["02_quality_gate"]["checkv_quality"],
        v_tax_tsv = path + 'results/v-project/10_summary/' + pmr_vm_iphop_suffix + '/{project}/vMAG_summary_info.tsv',
        vclust_dir = path + 'results/v-project/06_vclust/{project}/vMAGs_clusters_fna/',
        gated_dir = path + 'results/pmr_vm-project/02_quality_gate/{project}.vMAGs_gated',
        gated_rep_list = path + 'results/pmr_vm-project/02_quality_gate/{project}.vMAGs_vclust.gated.list',
        drep_rep_col = pmr_vm_drep_rep_col,
    conda: config["conda_envs"]["metalink-main"]
    priority: 1
    threads: 1
    log:
        path + 'logs/pmr_vm-project/02_quality_gate/{project}.02_quality_gate.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/02_quality_gate/{project}.02_quality_gate.benchmark'
    shell:
        """
        mkdir -p $(dirname {log}) 2>/dev/null
        Rscript {Dir_script_metalink}/MAGs_m_quality_filter.cmd.R \
            --MAGs_taxonomy_classify_method {params.MAGs_taxonomy_classify_method} \
            --quality_method {params.quality_method} \
            --in_MAGs_tax_detail {input.m_tax} \
            --MAGs_min_completeness1 {params.MAGs_min_completeness1} \
            --MAGs_max_contamination1 {params.MAGs_max_contamination1} \
            --MAGs_min_completeness2 {params.MAGs_min_completeness2} \
            --MAGs_max_contamination2 {params.MAGs_max_contamination2} \
            --drep_rep_col {params.drep_rep_col} \
            --out_MAGs_tax_detail {output.m_filter} > {log} 2>&1
        Rscript {Dir_script_metalink}/MAGs_v_quality_filter.cmd.R \
            --in_vMAGs_tax_detail {params.v_tax_tsv} \
            --checkv_quality {params.checkv_quality} \
            --out_vMAGs_tax_detail {output.v_filter} >> {log} 2>&1

        # sequence-level gated genome lists drive the reference chain; rewrite
        # them (and the gated dir/fna) only when the genome set actually changed,
        # so taxonomy-only reruns do not retrigger masking/indexing/mapping.
        # The .list/.gated.fna are declared outputs and are wiped before every
        # rerun of this rule; the non-declared .shadow copies survive and carry
        # the timestamp of the last genuine set change.
        awk -F'\t' -v rep_col="{params.drep_rep_col}" 'NR==1{{c=0; for(i=1;i<=NF;i++) if($i==rep_col) c=i; next}} {{if(c==0) print $1; else if($c!="dRep_non_representative" && $c!="") print $c}}' {output.m_filter} | sort -u > {output.m_genome_list}.tmp 2>> {log}
        if [ ! -f {output.m_genome_list}.shadow ]; then _gate_reason="m shadow missing (first run or legacy workdir)";
        elif ! cmp -s {output.m_genome_list}.tmp {output.m_genome_list}.shadow; then _gate_reason="mMAG set changed";
        else _gate_reason=""; fi
        if [ -n "$_gate_reason" ]; then
            echo "[INFO] rewrite gated mMAG list: ${{_gate_reason}}" >> {log}
            mv {output.m_genome_list}.tmp {output.m_genome_list}
            cp -p {output.m_genome_list} {output.m_genome_list}.shadow
        else
            echo "[INFO] gated mMAG set unchanged; restore {output.m_genome_list} with the timestamp of the last genuine change" >> {log}
            mv {output.m_genome_list}.tmp {output.m_genome_list}
            touch -r {output.m_genome_list}.shadow {output.m_genome_list}
        fi

        awk -F'\t' 'NR>1{{print $1}}' {output.v_filter} | sort -u > {output.v_genome_list}.tmp 2>> {log}
        if [ ! -d {params.gated_dir} ]; then _gate_reason="gated_dir missing";
        elif [ ! -f {output.v_genome_list}.shadow ]; then _gate_reason="v shadow missing (first run or legacy workdir)";
        elif ! cmp -s {output.v_genome_list}.tmp {output.v_genome_list}.shadow; then _gate_reason="vMAG set changed";
        else _gate_reason=""; fi
        if [ -n "$_gate_reason" ]; then
            echo "[INFO] rewrite gated vMAGs: ${{_gate_reason}}" >> {log}
            mv {output.v_genome_list}.tmp {output.v_genome_list}
            cp -p {output.v_genome_list} {output.v_genome_list}.shadow
            mkdir -p {params.gated_dir} 2>> {log}
            rm -f {params.gated_dir}/*.fna 2>> {log}
            > {output.gated_fna}.tmp
            while read g; do
                for f in {params.vclust_dir}/"$g".fna; do
                    [ -e "$f" ] || continue
                    ln -sf "$f" {params.gated_dir}/"$g".fna
                    cat "$f" >> {output.gated_fna}.tmp
                done
            done < {output.v_genome_list}
            mv {output.gated_fna}.tmp {output.gated_fna}
        else
            echo "[INFO] gated vMAG set unchanged; restore {output.v_genome_list} and {output.gated_fna} with the timestamp of the last genuine change" >> {log}
            mv {output.v_genome_list}.tmp {output.v_genome_list}
            # gated_fna is a declared output and was wiped before this rerun;
            # rebuild it from the (non-declared) gated dir in list order
            > {output.gated_fna}.tmp
            while read g; do
                f={params.gated_dir}/"$g".fna
                [ -e "$f" ] && cat "$f" >> {output.gated_fna}.tmp
            done < {output.v_genome_list}
            mv {output.gated_fna}.tmp {output.gated_fna}
            touch -r {output.v_genome_list}.shadow {output.v_genome_list} {output.gated_fna}
        fi
        n_mpass=$(($(wc -l < {output.m_filter}) - 1))
        n_mMAG=$(wc -l < {output.m_genome_list})
        n_vMAG=$(wc -l < {output.v_genome_list})
        find {params.gated_dir} -maxdepth 1 -name '*.fna' -printf '%f\n' | sed 's/\.fna$//' | sort > {params.gated_rep_list} 2>> {log}
        n_vrep=$(wc -l < {params.gated_rep_list})
        echo "[INFO] project {wildcards.project}: $n_mpass mMAG(s) passed the quality gate ({wildcards.project}.mMAG_summary_info.filter.tsv); $n_mMAG dereplicated representative(s) used as the mapping reference ({wildcards.project}.mMAGs_dRep.gated.list)." | tee -a {log} >&2
        echo "[INFO] project {wildcards.project}: $n_vMAG vMAG(s) passed the quality gate ({wildcards.project}.vMAG_summary_info.filter.tsv); $n_vrep vclust cluster representative(s) used as the mapping reference ({wildcards.project}.vMAGs_vclust.gated.list)." | tee -a {log} >&2
        touch {output.mk}
        """

rule pmr_vm_project_02_mask_viral:
    input:
        mk_m = pmr_vm_drep_mk,
        m_gated_list = path + 'results/pmr_vm-project/02_quality_gate/{project}.mMAGs_dRep.gated.list',
        v_gated_list = path + 'results/pmr_vm-project/02_quality_gate/{project}.vMAGs_gated.list',
        mk_v10 = expand(path + 'markers/v-sample/10_summary/{sample}.mk', sample=SAMPLE_INDEX),
        orf_loci = expand(path + 'results/b-sample/08_gather_bin_high_quality/bin_orf_loci/{sample}', sample=SAMPLE_INDEX),
    output:
        masked_dir = directory(path + 'results/pmr_vm-project/02_quality_gate/{project}.mMAGs_masked_genomes'),
        intervals = path + 'results/pmr_vm-project/02_quality_gate/{project}.viral_intervals.bed',
        excluded_orfs = path + 'results/pmr_vm-project/02_quality_gate/{project}.excluded_ORFs.txt',
        fully_viral = path + 'results/pmr_vm-project/02_quality_gate/{project}.fully_viral_contigs.txt',
        mk = path + 'markers/pmr_vm-project/02_quality_gate/{project}.mask_viral.mk',
    params:
        MAGs_folder = pmr_vm_drep_dir,
        virus_summaries = expand(path + 'results/v-sample/10_summary/{sample}/vMAG_summary_info.tsv', sample=SAMPLE_INDEX),
        summaries_list = path + 'results/pmr_vm-project/02_quality_gate/{project}.virus_summaries.list',
        loci_list = path + 'results/pmr_vm-project/02_quality_gate/{project}.orf_loci.list',
        mags_include_tsv = path + 'results/pmr_vm-project/02_quality_gate/{project}.mMAG_summary_info.filter.tsv',
        vmags_include_tsv = path + 'results/pmr_vm-project/02_quality_gate/{project}.vMAG_summary_info.filter.tsv',
    conda: config["conda_envs"]["metalink-main"]
    priority: 1
    threads: 1
    log:
        path + 'logs/pmr_vm-project/02_quality_gate/{project}.02_mask_viral.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/02_quality_gate/{project}.02_mask_viral.benchmark'
    shell:
        """
        printf '%s\\n' {params.virus_summaries} > {params.summaries_list} 2> {log}
        printf '%s\\n' {input.orf_loci} > {params.loci_list} 2>> {log}
        python {Dir_script_metalink}/pmr_vm_mask_viral.py \
            --mags_folder {params.MAGs_folder} \
            --virus_summaries {params.summaries_list} \
            --orf_loci {params.loci_list} \
            --out_genomes_dir {output.masked_dir} \
            --out_intervals_bed {output.intervals} \
            --out_excluded_orfs {output.excluded_orfs} \
            --out_fully_viral_contigs {output.fully_viral} \
            --mags_include_tsv {params.mags_include_tsv} \
            --vmags_include_tsv {params.vmags_include_tsv} >> {log} 2>&1
        touch {output.mk}
        """

rule pmr_vm_project_03_build_ref:
    input:
        mk_mask = path + 'markers/pmr_vm-project/02_quality_gate/{project}.mask_viral.mk',
        vMAGs_vclust = path + 'results/pmr_vm-project/02_quality_gate/{project}.vMAGs_vclust.gated.fna',
    output:
        mMAGs_vMAGs = path + 'results/pmr_vm-project/03_index/{project}.mMAGs_vMAGs.fna',
        genomes_dir = directory(path + 'results/pmr_vm-project/03_index/{project}.mMAGs_vMAGs_genomes'),
        mk = path + 'markers/pmr_vm-project/03_index/{project}.build_ref.mk',
    params:
        # mMAGs with viral regions masked (N) and fully-viral contigs dropped
        MAGs_folder = path + 'results/pmr_vm-project/02_quality_gate/{project}.mMAGs_masked_genomes/',
        vMAGs_folder = path + 'results/pmr_vm-project/02_quality_gate/{project}.vMAGs_gated/',
    conda: config["conda_envs"]["metalink-main"]
    priority: 1
    threads: 1
    log:
        path + 'logs/pmr_vm-project/03_index/{project}.03_build_ref.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/03_index/{project}.03_build_ref.benchmark'
    shell:
        """
        mkdir -p {output.genomes_dir} 2> {log}
        rm -f {output.genomes_dir}/*.fna 2>> {log}

        # Genome ID conflict check between the mMAG and vMAG sides: contig
        # headers (first column of >header lines) and genome file basenames
        # (coverm genome IDs) must be disjoint, otherwise the merged reference
        # and the per-genome link directory would silently collide.
        find -L {params.MAGs_folder} -maxdepth 1 -type f \\( -name '*.fa' -o -name '*.fna' \\) -print0 2>/dev/null \
            | xargs -0 -r cat 2>/dev/null | grep '^>' | awk '{{print $1}}' | sed 's/^>//' | sort -u > {output.genomes_dir}/.mMAG.seqids || true
        grep '^>' {input.vMAGs_vclust} 2>/dev/null | awk '{{print $1}}' | sed 's/^>//' | sort -u > {output.genomes_dir}/.vMAG.seqids || true
        comm -12 {output.genomes_dir}/.mMAG.seqids {output.genomes_dir}/.vMAG.seqids > {output.genomes_dir}/.conflict.seqids

        find -L {params.MAGs_folder} -maxdepth 1 -type f \\( -name '*.fa' -o -name '*.fna' \\) -printf '%f\\n' 2>/dev/null \
            | sed 's/\\.[^.]*$//' | sort -u > {output.genomes_dir}/.mMAG.gids
        find -L {params.vMAGs_folder} -maxdepth 1 -type f -name '*.fna' -printf '%f\\n' 2>/dev/null \
            | sed 's/\\.[^.]*$//' | sort -u > {output.genomes_dir}/.vMAG.gids
        comm -12 {output.genomes_dir}/.mMAG.gids {output.genomes_dir}/.vMAG.gids > {output.genomes_dir}/.conflict.gids

        # Report how many genomes passed the quality gate on each side before merging.
        n_mMAG=$(wc -l < {output.genomes_dir}/.mMAG.gids)
        n_vMAG=$(wc -l < {output.genomes_dir}/.vMAG.gids)
        echo "[INFO] project {wildcards.project}: $n_mMAG mMAG(s) and $n_vMAG vMAG(s) passed the quality gate and will be merged into the reference." | tee -a {log} >&2
        if [ "$n_mMAG" -eq 0 ] || [ "$n_vMAG" -eq 0 ]; then
            echo "[WARNING] project {wildcards.project}: one genome set is empty (mMAGs=$n_mMAG, vMAGs=$n_vMAG); the merged reference will contain only one side. Downstream results will lack the missing side." | tee -a {log} >&2
        fi

        if [ -s {output.genomes_dir}/.conflict.seqids ] || [ -s {output.genomes_dir}/.conflict.gids ]; then
            echo "ERROR: genome ID conflicts between mMAGs and vMAGs for {wildcards.project}." >> {log}
            if [ -s {output.genomes_dir}/.conflict.seqids ]; then
                echo "Conflicting contig/sequence IDs:" >> {log}
                cat {output.genomes_dir}/.conflict.seqids >> {log}
            fi
            if [ -s {output.genomes_dir}/.conflict.gids ]; then
                echo "Conflicting genome file basenames:" >> {log}
                cat {output.genomes_dir}/.conflict.gids >> {log}
            fi
            echo "ERROR [pmr_vm_project_03_build_ref] project {wildcards.project}: genome ID conflicts between mMAGs and vMAGs; rename genomes on one side before merging. See log: {log}" >&2
            exit 1
        fi
        rm -f {output.genomes_dir}/.mMAG.seqids {output.genomes_dir}/.vMAG.seqids \
            {output.genomes_dir}/.conflict.seqids {output.genomes_dir}/.mMAG.gids \
            {output.genomes_dir}/.vMAG.gids {output.genomes_dir}/.conflict.gids

        # merged reference: mMAGs (dRep project 95) + vMAGs (vclust representatives)
        find -L {params.MAGs_folder} -maxdepth 1 -type f \\( -name '*.fa' -o -name '*.fna' \\) -print0 2>/dev/null \
            | xargs -0 -r cat > {output.mMAGs_vMAGs} 2>> {log}
        cat {input.vMAGs_vclust} >> {output.mMAGs_vMAGs} 2>> {log}

        if [ ! -s {output.mMAGs_vMAGs} ]; then
            echo "ERROR: merged reference is empty for {wildcards.project}; no mMAGs and no vMAGs found." >> {log}
            echo "ERROR [pmr_vm_project_03_build_ref] project {wildcards.project}: both mMAG and vMAG genome sets are empty. See log: {log}" >&2
            exit 1
        fi

        # per-genome link directory with a unified .fna extension for coverm genome
        for f in {params.MAGs_folder}/*.fa {params.MAGs_folder}/*.fna; do
            [ -e "$f" ] || continue
            b=$(basename "$f")
            ln -sf "$f" {output.genomes_dir}/"${{b%.*}}.fna"
        done
        for f in {params.vMAGs_folder}/*.fna; do
            [ -e "$f" ] || continue
            b=$(basename "$f")
            ln -sf "$f" {output.genomes_dir}/"${{b%.*}}.fna"
        done
        touch {output.mk}
        """

if pmr_depth_source == 'bam':
    rule pmr_vm_project_03_index_bwamem:
        input:
            mMAGs_vMAGs = path + 'results/pmr_vm-project/03_index/{project}.mMAGs_vMAGs.fna',
        output:
            mk = path + 'markers/pmr_vm-project/03_index/bwamem/{project}.mk',
        params:
            prefix = path + 'results/pmr_vm-project/03_index/bwamem/{project}.mMAGs_vMAGs',
        conda: config["conda_envs"]["metalink-main"]
        priority: 1
        threads: config["Params_pmr_vm_sample"]["03_mapping"]["threads"]
        log:
            path + 'logs/pmr_vm-project/03_index/bwamem/{project}.03_index.log'
        benchmark:
            path + 'benchmarks/pmr_vm-project/03_index/bwamem/{project}.03_index.benchmark'
        shell:
            """
            mkdir -p $(dirname {params.prefix}) 2> {log}
            bwa index -p {params.prefix} {input.mMAGs_vMAGs} 2>> {log}
            touch {output.mk}
            """

    rule pmr_vm_sample_03_mapping_bwamem:
        input:
            r1 = path + 'results/b-sample/01_trim/{sample}_trimmed_1.fastq.gz',
            r2 = path + 'results/b-sample/01_trim/{sample}_trimmed_2.fastq.gz',
            mk = path + 'markers/pmr_vm-project/03_index/bwamem/{project}.mk',
        output:
            bam = path + 'results/pmr_vm-sample/03_mapping/bwamem/{project}/{sample}.bam',
            mk = path + 'markers/pmr_vm-sample/03_mapping/bwamem/{project}/{sample}.mk',
        params:
            prefix = path + 'results/pmr_vm-project/03_index/bwamem/{project}.mMAGs_vMAGs',
            sort_mem = config["Params_pmr_vm_sample"]["03_mapping"].get("samtools_sort_mem", "2G"),
            mapping_extra_args = config["Params_pmr_vm_sample"]["03_mapping"]["extra_args"],
        conda: config["conda_envs"]["metalink-main"]
        priority: 60
        threads: config["Params_pmr_vm_sample"]["03_mapping"]["threads"]
        log:
            path + 'logs/pmr_vm-sample/03_mapping/bwamem/{project}/{sample}.03_mapping.log'
        benchmark:
            path + 'benchmarks/pmr_vm-sample/03_mapping/bwamem/{project}/{sample}.03_mapping.benchmark'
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

    rule pmr_vm_project_03_index_bwamem2:
        input:
            mMAGs_vMAGs = path + 'results/pmr_vm-project/03_index/{project}.mMAGs_vMAGs.fna',
        output:
            mk = path + 'markers/pmr_vm-project/03_index/bwamem2/{project}.mk',
        params:
            prefix = path + 'results/pmr_vm-project/03_index/bwamem2/{project}.mMAGs_vMAGs',
        conda: config["conda_envs"]["metalink-main"]
        priority: 1
        threads: config["Params_pmr_vm_sample"]["03_mapping"]["threads"]
        log:
            path + 'logs/pmr_vm-project/03_index/bwamem2/{project}.03_index.log'
        benchmark:
            path + 'benchmarks/pmr_vm-project/03_index/bwamem2/{project}.03_index.benchmark'
        shell:
            """
            mkdir -p $(dirname {params.prefix}) 2> {log}
            bwa-mem2 index -p {params.prefix} {input.mMAGs_vMAGs} >> {log} 2>&1
            touch {output.mk}
            """

    rule pmr_vm_sample_03_mapping_bwamem2:
        input:
            r1 = path + 'results/b-sample/01_trim/{sample}_trimmed_1.fastq.gz',
            r2 = path + 'results/b-sample/01_trim/{sample}_trimmed_2.fastq.gz',
            mk = path + 'markers/pmr_vm-project/03_index/bwamem2/{project}.mk',
        output:
            bam = path + 'results/pmr_vm-sample/03_mapping/bwamem2/{project}/{sample}.bam',
            mk = path + 'markers/pmr_vm-sample/03_mapping/bwamem2/{project}/{sample}.mk',
        params:
            prefix = path + 'results/pmr_vm-project/03_index/bwamem2/{project}.mMAGs_vMAGs',
            sort_mem = config["Params_pmr_vm_sample"]["03_mapping"].get("samtools_sort_mem", "2G"),
            mapping_extra_args = config["Params_pmr_vm_sample"]["03_mapping"]["extra_args"],
        conda: config["conda_envs"]["metalink-main"]
        priority: 60
        threads: config["Params_pmr_vm_sample"]["03_mapping"]["threads"]
        log:
            path + 'logs/pmr_vm-sample/03_mapping/bwamem2/{project}/{sample}.03_mapping.log'
        benchmark:
            path + 'benchmarks/pmr_vm-sample/03_mapping/bwamem2/{project}/{sample}.03_mapping.benchmark'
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

    rule pmr_vm_project_03_index_minibwa:
        input:
            mMAGs_vMAGs = path + 'results/pmr_vm-project/03_index/{project}.mMAGs_vMAGs.fna',
        output:
            mk = path + 'markers/pmr_vm-project/03_index/minibwa/{project}.mk',
        params:
            prefix = path + 'results/pmr_vm-project/03_index/minibwa/{project}.mMAGs_vMAGs',
        conda: config["conda_envs"]["metalink-main"]
        priority: 1
        threads: config["Params_pmr_vm_sample"]["03_mapping"]["threads"]
        log:
            path + 'logs/pmr_vm-project/03_index/minibwa/{project}.03_index.log'
        benchmark:
            path + 'benchmarks/pmr_vm-project/03_index/minibwa/{project}.03_index.benchmark'
        shell:
            """
            mkdir -p $(dirname {params.prefix}) 2> {log}
            minibwa index {input.mMAGs_vMAGs} {params.prefix} -t {threads} 2>> {log}
            touch {output.mk}
            """

    rule pmr_vm_sample_03_mapping_minibwa:
        input:
            r1 = path + 'results/b-sample/01_trim/{sample}_trimmed_1.fastq.gz',
            r2 = path + 'results/b-sample/01_trim/{sample}_trimmed_2.fastq.gz',
            mk = path + 'markers/pmr_vm-project/03_index/minibwa/{project}.mk',
        output:
            bam = path + 'results/pmr_vm-sample/03_mapping/minibwa/{project}/{sample}.bam',
            mk = path + 'markers/pmr_vm-sample/03_mapping/minibwa/{project}/{sample}.mk',
        params:
            prefix = path + 'results/pmr_vm-project/03_index/minibwa/{project}.mMAGs_vMAGs',
            sort_mem = config["Params_pmr_vm_sample"]["03_mapping"].get("samtools_sort_mem", "2G"),
            mapping_extra_args = config["Params_pmr_vm_sample"]["03_mapping"]["extra_args"],
        conda: config["conda_envs"]["metalink-main"]
        priority: 60
        threads: config["Params_pmr_vm_sample"]["03_mapping"]["threads"]
        log:
            path + 'logs/pmr_vm-sample/03_mapping/minibwa/{project}/{sample}.03_mapping.log'
        benchmark:
            path + 'benchmarks/pmr_vm-sample/03_mapping/minibwa/{project}/{sample}.03_mapping.benchmark'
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

    rule pmr_vm_project_03_index_strobealign:
        input:
            mMAGs_vMAGs = path + 'results/pmr_vm-project/03_index/{project}.mMAGs_vMAGs.fna',
            r1 = expand(path + 'results/b-sample/01_trim/{sample}_trimmed_1.fastq.gz', sample=SAMPLE_INDEX),
        output:
            mk = path + 'markers/pmr_vm-project/03_index/strobealign/{project}.mk',
        params:
            len_lst = path + 'results/pmr_vm-project/03_index/strobealign/{project}.unique_scaled_length.txt',
        conda: config["conda_envs"]["metalink-main"]
        threads: config["Params_pmr_vm_sample"]["03_mapping"]["threads"]
        log:
            path + 'logs/pmr_vm-project/03_index/strobealign/{project}.03_index.log'
        benchmark:
            path + 'benchmarks/pmr_vm-project/03_index/strobealign/{project}.03_index.benchmark'
        shell:
            """
            mkdir -p $(dirname {params.len_lst}) 2> {log}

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
                strobealign --create-index -t {threads} -r $L {input.mMAGs_vMAGs}
            done >> {log} 2>&1

            touch {output.mk}
            """

    rule pmr_vm_sample_03_mapping_strobealign:
        input:
            r1 = path + 'results/b-sample/01_trim/{sample}_trimmed_1.fastq.gz',
            r2 = path + 'results/b-sample/01_trim/{sample}_trimmed_2.fastq.gz',
            mk = path + 'markers/pmr_vm-project/03_index/strobealign/{project}.mk',
        output:
            bam = path + 'results/pmr_vm-sample/03_mapping/strobealign/{project}/{sample}.bam',
            mk = path + 'markers/pmr_vm-sample/03_mapping/strobealign/{project}/{sample}.mk',
        params:
            mMAGs_vMAGs = path + 'results/pmr_vm-project/03_index/{project}.mMAGs_vMAGs.fna',
            sort_mem = config["Params_pmr_vm_sample"]["03_mapping"].get("samtools_sort_mem", "2G"),
            mapping_extra_args = config["Params_pmr_vm_sample"]["03_mapping"]["extra_args"],
        conda: config["conda_envs"]["metalink-main"]
        priority: 60
        threads: config["Params_pmr_vm_sample"]["03_mapping"]["threads"]
        log:
            path + 'logs/pmr_vm-sample/03_mapping/strobealign/{project}/{sample}.03_mapping.log'
        benchmark:
            path + 'benchmarks/pmr_vm-sample/03_mapping/strobealign/{project}/{sample}.03_mapping.benchmark'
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
            (strobealign --use-index -t {threads} -r $ScaledLength {params.mapping_extra_args} {params.mMAGs_vMAGs} {input.r1} {input.r2} \
                2> {log} \
                | samtools sort -@ {threads} -m {params.sort_mem} -o {output.bam}) >> {log} 2>&1
            touch {output.mk}
            """

    rule pmr_vm_sample_03_coverm_MAGs:
        input:
            mk = pmr_vm_get_03_mapping_rule_mk,
            bam = path + 'results/pmr_vm-sample/03_mapping/' + pmr_vm_sample_mapping_method + '/{project}/{sample}.bam',
        output:
            out_coverm = path + 'results/pmr_vm-sample/03_coverm_MAGs/{project}/{sample}.tsv',
        threads: config["Params_pmr_vm_sample"]["03_coverm_MAGs"]["threads"]
        conda: config["conda_envs"]["metalink-main"]
        priority: 80
        params:
            genomes_dir = path + 'results/pmr_vm-project/03_index/{project}.mMAGs_vMAGs_genomes',
            genometype = "fna",
            method = config["Params_pmr_vm_sample"]["03_coverm_MAGs"]["method"],
            min_read_percent_identity = config["Params_pmr_vm_sample"]["03_coverm_MAGs"]["min_read_percent_identity"],
            min_read_aligned_length = config["Params_pmr_vm_sample"]["03_coverm_MAGs"]["min_read_aligned_length"],
            contig_end_exclusion = config["Params_pmr_vm_sample"]["03_coverm_MAGs"]["contig_end_exclusion"],
            extra_args = config["Params_pmr_vm_sample"]["03_coverm_MAGs"]["extra_args"],
        log:
            path + 'logs/pmr_vm-sample/03_coverm_MAGs/{project}/{sample}.03_coverm_MAGs.log'
        benchmark:
            path + 'benchmarks/pmr_vm-sample/03_coverm_MAGs/{project}/{sample}.03_coverm_MAGs.benchmark'
        shell:
            """
            if [ -d "{params.genomes_dir}" ]; then
                genomes_dir={params.genomes_dir}
            else
                echo "The directory genomes_dir is not exist."
            fi > {log} 2>&1

            if [ -z "$(ls -A $genomes_dir)" ]; then
                echo "The directory genomes_dir is empty, pass."
                touch {output.out_coverm}
            else
                echo "Calculating MAGs+vMAGs abundance..."
                coverm genome \
                    -t {threads} \
                    -m {params.method} \
                    --min-read-percent-identity {params.min_read_percent_identity} \
                    --min-read-aligned-length {params.min_read_aligned_length} \
                    --contig-end-exclusion {params.contig_end_exclusion} \
                    --bam-files {input.bam} \
                    --genome-fasta-directory $genomes_dir \
                    -x {params.genometype} \
                    -o {output.out_coverm} {params.extra_args}
            fi >> {log} 2>&1
            """

    rule pmr_vm_sample_03_coverm_contigs:
        priority: 80
        input:
            mk = pmr_vm_get_03_mapping_rule_mk,
            bam = path + 'results/pmr_vm-sample/03_mapping/' + pmr_vm_sample_mapping_method + '/{project}/{sample}.bam',
        output:
            out_coverm = path + 'results/pmr_vm-sample/03_coverm_contigs/{project}/{sample}.tsv',
        conda: config["conda_envs"]["metalink-main"]
        threads: config["Params_pmr_vm_sample"]["03_coverm_contigs"]["threads"]
        params:
            method = config["Params_pmr_vm_sample"]["03_coverm_contigs"]["method"],
            min_read_percent_identity = config["Params_pmr_vm_sample"]["03_coverm_contigs"]["min_read_percent_identity"],
            min_read_aligned_length = config["Params_pmr_vm_sample"]["03_coverm_contigs"]["min_read_aligned_length"],
            contig_end_exclusion = config["Params_pmr_vm_sample"]["03_coverm_contigs"]["contig_end_exclusion"],
            extra_args = config["Params_pmr_vm_sample"]["03_coverm_contigs"]["extra_args"],
        log:
            path + 'logs/pmr_vm-sample/03_coverm_contigs/{project}/{sample}.03_coverm_contigs.log'
        benchmark:
            path + 'benchmarks/pmr_vm-sample/03_coverm_contigs/{project}/{sample}.03_coverm_contigs.benchmark'
        shell:
            """
            echo "Calculating genes abundance..." > {log} 2>&1
            coverm contig \
                -t {threads} \
                -m {params.method} \
                --min-read-percent-identity {params.min_read_percent_identity} \
                --min-read-aligned-length {params.min_read_aligned_length} \
                --contig-end-exclusion {params.contig_end_exclusion} \
                --output-format dense \
                --bam-files {input.bam} \
                -o {output.out_coverm} {params.extra_args} >> {log} 2>&1
            """

    if gene_depth_source == "orf":
        rule pmr_vm_sample_03_orf_depth:
            """Compute per-ORF mean depth from the combined mMAG+vMAG BAM and ORF coordinates."""
            input:
                bam = path + 'results/pmr_vm-sample/03_mapping/' + pmr_vm_sample_mapping_method + '/{project}/{sample}.bam',
                host_ORF_loci = path + 'results/m-project/04_summary/{project}/bin_orf_loci.gz',
                virus_annotation = path + 'results/v-project/10_summary/' + pmr_vm_iphop_suffix + '/{project}/Virus_annotation_results.tsv',
            output:
                orf_depth = path + 'results/pmr_vm-sample/03_orf_depth/{project}/{sample}.tsv',
                mMAG_orf_depth = path + 'results/pmr_vm-sample/03_orf_depth/{project}/{sample}.mMAG.tsv',
                vMAG_orf_depth = path + 'results/pmr_vm-sample/03_orf_depth/{project}/{sample}.vMAG.tsv',
            conda:
                config["conda_envs"]["metalink-main"]
            params:
                min_read_percent_identity = config["Params_b_sample"]["09_gene_depth"]["min_read_percent_identity"],
                min_read_aligned_length = config["Params_b_sample"]["09_gene_depth"]["min_read_aligned_length"],
            threads: config["Params_pmr_vm_sample"]["03_coverm_contigs"]["threads"]
            log:
                path + 'logs/pmr_vm-sample/03_orf_depth/{project}/{sample}.log'
            benchmark:
                path + 'benchmarks/pmr_vm-sample/03_orf_depth/{project}/{sample}.benchmark'
            shell:
                """
                host_tmp={output.orf_depth}.host_loci.tmp
                virus_tmp={output.orf_depth}.virus_loci.tmp
                host_depth={output.mMAG_orf_depth}
                virus_depth={output.vMAG_orf_depth}
                rm -f "$host_tmp" "$virus_tmp"
                if [ -s {input.host_ORF_loci} ]; then zcat {input.host_ORF_loci} > "$host_tmp" 2>> {log}; fi
                if [ -s {input.virus_annotation} ]; then cp {input.virus_annotation} "$virus_tmp" 2>> {log}; fi
                if [ -s {input.bam} ] && [ -s "$host_tmp" ]; then
                    python {Dir_script_metalink}/compute_orf_depth.py \
                        --bam {input.bam} \
                        --orf-loci "$host_tmp" \
                        --input-format orf_loci \
                        --min-read-percent-identity {params.min_read_percent_identity} \
                        --min-read-aligned-length {params.min_read_aligned_length} \
                        --threads {threads} \
                        --skip-missing-contigs \
                        --out "$host_depth" >> {log} 2>&1
                else
                    printf 'qaccver\tORFLen\tAvg_fold\n' > "$host_depth"
                fi
                if [ -s {input.bam} ] && [ -s "$virus_tmp" ]; then
                    python {Dir_script_metalink}/compute_orf_depth.py \
                        --bam {input.bam} \
                        --orf-loci "$virus_tmp" \
                        --input-format virus_annotation \
                        --viral-contig-from-genome \
                        --min-read-percent-identity {params.min_read_percent_identity} \
                        --min-read-aligned-length {params.min_read_aligned_length} \
                        --threads {threads} \
                        --skip-missing-contigs \
                        --out "$virus_depth" >> {log} 2>&1
                else
                    printf 'qaccver\tORFLen\tAvg_fold\n' > "$virus_depth"
                fi
                cat "$host_depth" > {output.orf_depth}
                tail -n +2 "$virus_depth" >> {output.orf_depth}
                rm -f "$host_tmp" "$virus_tmp"
                """

rule pmr_vm_project_04_merge:
    input:
        coverm = expand(pmr_vm_mags_depth_path, project=PROJECT_INDEX, sample=SAMPLE_INDEX),
        m_tax = path + 'results/pmr_vm-project/02_quality_gate/{project}.mMAG_summary_info.filter.tsv',
        v_tax = path + 'results/pmr_vm-project/02_quality_gate/{project}.vMAG_summary_info.filter.tsv',
    output:
        merge_file = path + 'results/pmr_vm-project/04_summary/{project}/mMAG_vMAG_species_abundance_matrix.tsv',
    threads: config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    params:
        tmp_dir = path + 'results/pmr_vm-project/04_summary/{project}/tmp_multi_MAGs_Sample/',
    log:
        path + 'logs/pmr_vm-project/04_summary/{project}.04_merge.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/04_summary/{project}.04_merge.benchmark'
    shell:
        """
        rm -rf {params.tmp_dir}
        mkdir -p {params.tmp_dir}
        for f in {input.coverm}; do
            if [ -s "$f" ]; then
                cp "$f" {params.tmp_dir}/
            else
                echo "[WARNING] File missing or empty, skipped: $f"
            fi
        done > {log} 2>&1
        Rscript {Dir_script_metalink}/merge_multi_MAGs_Sample_depth.cmd.R \
            -u {params.tmp_dir} \
            --tax_table {input.m_tax},{input.v_tax} \
            -o {output} >> {log} 2>&1
        rm -rf {params.tmp_dir}
        """

rule pmr_vm_sample_05_merge_tax_fun_depth:
    priority: 30
    input:
        merge_file = path + 'results/pmr_vm-project/04_summary/{project}/mMAG_vMAG_species_abundance_matrix.tsv',
        MAGs_depth = pmr_vm_mags_depth_path,
        contigs_depth = pmr_vm_contigs_depth_path,
        mk_gate = path + 'markers/pmr_vm-project/02_quality_gate/{project}.mk',
        vMAGs_summary_mk = path + 'markers/v-project/10_summary/done/{project}.mk',
        mMAG_orf_depth = pmr_vm_orf_depth_path + '.mMAG.tsv' if gene_depth_source == "orf" else [],
        vMAG_orf_depth = pmr_vm_orf_depth_path + '.vMAG.tsv' if gene_depth_source == "orf" else [],
    output:
        summary_Tax = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/summary/{sample}.summary_Tax.tsv',
        summary_ORF_KO = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/summary/{sample}.summary_ORF_KO.tsv',
        summary_ORF_Tax_KO = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/summary/{sample}.summary_ORF_Tax_KO.tsv',
        summary_ORF_Source = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/summary/{sample}.summary_ORF_Source.tsv',
        summary_ORF_Tax_Source = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/summary/{sample}.summary_ORF_Tax_Source.tsv',
        KO_depth = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/KO_depth/{sample}.KO_depth.tsv',
        Taxa_abundance = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/Taxa_abundance/{sample}.Taxa_abundance.tsv',
        KO_Taxa_SumCoverage = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/KO_Taxa_SumCoverage/{sample}.KO_Taxa_SumCoverage.Taxa.tsv',
        KO_Taxa_RelativeAbundance = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/KO_Taxa_RelativeAbundance/{sample}.KO_Taxa_RelativeAbundance.Taxa.tsv',
    params:
        taxid_tax = taxid_tax_path,
        taxid_fun = taxid_fun_path,
        MAGs_taxonomy_classify_method = MAGs_taxonomy_classify_method,
        MAGs_function_classify_method = MAGs_function_classify_method,
        MAGs_tax_detail = path + 'results/pmr_vm-project/02_quality_gate/{project}.mMAG_summary_info.filter.tsv',
        MAGs_fun_detail = path + 'results/m-project/04_summary/{project}/MAGs_protein.' + MAGs_function_classify_method + '.annotations.gz',
        MAGs_ffn_length = path + 'results/m-project/04_summary/{project}/bin_ffn_length.gz',
        vMAGs_tax_detail = path + 'results/v-project/10_summary/' + pmr_vm_iphop_suffix + '/{project}/vMAG_summary_info.tsv',
        vMAGs_tax_detail_filter = path + 'results/pmr_vm-project/02_quality_gate/{project}.vMAG_summary_info.filter.tsv',
        vMAGs_ffn_length = path + 'results/v-project/10_summary/' + pmr_vm_iphop_suffix + '/{project}/Virus_annotation_results.tsv',
        excluded_orfs = path + 'results/pmr_vm-project/02_quality_gate/{project}.excluded_ORFs.txt',
        merge_detail = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/detail_for_each_seq/{sample}.detail_for_each_seq.tsv',
        minORFLen = config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["minORFLen"],
        KO_mode = config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["KO_mode"],
        min_KO_num_in_one_taxon = config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["min_KO_num_in_one_taxon"],
        rank = ",".join(RANKS),
        out_CAMI_format = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/Taxa_abundance/{sample}.Taxa_abundance.CAMI_format.tsv',
        CAMI_format_output = config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["CAMI_format_output"],
        output_detail = config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["output_detail"],
        mMAG_orf_depth_arg = lambda wc: "--in_mMAG_orf_depth " + pmr_vm_orf_depth_path.format(project=wc.project, sample=wc.sample) + ".mMAG.tsv" if gene_depth_source == "orf" else "",
        viral_orf_depth_arg = lambda wc: "--in_viral_orf_depth " + pmr_vm_orf_depth_path.format(project=wc.project, sample=wc.sample) + ".vMAG.tsv" if gene_depth_source == "orf" else "",
    threads: config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/pmr_vm-project/05_merge_tax_fun_depth/{project}/{sample}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/05_merge_tax_fun_depth/{project}/{sample}.benchmark'
    shell:
        """
        echo "Start pmr_vm_sample_05_merge_tax_fun_depth for {wildcards.sample}" > {log}

        mMAGs_miss=""
        for f in {params.MAGs_tax_detail} {params.MAGs_fun_detail} \
                {params.MAGs_ffn_length} {input.MAGs_depth} {input.contigs_depth}; do
            [ -s "$f" ] || mMAGs_miss="$mMAGs_miss $f"
        done

        if [ -n "$mMAGs_miss" ]; then
            echo "mMAGs inputs missing/empty; passing mMAGs-related processes for {wildcards.sample}" >> {log}
        else
            for f in {params.MAGs_tax_detail}; do
                [ -s "$f" ] || mMAGs_miss="$mMAGs_miss $f"
            done
        fi

        vMAGs_miss=""
        for f in {params.vMAGs_tax_detail} {params.vMAGs_ffn_length} \
                {input.MAGs_depth} {input.contigs_depth}; do
            [ -s "$f" ] || vMAGs_miss="$vMAGs_miss $f"
        done

        if [ -n "$vMAGs_miss" ]; then
            echo "vMAGs inputs missing/empty; passing vMAGs-related processes for {wildcards.sample}" >> {log}
        else
            for f in {params.vMAGs_tax_detail_filter}; do
                [ -s "$f" ] || vMAGs_miss="$vMAGs_miss $f"
            done
        fi

        if [ -n "$vMAGs_miss" ] && [ -n "$mMAGs_miss" ]; then
            echo "ERROR: both mMAGs and vMAGs inputs missing/empty for {wildcards.sample}; cannot merge taxonomy/function/depth." >> {log}
            echo "  missing/empty mMAGs inputs:$mMAGs_miss" >> {log}
            echo "  missing/empty vMAGs inputs:$vMAGs_miss" >> {log}
            echo "ERROR [pmr_vm_sample_05_merge_tax_fun_depth] sample {wildcards.sample}: both mMAGs and vMAGs inputs missing/empty; check upstream m-project/v-project results. See log: {log}" >&2
            exit 1

        elif [ -n "$mMAGs_miss" ] && [ -z "$vMAGs_miss" ]; then
            echo "mMAGs inputs missing/empty; falling back to pmr_v-mode (vMAGs only) for {wildcards.sample}" >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.pmr_v.cmd.R \
                {params.viral_orf_depth_arg} \
                --in_taxid_tax {params.taxid_tax} \
                --in_vMAGs_tax_detail {params.vMAGs_tax_detail_filter} \
                --in_vMAGs_ffn_length {params.vMAGs_ffn_length} \
                --in_MAGs_depth {input.MAGs_depth} \
                --in_contig_depth {input.contigs_depth} \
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
                --detail {params.merge_detail} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi

        elif [ -n "$vMAGs_miss" ] && [ -z "$mMAGs_miss" ]; then
            echo "vMAGs inputs missing/empty; falling back to pmr_m-mode (mMAGs only) for {wildcards.sample}" >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.pmr_m.cmd.R \
                {params.mMAG_orf_depth_arg} \
                --in_taxid_fun {params.taxid_fun} \
                --MAGs_taxonomy_classify_method {params.MAGs_taxonomy_classify_method} \
                --MAGs_function_classify_method {params.MAGs_function_classify_method} \
                --in_MAGs_tax_detail {params.MAGs_tax_detail} \
                --in_MAGs_fun_detail {params.MAGs_fun_detail} \
                --in_MAGs_depth {input.MAGs_depth} \
                --in_MAGs_ffn_length {params.MAGs_ffn_length} \
                --in_contig_depth {input.contigs_depth} \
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
                --detail {params.merge_detail} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi

        else
            echo "vMAGs and mMAGs present, running pmr_vm vMAGs-mMAGs merge." >> {log}
            Rscript {Dir_script_metalink}/combine_taxonomy_function_depth.pmr_vm.cmd.R \
                {params.mMAG_orf_depth_arg} \
                {params.viral_orf_depth_arg} \
                --in_excluded_ORFs {params.excluded_orfs} \
                --in_taxid_tax {params.taxid_tax} \
                --in_taxid_fun {params.taxid_fun} \
                --MAGs_taxonomy_classify_method {params.MAGs_taxonomy_classify_method} \
                --MAGs_function_classify_method {params.MAGs_function_classify_method} \
                --in_MAGs_tax_detail {params.MAGs_tax_detail} \
                --in_MAGs_fun_detail {params.MAGs_fun_detail} \
                --in_MAGs_depth {input.MAGs_depth} \
                --in_MAGs_ffn_length {params.MAGs_ffn_length} \
                --in_contig_depth {input.contigs_depth} \
                --in_vMAGs_tax_detail {params.vMAGs_tax_detail_filter} \
                --in_vMAGs_ffn_length {params.vMAGs_ffn_length} \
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
                --detail {params.merge_detail} >>{log} 2>&1
            if [ "{params.output_detail}" = "True" ]; then
                pigz -p {threads} -r -f {params.merge_detail} > {params.merge_detail}.gz 2>> {log}
            fi
        fi
        """

rule pmr_vm_sample_05_visualize:
    priority: 40
    input:
        summary_Tax = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/summary/{sample}.summary_Tax.tsv',
        summary_ORF_KO = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/summary/{sample}.summary_ORF_KO.tsv',
        summary_ORF_Tax_KO = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/summary/{sample}.summary_ORF_Tax_KO.tsv',
    output:
        mk = path + 'markers/pmr_vm-sample/05_visualize/{project}/{sample}.mk',
    params:
        prefix = path + 'results/pmr_vm-sample/05_visualization/{project}/{sample}',
    threads: 1
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/pmr_vm-sample/05_visualize/{project}/{sample}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-sample/05_visualize/{project}/{sample}.benchmark'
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
            echo "All summary files non-empty, running pmr_vm visualization." >>{log}
            Rscript {Dir_script_metalink}/plot_summary.cmd.R \
                --TaxFormat pmr \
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

rule pmr_vm_sample_06_module_completeness:
    priority: 40
    input:
        KO_Taxa_RelativeAbundance = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/KO_Taxa_RelativeAbundance/{sample}.KO_Taxa_RelativeAbundance.Taxa.tsv',
    output:
        mk = path + 'markers/pmr_vm-sample/06_module_completeness/{project}/{sample}.{rank}.mk',
    params:
        KO_Taxa_RelativeAbundance_ranked = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/KO_Taxa_RelativeAbundance/{sample}.KO_Taxa_RelativeAbundance.Taxa.{rank}.tsv',
        KO_Taxa_SumCoverage_ranked = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/KO_Taxa_SumCoverage/{sample}.KO_Taxa_SumCoverage.Taxa.{rank}.tsv',
        KO_Taxa_SumCoverage = path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/KO_Taxa_SumCoverage/{sample}.KO_Taxa_SumCoverage.Taxa.tsv',
        Module_Taxa_RA = path + 'results/pmr_vm-sample/06_module_completeness/{project}/{sample}/{rank}/',
        pathway_split = "TRUE",
        min_KO_num_in_one_taxon = config["Params_pmr_vm_sample"]["06_mclink_taxon"]["min_KO_num_in_one_taxon"],
        min_mean_KO_RA_in_one_taxon = config["Params_pmr_vm_sample"]["06_mclink_taxon"]["min_mean_KO_RA_in_one_taxon"],
        completeness_threshold = config["Params_pmr_vm_sample"]["06_mclink_taxon"]["completeness_threshold"],
        plus_scale_method = config["Params_pmr_vm_sample"]["06_mclink_taxon"]["plus_scale_method"],
        comma_scale_method = config["Params_pmr_vm_sample"]["06_mclink_taxon"]["comma_scale_method"],
        TopN = config["Params_pmr_vm_sample"]["06_mclink_taxon"]["TopN"],
    threads: config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/pmr_vm-sample/06_module_completeness/{project}/{sample}.{rank}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-sample/06_module_completeness/{project}/{sample}.{rank}.benchmark'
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
            echo "KO_Taxa_RelativeAbundance empty/missing for {wildcards.sample}; skip pmr_vm_sample_06_module_completeness." >>{log}
        fi
        touch {output.mk}
        """

rule pmr_vm_project_01_cat_Taxa_abundance_dcast:
    input:
        Taxa_abundance = expand(path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/Taxa_abundance/{sample}.Taxa_abundance.tsv', project=PROJECT_INDEX, sample=SAMPLE_INDEX),
    output:
        out_long = path + 'results/pmr_vm-project/01_Taxa_Sample/{project}/Taxa_Sample.long.tsv',
    params:
        tmp_dir = path + 'results/pmr_vm-project/tmp/{project}/',
        prefix_wide = path + 'results/pmr_vm-project/01_Taxa_Sample/{project}/Taxa_Sample.wide.tsv',
    conda: config["conda_envs"]["metalink-main"]
    threads: config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["threads"]
    log: path + 'logs/pmr_vm-project/01_cat_Taxa_abundance_dcast/{project}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/01_cat_Taxa_abundance_dcast/{project}.benchmark'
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
            --value_var Taxa_SumCoverage,Taxa_RelativeAbundance \
            --out_long {output.out_long} \
            --out_wide {params.prefix_wide} \
            --threads {threads} \
            > {log} 2>&1
        """

rule pmr_vm_project_01_Taxa_visualize:
    input:
        out_long = path + 'results/pmr_vm-project/01_Taxa_Sample/{project}/Taxa_Sample.long.tsv',
    output:
        mk = path + 'markers/pmr_vm-project/01_Taxa_visualization/{project}.mk',
    params:
        prefix = path + 'results/pmr_vm-project/01_Taxa_visualization/{project}',
        prefix_wide = path + 'results/pmr_vm-project/01_Taxa_Sample/{project}/Taxa_Sample.Taxa_SumCoverage.wide.tsv',
        TopN = config["Params_pmr_vm_project"]["01_Taxa_visualize"]["TopN"],
    threads: 1
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/pmr_vm-project/01_Taxa_visualization/{project}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/01_Taxa_visualization/{project}.benchmark'
    shell:
        """
        mkdir -p $(dirname {params.prefix}) 2>>{log}
        missing=""
        for f in {input.out_long} {params.prefix_wide}; do
            [ -s "$f" ] || missing="$missing $f"
        done
        if [ -n "$missing" ]; then
            echo "Missing/empty inputs:$missing; skip pmr_vm project_01_Taxa_visualize for {wildcards.project}" >>{log}
        else
            echo "All input files non-empty, running pmr_vm project_01_Taxa_visualize." >>{log}
            Rscript {Dir_script_metalink}/plot_bar.cmd.R \
                --Type Taxa \
                --TopN {params.TopN} \
                --Input {params.prefix_wide} \
                --Output {params.prefix} >>{log} 2>&1
        fi
        touch {output.mk}
        """

rule pmr_vm_project_02_cat_KO_depth_dcast:
    input:
        KO_depth = expand(path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/KO_depth/{sample}.KO_depth.tsv', project=PROJECT_INDEX, sample=SAMPLE_INDEX),
    output:
        out_long = path + 'results/pmr_vm-project/02_KO_Sample/{project}/KO_Sample.long.tsv',
    params:
        tmp_dir = path + 'results/pmr_vm-project/tmp/{project}/',
        prefix_wide = path + 'results/pmr_vm-project/02_KO_Sample/{project}/KO_Sample.wide.tsv',
    threads: config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/pmr_vm-project/02_cat_KO_depth_dcast/{project}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/02_cat_KO_depth_dcast/{project}.benchmark'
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

rule pmr_vm_project_03_community_module:
    input:
        out_long = path + 'results/pmr_vm-project/02_KO_Sample/{project}/KO_Sample.long.tsv',
    output:
        mk = path + 'markers/pmr_vm-project/03_community_module/{project}.mk',
    params:
        wide_RelativeAbundance = path + 'results/pmr_vm-project/02_KO_Sample/{project}/KO_Sample.KO_RelativeAbundance.wide.tsv',
        wide_SumCoverage = path + 'results/pmr_vm-project/02_KO_Sample/{project}/KO_Sample.KO_SumCoverage.wide.tsv',
        pathway_split = "TRUE",
        community_output = path + 'results/pmr_vm-project/03_Module_Sample/{project}/',
        min_sample_num_per_KO = config["Params_pmr_vm_project"]["03_mclink_sample"]["min_sample_num_per_KO"],
        preva = config["Params_pmr_vm_project"]["03_mclink_sample"]["preva"],
        abund = config["Params_pmr_vm_project"]["03_mclink_sample"]["abund"],
        completeness_threshold = config["Params_pmr_vm_project"]["03_mclink_sample"]["completeness_threshold"],
        plus_scale_method = config["Params_pmr_vm_project"]["03_mclink_sample"]["plus_scale_method"],
        comma_scale_method = config["Params_pmr_vm_project"]["03_mclink_sample"]["comma_scale_method"],
    threads: config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/pmr_vm-project/03_community_module/{project}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/03_community_module/{project}.benchmark'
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
            echo "KO_Sample.KO_RelativeAbundance.wide.tsv empty/missing for {wildcards.project}; skip pmr_vm_project_03_community_module." >>{log}
        fi
        touch {output.mk}
        """

rule pmr_vm_project_03_Fun_visualize:
    input:
        mk = path + 'markers/pmr_vm-project/03_community_module/{project}.mk',
    output:
        mk = path + 'markers/pmr_vm-project/03_Fun_visualization/{project}.mk',
    params:
        prefix = path + 'results/pmr_vm-project/03_Fun_visualization/{project}',
        prefix_wide = path + 'results/pmr_vm-project/03_Module_Sample/{project}/SumCoverage/mc_abundance_filtered_by_completeness.tsv',
        TopN = config["Params_pmr_vm_project"]["03_Fun_visualize"]["TopN"],
    threads: 1
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/pmr_vm-project/03_Fun_visualization/{project}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/03_Fun_visualization/{project}.benchmark'
    shell:
        """
        mkdir -p $(dirname {params.prefix}) 2>>{log}
        missing=""
        for f in {params.prefix_wide}; do
            [ -s "$f" ] || missing="$missing $f"
        done
        if [ -n "$missing" ]; then
            echo "Missing/empty inputs:$missing; skip pmr_vm project_03_Fun_visualize for {wildcards.project}" >>{log}
        else
            echo "All input files non-empty, running pmr_vm project_03_Fun_visualize." >>{log}
            Rscript {Dir_script_metalink}/plot_bar.cmd.R \
                --Type Module \
                --TopN {params.TopN} \
                --Input {params.prefix_wide} \
                --Output {params.prefix} >>{log} 2>&1
        fi
        touch {output.mk}
        """

rule pmr_vm_project_05_merge_tax_KO_depth:
    input:
        ko_depth = expand(path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/KO_depth/{sample}.KO_depth.tsv', project=PROJECT_INDEX, sample=SAMPLE_INDEX),
    output:
        out_long = path + 'results/pmr_vm-project/05_merge_tax_KO_depth/{project}/{rank}.mean.long.tsv',
    params:
        detail = lambda wc: expand(path + 'results/pmr_vm-sample/05_merge_tax_fun_depth/{project}/detail_for_each_seq/{sample}.detail_for_each_{rank}.tsv', project=PROJECT_INDEX, sample=SAMPLE_INDEX, rank=wc.rank),  # 只展开当前 rank
        tmp_dir = path + 'results/pmr_vm-project/tmp/{project}/',
        prefix_wide = path + 'results/pmr_vm-project/05_merge_tax_KO_depth/{project}/{rank}.wide.tsv',
        preva = config["Params_pmr_vm_project"]["05_merge_tax_KO_depth"]["preva"],
        abund = config["Params_pmr_vm_project"]["05_merge_tax_KO_depth"]["abund"],
    threads: config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/pmr_vm-project/05_merge_tax_KO_depth/{project}/{rank}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/05_merge_tax_KO_depth/{project}/{rank}.benchmark'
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

rule pmr_vm_project_05_merge_tax_Module_RelativeAbundance:
    input:
        mk = lambda wc: expand(path + 'markers/pmr_vm-sample/06_module_completeness/{project}/{sample}.{rank}.mk', project=PROJECT_INDEX, sample=SAMPLE_INDEX, rank=wc.rank),
    output:
        out_long = path + 'results/pmr_vm-project/05_merge_tax_Module_RelativeAbundance/{project}/{rank}.mean.long.tsv',
    params:
        detail = lambda wc: expand(path + 'results/pmr_vm-sample/06_module_completeness/{project}/{sample}/{rank}/RelativeAbundance/mc_abundance.tsv', project=PROJECT_INDEX, sample=SAMPLE_INDEX, rank=wc.rank),
        prefix_wide = path + 'results/pmr_vm-project/05_merge_tax_Module_RelativeAbundance/{project}/{rank}.wide.tsv',
        tmp_dir = path + 'results/pmr_vm-project/tmp/{project}/',
        preva = config["Params_pmr_vm_project"]["05_merge_tax_Module_RelativeAbundance"]["preva"],
        abund = config["Params_pmr_vm_project"]["05_merge_tax_Module_RelativeAbundance"]["abund"],
    threads: config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/pmr_vm-project/05_merge_tax_Module_RelativeAbundance/{project}/{rank}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/05_merge_tax_Module_RelativeAbundance/{project}/{rank}.benchmark'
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

rule pmr_vm_project_05_merge_tax_Module_SumCoverage:
    input:
        mk = lambda wc: expand(path + 'markers/pmr_vm-sample/06_module_completeness/{project}/{sample}.{rank}.mk', project=PROJECT_INDEX, sample=SAMPLE_INDEX, rank=wc.rank),
    output:
        out_long = path + 'results/pmr_vm-project/05_merge_tax_Module_SumCoverage/{project}/{rank}.mean.long.tsv',
    params:
        detail = lambda wc: expand(path + 'results/pmr_vm-sample/06_module_completeness/{project}/{sample}/{rank}/SumCoverage/mc_abundance.tsv', project=PROJECT_INDEX, sample=SAMPLE_INDEX, rank=wc.rank),
        prefix_wide = path + 'results/pmr_vm-project/05_merge_tax_Module_SumCoverage/{project}/{rank}.wide.tsv',
        tmp_dir = path + 'results/pmr_vm-project/tmp/{project}/',
        preva = config["Params_pmr_vm_project"]["05_merge_tax_Module_SumCoverage"]["preva"],
        abund = config["Params_pmr_vm_project"]["05_merge_tax_Module_SumCoverage"]["abund"],
    threads: config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/pmr_vm-project/05_merge_tax_Module_SumCoverage/{project}/{rank}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/05_merge_tax_Module_SumCoverage/{project}/{rank}.benchmark'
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

rule pmr_vm_project_06_module_completeness:
    input:
        KO_Taxa_RelativeAbundance = path + 'results/pmr_vm-project/05_merge_tax_KO_depth/{project}/{rank}.mean.long.tsv',
    output:
        mk = path + 'markers/pmr_vm-project/06_module_completeness/{project}/{rank}.mk',
    params:
        KO_Taxa_RelativeAbundance_ranked = path + 'results/pmr_vm-project/05_merge_tax_KO_depth/{project}/{rank}.Taxa_KO_RelativeAbundance.mean.wide.tsv',
        KO_Taxa_SumCoverage_ranked = path + 'results/pmr_vm-project/05_merge_tax_KO_depth/{project}/{rank}.Taxa_KO_SumCoverage.mean.wide.tsv',
        Module_Taxa_RA = path + 'results/pmr_vm-project/06_module_completeness/{project}/{rank}/',
        pathway_split = "TRUE",
        min_KO_num_in_one_taxon = config["Params_pmr_vm_project"]["06_mclink_taxon"]["min_KO_num_in_one_taxon"],
        min_mean_KO_RA_in_one_taxon = config["Params_pmr_vm_project"]["06_mclink_taxon"]["min_mean_KO_RA_in_one_taxon"],
        completeness_threshold = config["Params_pmr_vm_project"]["06_mclink_taxon"]["completeness_threshold"],
        plus_scale_method = config["Params_pmr_vm_project"]["06_mclink_taxon"]["plus_scale_method"],
        comma_scale_method = config["Params_pmr_vm_project"]["06_mclink_taxon"]["comma_scale_method"],
        TopN = config["Params_pmr_vm_project"]["06_mclink_taxon"]["TopN"],
    threads: config["Params_pmr_vm_sample"]["05_merge_tax_fun_depth"]["threads"]
    conda: config["conda_envs"]["metalink-main"]
    log:
        path + 'logs/pmr_vm-project/06_module_completeness/{project}/{rank}.log'
    benchmark:
        path + 'benchmarks/pmr_vm-project/06_module_completeness/{project}/{rank}.benchmark'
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
            echo "KO_Taxa_RelativeAbundance empty/missing for {wildcards.project}; skip pmr_vm_project_06_module_completeness." >>{log}
        fi
        touch {output.mk}
        """

if pmr_depth_source == 'bam':
    rule pmr_vm_sample_12_delete_bam:
        input:
            out_coverm = path + 'results/pmr_vm-sample/03_coverm_MAGs/{project}/{sample}.tsv',
            out_coverm_contigs = path + 'results/pmr_vm-sample/03_coverm_contigs/{project}/{sample}.tsv',
            bam_stats = path + 'results/pmr_vm-sample/04_bam_summary/{project}/{sample}.bam_stats.tsv',
            mMAG_orf_depth = pmr_vm_orf_depth_path + '.mMAG.tsv' if gene_depth_source == "orf" else [],
            vMAG_orf_depth = pmr_vm_orf_depth_path + '.vMAG.tsv' if gene_depth_source == "orf" else [],
        output:
            mk = path + 'markers/pmr_vm-sample/12_delete_bam/{project}/{sample}.mk'
        threads: 1
        priority: 100
        params:
            bam = path + 'results/pmr_vm-sample/03_mapping/' + pmr_vm_sample_mapping_method + '/{project}/{sample}.bam',
        log:
            path + 'logs/pmr_vm-sample/12_delete_bam/{project}/{sample}.12_delete_bam.log'
        benchmark:
            path + 'benchmarks/pmr_vm-sample/12_delete_bam/{project}/{sample}.12_delete_bam.benchmark'
        shell:
            """
            if [ -e "{params.bam}" ];then rm -r {params.bam}*;else echo Folder merged.bam not exist.;fi > {log} 2>&1
            touch {output.mk}
            """


    rule pmr_vm_sample_04_bam_summary:
        """Per-sample flagstat of the project-reference mapping BAM."""
        input:
            mk = pmr_vm_get_03_mapping_rule_mk,
            bam = path + 'results/pmr_vm-sample/03_mapping/' + pmr_vm_sample_mapping_method + '/{project}/{sample}.bam',
        output:
            path + 'results/pmr_vm-sample/04_bam_summary/{project}/{sample}.bam_stats.tsv',
        threads: 1
        conda: config["conda_envs"]["metalink-main"]
        log:
            path + 'logs/pmr_vm-sample/04_bam_summary/{project}/{sample}.bam_summary.log'
        benchmark:
            path + 'benchmarks/pmr_vm-sample/04_bam_summary/{project}/{sample}.bam_summary.benchmark'
        shell:
            """
            samtools flagstat {input.bam} > {output} 2> {log}
            """

    rule pmr_vm_project_04_bam_summary:
        """Aggregate per-sample flagstat files into a project-level mapping
        summary table and figure."""
        input:
            expand(path + 'results/pmr_vm-sample/04_bam_summary/{project}/{sample}.bam_stats.tsv', project=PROJECT_INDEX, sample=SAMPLE_INDEX),
        output:
            tsv = path + 'results/pmr_vm-project/04_bam_summary/{project}.bam_mapping_summary.tsv',
            pdf = path + 'results/pmr_vm-project/04_bam_summary/{project}.bam_mapping_summary.pdf',
        params:
            in_dir = path + 'results/pmr_vm-sample/04_bam_summary/{project}/',
        threads: 1
        conda: config["conda_envs"]["metalink-main"]
        log:
            path + 'logs/pmr_vm-project/04_bam_summary/{project}.bam_summary.log'
        benchmark:
            path + 'benchmarks/pmr_vm-project/04_bam_summary/{project}.bam_summary.benchmark'
        shell:
            """
            Rscript {Dir_script_metalink}/summarize_bam_flagstat.cmd.R \
                --input_dir {params.in_dir} \
                --out_tsv {output.tsv} \
                --out_pdf {output.pdf} > {log} 2>&1
            """
