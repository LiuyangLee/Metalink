from snakemake.io import unpack

Dir_script_metalink = config['Directory']['script']['metalink']
pmr_mags = config.get('mags', 'm')
pmr_mode = 'pmr_' + pmr_mags
pmr_params_key = 'Params_pmr_{}_sample'.format(pmr_mags)
pmr_depth_params = config[pmr_params_key].get('03_depth', {})
pmr_depth_source = pmr_depth_params.get('source', 'aemb')
if pmr_depth_source not in ('aemb', 'bam'):
    raise ValueError("PMR 03_depth.source must be 'aemb' or 'bam', got: {}".format(
        pmr_depth_source))
pmr_aemb_extra_args = pmr_depth_params.get('aemb_extra_args', '-R 6')
pmr_aemb_threads = pmr_depth_params.get('aemb_threads', 20)
pmr_gene_depth_source = config['Params_b_sample']['09_gene_depth']['gene_depth_source']

_PMR_AEMB_M_REFERENCE = path + 'results/pmr_m-project/03_aemb_reference/{project}.MAGs_dRep.fna'
_PMR_HOST_ORF_LOCI = path + 'results/m-project/04_summary/{project}/bin_orf_loci.gz'
_PMR_EXCLUDED_ORFS = path + 'results/pmr_vm-project/02_quality_gate/{project}.excluded_ORFs.txt'


def pmr_aemb_reference(wildcards):
    if pmr_mags == 'm':
        return _PMR_AEMB_M_REFERENCE.format(project=wildcards.project)
    if pmr_mags == 'v':
        return path + 'results/pmr_v-project/02_quality_gate/{}.vMAGs_vclust.gated.fna'.format(
            wildcards.project)
    return path + 'results/pmr_vm-project/03_index/{}.mMAGs_vMAGs.fna'.format(
        wildcards.project)


def pmr_aemb_reads(wildcards):
    if READ_TYPE in ('paired', 'paired-rna'):
        return [
            path + 'results/b-sample/01_trim/{}_trimmed_1.fastq.gz'.format(wildcards.sample),
            path + 'results/b-sample/01_trim/{}_trimmed_2.fastq.gz'.format(wildcards.sample),
        ]
    return [path + 'results/b-sample/01_trim/{}_trimmed_s.fastq.gz'.format(wildcards.sample)]


def pmr_aemb_virus_annotation(wildcards):
    custom = config['Params_v_project']['07_iPHoP']['custom_MAGs_dir']
    if custom in ('auto_drep99', 'auto_drep95'):
        suffix = custom
    else:
        suffix = 'none' if custom == 'none' else 'custom'
    return path + 'results/v-project/10_summary/{}/{}/Virus_annotation_results.tsv'.format(
        suffix, wildcards.project)


def pmr_aemb_orf_inputs(wildcards):
    inputs = {'reference': pmr_aemb_reference(wildcards)}
    if pmr_mags in ('m', 'vm'):
        inputs['orf_loci'] = _PMR_HOST_ORF_LOCI.format(project=wildcards.project)
    if pmr_mags in ('v', 'vm'):
        inputs['virus_annotation'] = pmr_aemb_virus_annotation(wildcards)
    if pmr_mags == 'vm':
        inputs['excluded_orfs'] = _PMR_EXCLUDED_ORFS.format(project=wildcards.project)
    return inputs


if pmr_depth_source == 'aemb':
    if pmr_mags == 'm':
        rule pmr_project_03_aemb_reference:
            input:
                gated_list = path + 'results/pmr_m-project/02_quality_gate/{project}.mMAGs_dRep.gated.list',
            output:
                reference = _PMR_AEMB_M_REFERENCE,
            params:
                genomes_dir = path + 'results/pmr_m-project/02_quality_gate/{project}.mMAGs_gated/',
            threads: 1
            conda: config['conda_envs']['metalink-main']
            log: path + 'logs/pmr_m-project/03_aemb_reference/{project}.log'
            benchmark: path + 'benchmarks/pmr_m-project/03_aemb_reference/{project}.benchmark'
            shell:
                """
                mkdir -p $(dirname {output.reference}) $(dirname {log})
                find -L {params.genomes_dir} -type f -print0 | xargs -0 -r cat > {output.reference} 2> {log}
                if [ ! -s {output.reference} ]; then
                    echo "No gated mMAG reference sequences for {wildcards.project}." >> {log}
                fi
                """

    rule pmr_sample_03_aemb:
        input:
            reference = pmr_aemb_reference,
            reads = pmr_aemb_reads,
        output:
            aemb = path + 'results/' + pmr_mode + '-sample/03_mapping/strobealign_aemb/{project}/{sample}.tsv',
        threads: pmr_aemb_threads
        conda: config['conda_envs']['metalink-main']
        params:
            extra_args = pmr_aemb_extra_args,
        priority: 60
        log: path + 'logs/' + pmr_mode + '-sample/03_mapping/strobealign_aemb/{project}/{sample}.log'
        benchmark: path + 'benchmarks/' + pmr_mode + '-sample/03_mapping/strobealign_aemb/{project}/{sample}.benchmark'
        shell:
            """
            mkdir -p $(dirname {output.aemb}) $(dirname {log})
            if [ -s {input.reference} ]; then
                strobealign --aemb -t {threads} {params.extra_args} {input.reference} {input.reads} > {output.aemb} 2> {log}
            else
                echo "Empty PMR reference; writing empty AEMB output." > {log}
                : > {output.aemb}
            fi
            """

    rule pmr_sample_03_aemb_depth:
        input:
            reference = pmr_aemb_reference,
            aemb = path + 'results/' + pmr_mode + '-sample/03_mapping/strobealign_aemb/{project}/{sample}.tsv',
        output:
            contigs = path + 'results/' + pmr_mode + '-sample/03_aemb_contigs/{project}/{sample}.tsv',
            mags = path + 'results/' + pmr_mode + '-sample/03_aemb_MAGs/{project}/{sample}.tsv',
        threads: 1
        conda: config['conda_envs']['metalink-main']
        priority: 80
        log: path + 'logs/' + pmr_mode + '-sample/03_aemb_depth/{project}/{sample}.log'
        benchmark: path + 'benchmarks/' + pmr_mode + '-sample/03_aemb_depth/{project}/{sample}.benchmark'
        shell:
            """
            python {Dir_script_metalink}/pmr_aemb.py depth \
                --fasta {input.reference} \
                --aemb {input.aemb} \
                --sample {wildcards.sample} \
                --contig-output {output.contigs} \
                --mag-output {output.mags} > {log} 2>&1
            """

    if pmr_gene_depth_source == 'orf':
        rule pmr_project_03_aemb_orf_reference:
            input:
                unpack(pmr_aemb_orf_inputs)
            output:
                reference = path + 'results/' + pmr_mode + '-project/03_aemb_orf_reference/{project}.ffn',
                metadata = path + 'results/' + pmr_mode + '-project/03_aemb_orf_reference/{project}.metadata.tsv',
            params:
                orf_loci_arg = '--orf-loci ' + _PMR_HOST_ORF_LOCI if pmr_mags in ('m', 'vm') else '',
                virus_annotation_arg = lambda wc: '--virus-annotation ' + pmr_aemb_virus_annotation(wc) if pmr_mags in ('v', 'vm') else '',
                excluded_orfs_arg = '--excluded-orfs ' + _PMR_EXCLUDED_ORFS if pmr_mags == 'vm' else '',
            threads: 1
            conda: config['conda_envs']['metalink-main']
            log: path + 'logs/' + pmr_mode + '-project/03_aemb_orf_reference/{project}.log'
            benchmark: path + 'benchmarks/' + pmr_mode + '-project/03_aemb_orf_reference/{project}.benchmark'
            shell:
                """
                mkdir -p $(dirname {output.reference}) $(dirname {log})
                python {Dir_script_metalink}/pmr_aemb.py orf-reference \
                    --fasta {input.reference} \
                    {params.orf_loci_arg} \
                    {params.virus_annotation_arg} \
                    {params.excluded_orfs_arg} \
                    --output {output.reference} \
                    --metadata {output.metadata} > {log} 2>&1
                """

        rule pmr_sample_03_aemb_orf:
            input:
                reference = path + 'results/' + pmr_mode + '-project/03_aemb_orf_reference/{project}.ffn',
                reads = pmr_aemb_reads,
            output:
                aemb = path + 'results/' + pmr_mode + '-sample/03_mapping/strobealign_aemb_orf/{project}/{sample}.tsv',
            threads: pmr_aemb_threads
            conda: config['conda_envs']['metalink-main']
            params:
                extra_args = pmr_aemb_extra_args,
            priority: 60
            log: path + 'logs/' + pmr_mode + '-sample/03_mapping/strobealign_aemb_orf/{project}/{sample}.log'
            benchmark: path + 'benchmarks/' + pmr_mode + '-sample/03_mapping/strobealign_aemb_orf/{project}/{sample}.benchmark'
            shell:
                """
                mkdir -p $(dirname {output.aemb}) $(dirname {log})
                if [ -s {input.reference} ]; then
                    strobealign --aemb -t {threads} {params.extra_args} {input.reference} {input.reads} > {output.aemb} 2> {log}
                else
                    echo "Empty PMR ORF reference; writing empty AEMB output." > {log}
                    : > {output.aemb}
                fi
                """

        if pmr_mags == 'vm':
            rule pmr_sample_03_aemb_orf_depth:
                input:
                    reference = path + 'results/' + pmr_mode + '-project/03_aemb_orf_reference/{project}.ffn',
                    metadata = path + 'results/' + pmr_mode + '-project/03_aemb_orf_reference/{project}.metadata.tsv',
                    aemb = path + 'results/' + pmr_mode + '-sample/03_mapping/strobealign_aemb_orf/{project}/{sample}.tsv',
                output:
                    combined = path + 'results/' + pmr_mode + '-sample/03_aemb_orf_depth/{project}/{sample}.tsv',
                    host = path + 'results/' + pmr_mode + '-sample/03_aemb_orf_depth/{project}/{sample}.mMAG.tsv',
                    virus = path + 'results/' + pmr_mode + '-sample/03_aemb_orf_depth/{project}/{sample}.vMAG.tsv',
                threads: 1
                conda: config['conda_envs']['metalink-main']
                priority: 80
                log: path + 'logs/' + pmr_mode + '-sample/03_aemb_orf_depth/{project}/{sample}.log'
                benchmark: path + 'benchmarks/' + pmr_mode + '-sample/03_aemb_orf_depth/{project}/{sample}.benchmark'
                shell:
                    """
                    python {Dir_script_metalink}/pmr_aemb.py orf-depth \
                        --fasta {input.reference} \
                        --aemb {input.aemb} \
                        --metadata {input.metadata} \
                        --output {output.combined} \
                        --host-output {output.host} \
                        --virus-output {output.virus} > {log} 2>&1
                    """
        else:
            rule pmr_sample_03_aemb_orf_depth:
                input:
                    reference = path + 'results/' + pmr_mode + '-project/03_aemb_orf_reference/{project}.ffn',
                    metadata = path + 'results/' + pmr_mode + '-project/03_aemb_orf_reference/{project}.metadata.tsv',
                    aemb = path + 'results/' + pmr_mode + '-sample/03_mapping/strobealign_aemb_orf/{project}/{sample}.tsv',
                output:
                    combined = path + 'results/' + pmr_mode + '-sample/03_aemb_orf_depth/{project}/{sample}.tsv',
                threads: 1
                conda: config['conda_envs']['metalink-main']
                priority: 80
                log: path + 'logs/' + pmr_mode + '-sample/03_aemb_orf_depth/{project}/{sample}.log'
                benchmark: path + 'benchmarks/' + pmr_mode + '-sample/03_aemb_orf_depth/{project}/{sample}.benchmark'
                shell:
                    """
                    python {Dir_script_metalink}/pmr_aemb.py orf-depth \
                        --fasta {input.reference} \
                        --aemb {input.aemb} \
                        --metadata {input.metadata} \
                        --output {output.combined} > {log} 2>&1
                    """
