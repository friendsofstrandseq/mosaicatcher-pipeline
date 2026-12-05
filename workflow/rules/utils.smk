rule check_sm_tag:
    input:
        "{folder}/{sample}/bam/{cell}.sort.mdup.bam",
    output:
        "{folder}/{sample}/checks/{cell}.sm_check.ok",
    log:
        "{folder}/log/{sample}/checks/{cell}.sm_check.log",
    container:
        None
    threads: 1
    conda:
        "../envs/mc_bioinfo_tools.yaml"
    envmodules:
        "SAMtools/1.21-GCC-13.3.0",
    resources:
        mem_mb=get_mem_mb_check_sm_tag,
    group:
        "postalign_per_cell"
    shell:
        r"""
        sample_name="{wildcards.sample}"
        sm_tag=$(samtools view -H {input} | grep '^@RG' | sed "s/.*SM:\([^\t]*\).*/\1/g")

        if [[ $sample_name == $sm_tag ]]; then
            echo "{input}: $sm_tag $sample_name OK" > {output}
            echo "{input}: $sm_tag $sample_name OK" > {log}
        else
            echo "{input}: $sm_tag $sample_name MISMATCH" > {log}
        fi
        """


rule index_haplotag_bam:
    input:
        "{folder}/{sample}/haplotag/bam/{cell}.bam.htg",
    output:
        "{folder}/{sample}/haplotag/bam/{cell}.bam.htg.bai",
    log:
        "{folder}/log/index_haplotag_bam/{sample}/{cell}.log",
    group:
        "haplotag_per_cell"
    conda:
        "../envs/mc_bioinfo_tools.yaml"
    envmodules:
        "SAMtools/1.21-GCC-13.3.0",
    resources:
        mem_mb=get_mem_mb_haplotag_group,
        runtime=runtime_light_per_cell_bam_unnamed,
    shell:
        "samtools index {input} > {log} 2>&1"


rule compress_indiv_freebayes_vcf:
    # group:
    # "compression_indexing_operations"
    input:
        vcf="{folder}/{sample}/snv_genotyping/{chrom}.vcf",
    output:
        vcf="{folder}/{sample}/snv_genotyping/{chrom}.vcf.gz",
    log:
        "{folder}/log/compress_indiv_freebayes_vcf/{sample}/{chrom}.log",
    conda:
        "../envs/mc_bioinfo_tools.yaml"
    envmodules:
        "HTSlib/1.21-GCC-13.3.0",
    resources:
        mem_mb=get_mem_mb,
    shell:
        "bgzip {input.vcf} > {log} 2>&1"


rule index_indiv_freebayes_vcf:
    # group:
    # "compression_indexing_operations"
    input:
        vcf="{folder}/{sample}/snv_genotyping/{chrom}.vcf.gz",
    output:
        vcf="{folder}/{sample}/snv_genotyping/{chrom}.vcf.gz.tbi",
    log:
        "{folder}/log/index_indiv_freebayes_vcf/{sample}/{chrom}.log",
    conda:
        "../envs/mc_bioinfo_tools.yaml"
    envmodules:
        "HTSlib/1.21-GCC-13.3.0",
    resources:
        mem_mb=get_mem_mb,
    shell:
        "tabix -p vcf {input.vcf} > {log} 2>&1"


rule compress_indiv_strandphaser_vcf:
    # group:
    # "compression_indexing_operations"
    input:
        vcf="{folder}/{sample}/strandphaser/StrandPhaseR_analysis.{chrom}/VCFfiles/{chrom}_phased.vcf",
    output:
        vcf="{folder}/{sample}/strandphaser/StrandPhaseR_analysis.{chrom}/VCFfiles/{chrom}_phased.vcf.gz",
    log:
        "{folder}/log/compress_indiv_strandphaser_vcf/{sample}/{chrom}.log",
    conda:
        "../envs/mc_bioinfo_tools.yaml"
    envmodules:
        "HTSlib/1.21-GCC-13.3.0",
    resources:
        mem_mb=get_mem_mb,
        runtime=lambda wc, attempt: 30 * attempt,
    # -c keeps the input: the EMBL profiles chain this rule with the tabix one,
    # and a retry of the chain starts again here.
    shell:
        "bgzip -c {input.vcf} > {output.vcf} 2> {log}"


rule index_indiv_strandphaser_vcf:
    # group:
    # "compression_indexing_operations"
    input:
        vcf="{folder}/{sample}/strandphaser/StrandPhaseR_analysis.{chrom}/VCFfiles/{chrom}_phased.vcf.gz",
    output:
        vcf="{folder}/{sample}/strandphaser/StrandPhaseR_analysis.{chrom}/VCFfiles/{chrom}_phased.vcf.gz.tbi",
    log:
        "{folder}/log/index_indiv_strandphaser_vcf/{sample}/{chrom}.log",
    conda:
        "../envs/mc_bioinfo_tools.yaml"
    envmodules:
        "HTSlib/1.21-GCC-13.3.0",
    resources:
        mem_mb=get_mem_mb,
        runtime=lambda wc, attempt: 30 * attempt,
    shell:
        "tabix -p vcf {input.vcf} > {log} 2>&1"


rule index_merged_strandphaser_vcf:
    # group:
    # "compression_indexing_operations"
    input:
        vcf="{folder}/{sample}/strandphaser/phased-snvs/{sample}.vcf.gz",
    output:
        vcf="{folder}/{sample}/strandphaser/phased-snvs/{sample}.vcf.gz.tbi",
    log:
        "{folder}/log/index_merged_strandphaser_vcf/phased-snvs/{sample}.log",
    conda:
        "../envs/mc_bioinfo_tools.yaml"
    envmodules:
        "HTSlib/1.21-GCC-13.3.0",
    resources:
        mem_mb=get_mem_mb,
    shell:
        "tabix -p vcf {input.vcf} > {log} 2>&1"


rule index_input_bam:
    input:
        "{folder}/{sample}/bam/{cell}.sort.mdup.bam",
    output:
        "{folder}/{sample}/bam/{cell}.sort.mdup.bam.bai",
    log:
        "{folder}/log/index_input_bam/{sample}/{cell}.log",
    group:
        "postalign_per_cell"
    conda:
        "../envs/mc_bioinfo_tools.yaml"
    envmodules:
        "SAMtools/1.21-GCC-13.3.0",
    resources:
        mem_mb=get_mem_mb_index_bam,
        runtime=runtime_index_bam,
    shell:
        "samtools index {input} > {log} 2>&1"


rule gunzip_fasta:
    localrule: True
    input:
        ancient("{file}.fa.gz"),
    output:
        "{file}.fa",
    log:
        "{file}.log",
    conda:
        "../envs/mc_bioinfo_tools.yaml"
    resources:
        mem_mb=get_mem_mb_heavy,
    shell:
        "gunzip -cd {input} > {output}"


if not config["download_prebuilt_indexes"] and reference_missing(
    f"{get_reference_fasta()}.fai"
):

    rule samtools_faindex:
        input:
            ancient("{file}.fa"),
        output:
            protected("{file}.fa.fai"),
        log:
            "{file}.log",
        conda:
            "../envs/mc_bioinfo_tools.yaml"
        cache: True
        resources:
            mem_mb=get_mem_mb_heavy,
            runtime=lambda wc, attempt: 30 * attempt,
        shell:
            "samtools faidx {input}"


rule save_config:
    localrule: True
    input:
        "config/config.yaml",
    output:
        "{folder}/{sample}/config/config.yaml",
    log:
        "{folder}/log/save_config/{sample}.log",
    conda:
        "../envs/mc_base.yaml"
    resources:
        mem_mb=get_mem_mb,
    script:
        "../scripts/utils/dump_config.py"


rule save_conda_versions_mc_base:
    localrule: True
    output:
        "{folder}/{sample}/config/conda_export/mc_base.yaml",
    log:
        "{folder}/log/save_conda_versions/{sample}/mc_base.log",
    conda:
        "../envs/mc_base.yaml"
    shell:
        "conda env export > {output}"


rule save_conda_versions_mc_bioinfo_tools:
    localrule: True
    output:
        "{folder}/{sample}/config/conda_export/mc_bioinfo_tools.yaml",
    log:
        "{folder}/log/save_conda_versions/{sample}/mc_bioinfo_tools.log",
    conda:
        "../envs/mc_bioinfo_tools.yaml"
    shell:
        "conda env export > {output}"


rule save_conda_versions_rtools:
    localrule: True
    output:
        "{folder}/{sample}/config/conda_export/rtools.yaml",
    log:
        "{folder}/log/save_conda_versions/{sample}/rtools.log",
    conda:
        "../envs/rtools.yaml"
    shell:
        "conda env export > {output}"


# The scNOVA counterparts of these rules live in workflow/rules/scNOVA.smk,
# which is only included when config["scNOVA"] is True, so that the scNOVA
# conda environments stay out of the containerized image.
# PUBLISHDIR
# if config["publishdir"] != "":
#     rule publishdir_outputs_mc:
#         input:
#             list_publishdir=publishdir_fct_mc,
#         output:
#             touch("{folder}/{sample}/config/publishdir_outputs_mc.ok"),
#         log:
#             "{folder}/log/publishdir_outputs/{sample}.log",
#         conda:
#             "../envs/mc_base.yaml"
#         script:
#             "../scripts/utils/publishdir.py"
