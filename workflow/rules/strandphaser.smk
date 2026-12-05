rule convert_strandphaser_input:
    input:
        states="{folder}/{sample}/segmentation/Selection_initial_strand_state",
        info="{folder}/{sample}/counts/{sample}.info",
    output:
        "{folder}/{sample}/strandphaser/strandphaser_input.txt",
    log:
        "{folder}/log/strandphaser/convert_strandphaser_input/{sample}.log",
    conda:
        "../envs/rtools.yaml"
    script:
        "../scripts/strandphaser_scripts/helper.convert_strandphaser_input.R"


rule check_single_paired_end:
    input:
        bam=selected_input_bam,
        check=remove_unselected_fct,
    output:
        single_paired_end_detect="{folder}/{sample}/config/single_paired_end_detection.txt",
    log:
        "{folder}/log/config/{sample}/single_paired_end.log",
    conda:
        "../envs/mc_base.yaml"
    script:
        "../scripts/utils/detect_single_paired_end.py"


rule prepare_strandphaser_config_per_chrom:
    localrule: True
    input:
        seg_initial_str_state="{folder}/{sample}/segmentation/Selection_initial_strand_state",
        single_paired_end_detect="{folder}/{sample}/config/single_paired_end_detection.txt",
    output:
        "{folder}/{sample}/strandphaser/StrandPhaseR.{chrom}.config",
    log:
        "{folder}/log/strandphaser/{sample}/StrandPhaseR.{chrom}.log",
    conda:
        "../envs/mc_base.yaml"
    script:
        "../scripts/strandphaser_scripts/prepare_strandphaser.py"


rule run_strandphaser_per_chrom:
    input:
        wcregions="{folder}/{sample}/strandphaser/strandphaser_input.txt",
        snppositions=locate_snv_vcf,
        configfile="{folder}/{sample}/strandphaser/StrandPhaseR.{chrom}.config",
        bsgenome="workflow/data/ref_genomes/config/BSgenome_{}.ok".format(
            config["reference"]
        ),
    output:
        "{folder}/{sample}/strandphaser/StrandPhaseR_analysis.{chrom}/Phased/phased_haps.txt",
        # temp: the compressed copy (compress_indiv_strandphaser_vcf) replaces it
        temp(
            "{folder}/{sample}/strandphaser/StrandPhaseR_analysis.{chrom}/VCFfiles/{chrom}_phased.vcf"
        ),
    log:
        "{folder}/log/run_strandphaser_per_chrom/{sample}/{chrom}.log",
    conda:
        "../envs/rtools.yaml"
    resources:
        mem_mb=get_mem_mb_strandphaser,
        runtime=runtime_strandphaser,
    params:
        input_bam=lambda wc: "{}/{}/selected".format(config["data_location"], wc.sample),
        output=lambda wc: "{}/{}/strandphaser/StrandPhaseR_analysis.{}".format(
            config["data_location"], wc.sample, wc.chrom
        ),
    shell:
        """
        Rscript workflow/scripts/strandphaser_scripts/StrandPhaseR_pipeline.R \
                {params.input_bam} \
                {params.output} \
                {input.configfile} \
                {input.wcregions} \
                {input.snppositions} \
                $(pwd)/utils/R-packages/ > {log} 2>&1
        """


rule merge_strandphaser_vcfs:
    input:
        vcfs=aggregate_vcf_gz,
        tbis=aggregate_vcf_gz_tbi,
        fasta_index=f"{get_reference_fasta()}.fai",
    output:
        vcfgz="{folder}/{sample}/strandphaser/phased-snvs/{sample}.vcf.gz",
    log:
        "{folder}/log/merge_strandphaser_vcfs/{sample}.log",
    conda:
        "../envs/mc_bioinfo_tools.yaml"
    envmodules:
        "BCFtools/1.21-GCC-13.3.0",
    resources:
        mem_mb=get_mem_mb,
        runtime=runtime_per_sample_light,
    shell:
        """
        (
        # Samples with too few WC cells yield either no eligible chromosome at all
        # or per-chrom VCFs that StrandPhaseR wrote with a header but no record.
        # `bcftools concat -a` then emits nothing and the downstream `bcftools view -`
        # aborts with "unknown file type", killing the whole run.
        VCFS=({input.vcfs})
        NONEMPTY=()
        for v in "${{VCFS[@]}}"; do
            if [ -n "$(bcftools view -H "$v" 2>/dev/null | head -c 1)" ]; then
                NONEMPTY+=("$v")
            fi
        done

        if [ ${{#NONEMPTY[@]}} -gt 0 ]; then
            bcftools concat -a "${{NONEMPTY[@]}}" \
                | bcftools view -o {output.vcfgz} -O z --genotype het --types snps -
        else
            # Nothing phased: emit a header-only VCF. The contig lines must come from
            # the reference index and not from a per-chrom VCF, because
            # `whatshap haplotag --skip-missing-contigs` drops every read mapped to a
            # contig the VCF does not declare - with an incomplete header the
            # haplotagged BAM comes out empty and create_haplotag_table then dies on
            # "arguments imply differing number of rows".
            echo "WARNING: StrandPhaseR phased no variant for {wildcards.sample} - writing header-only VCF" >&2
            {{
                echo '##fileformat=VCFv4.2'
                awk 'BEGIN{{OFS=""}} {{print "##contig=<ID=",$1,",length=",$2,">"}}' {input.fasta_index}
                printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{wildcards.sample}\n'
            }} | bcftools view -O z -o {output.vcfgz} -
        fi
        ) > {log} 2>&1
        """


rule combine_strandphaser_output:
    input:
        files=aggregate_phased_haps,
    output:
        "{folder}/{sample}/strandphaser/strandphaser_phased_haps_merged.txt",
    log:
        "{folder}/log/combine_strandphaser_output/{sample}.log",
    resources:
        mem_mb=get_mem_mb,
        runtime=runtime_combine_strandphaser,
    conda:
        "../envs/mc_base.yaml"
    script:
        "../scripts/strandphaser_scripts/combine_strandphaser_output.py"


rule convert_strandphaser_output:
    input:
        phased_states="{folder}/{sample}/strandphaser/strandphaser_phased_haps_merged.txt",
        initial_states="{folder}/{sample}/segmentation/Selection_initial_strand_state",
        info="{folder}/{sample}/counts/{sample}.info",
    output:
        "{folder}/{sample}/strandphaser/StrandPhaseR_final_output.txt.raw",
    log:
        "{folder}/log/convert_strandphaser_output/{sample}.log",
    conda:
        "../envs/rtools.yaml"
    resources:
        mem_mb=get_mem_mb,
    script:
        "../scripts/strandphaser_scripts/helper.convert_strandphaser_output.R"


rule keep_canonical_strandphaser_output:
    localrule: True
    # group:
    # "text_processing_operations"
    input:
        "{folder}/{sample}/strandphaser/StrandPhaseR_final_output.txt.raw",
    output:
        "{folder}/{sample}/strandphaser/StrandPhaseR_final_output.txt",
    log:
        "{folder}/log/keep_canonical_strandphaser_output/{sample}.log",
    conda:
        "../envs/mc_base.yaml"
    resources:
        mem_mb=get_mem_mb,
    shell:
        'grep -v -P "[WC]{{3,}}" {input} > {output}'
