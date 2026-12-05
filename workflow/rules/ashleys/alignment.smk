## Rules to perform GC analysis & correction on Strand-Seq libraries
## ---------------------------------------------------------------
## fastqc: QC analysis of FASTQ files
## bwa_index: index fasta file using the BW transformation to perform next reads mapping
## bwa_strandseq_to_reference_alignment: mapping against FASTA reference (based on reference selected (hg19/hg38/T2T))
## ashleys_samtools_sort_bam: sorting bam files
## ashleys_mark_duplicates: mark duplicates in bam files
## *samtools index: index bam files (only if not loaded as a module into mosaicatcher_pipeline)
## generate_features/predict: features creation & prediction using ashleys-qc ML method to detect high/low quality libraries
## notebook_hand_selection: fire a jupyter notebook that allow hand selection of low quality cells based on QC plots


if config["genecore"] is True and config["genecore_date_folder"]:

    rule ashleys_genecore_symlink:
        localrule: True
        # group:
        # "symlink_operations"
        input:
            lambda wc: df_config_files.loc[
                (df_config_files["Sample"] == wc.sample)
                & (df_config_files["File"] == "{}.{}".format(wc.cell, wc.pair))
            ]["Genecore_path"]
            .unique()
            .tolist(),
        output:
            "{folder}/{sample}/fastq/{cell}.{pair}.fastq.gz",
        log:
            "{folder}/log/genecore_symlink/{sample}/{cell}_{pair}.log",
        shell:
            "ln -f -s {input} {output}"

    ruleorder: ashleys_genecore_symlink > ashleys_bwa_strandseq_to_reference_alignment


if not config["download_prebuilt_indexes"] and reference_missing(
    *[f"{get_reference_fasta()}.{ext}" for ext in ("amb", "ann", "bwt", "pac", "sa")]
):

    rule ashleys_bwa_index:
        input:
            fasta=ancient(get_reference_fasta()),
        output:
            idx=multiext(
                get_reference_fasta(),
                ".amb",
                ".ann",
                ".bwt",
                ".pac",
                ".sa",
            ),
        log:
            f"{get_reference_fasta()}.log",
        conda:
            "../../envs/mc_bioinfo_tools.yaml"
        cache: True
        params:
            algorithm="bwtsw",
            prefix=get_reference_fasta(),
        threads: 16
        resources:
            mem_mb=get_mem_mb_heavy,
            runtime=600,
        shell:
            """
            bwa index -a {params.algorithm} {input.fasta} > {log} 2>&1
            """


ruleorder: ashleys_bwa_strandseq_to_reference_alignment > ashleys_samtools_sort_bam > ashleys_mark_duplicates


if config["paired_end"] is True:

    rule ashleys_bwa_strandseq_to_reference_alignment:
        input:
            mate1="{folder}/{sample}/fastq/{cell}.1.fastq.gz",
            mate2="{folder}/{sample}/fastq/{cell}.2.fastq.gz",
            ref=ancient(get_reference_fasta()),
            ref_index=ancient(
                multiext(
                    get_reference_fasta(),
                    ".amb",
                    ".ann",
                    ".bwt",
                    ".pac",
                    ".sa",
                )
            ),
        output:
            bam=temp("{folder}/{sample}/bam/{cell}.bam.raw"),
        log:
            bwa="{folder}/{sample}/log/{cell}.bwa.log",
            samtools="{folder}/{sample}/log/{cell}.samtools.log",
        # group:
        # "alignment_per_cell"
        threads: 6
        params:
            idx_prefix=lambda wildcards, input: input.ref_index[0].rsplit(".", 1)[0],
        resources:
            mem_mb=get_mem_mb_bwa,
            runtime=runtime_bwa,
        conda:
            "../../envs/mc_bioinfo_tools.yaml"
        envmodules:
            "BWA/0.7.19-GCCcore-14.2.0",
            "SAMtools/1.21-GCC-13.3.0",
        shell:
            "bwa mem -t {threads}"
            ' -R "@RG\\tID:{wildcards.cell}\\tPL:Illumina\\tSM:{wildcards.sample}"'
            " -v 2 {input.ref} {input.mate1} {input.mate2} 2> {log.bwa} | "
            " samtools view -b /dev/stdin > {output.bam} 2> {log.samtools} && "
            " samtools quickcheck {output.bam}"

else:

    rule ashleys_bwa_strandseq_to_reference_alignment:
        input:
            mate1="{folder}/{sample}/fastq/{cell}.1.fastq.gz",
            ref=ancient(get_reference_fasta()),
            ref_index=ancient(
                multiext(
                    get_reference_fasta(),
                    ".amb",
                    ".ann",
                    ".bwt",
                    ".pac",
                    ".sa",
                )
            ),
        output:
            bam=temp("{folder}/{sample}/bam/{cell}.bam.raw"),
        log:
            bwa="{folder}/{sample}/log/{cell}.bwa.log",
            samtools="{folder}/{sample}/log/{cell}.samtools.log",
        # group:
        # "alignment_per_cell"
        threads: 6
        params:
            idx_prefix=lambda wildcards, input: input.ref_index[0].rsplit(".", 1)[0],
        resources:
            mem_mb=get_mem_mb_bwa,
            runtime=runtime_bwa,
        conda:
            "../../envs/mc_bioinfo_tools.yaml"
        envmodules:
            "BWA/0.7.19-GCCcore-14.2.0",
            "SAMtools/1.21-GCC-13.3.0",
        shell:
            "bwa mem -t {threads}"
            ' -R "@RG\\tID:{wildcards.cell}\\tPL:Illumina\\tSM:{wildcards.sample}"'
            " -v 2 {input.ref} {input.mate1} 2> {log.bwa} | "
            " samtools view -b /dev/stdin > {output.bam} 2> {log.samtools} && "
            " samtools quickcheck {output.bam}"


rule ashleys_samtools_sort_bam:
    input:
        "{folder}/{sample}/bam/{cell}.bam.raw",
    output:
        temp("{folder}/{sample}/bam/{cell}.bam.sort"),
    log:
        "{folder}/{sample}/log/samtools_sort/{cell}.log",
    group:
        "postalign_per_cell"
    resources:
        mem_mb=get_mem_mb_sort,
        runtime=runtime_sort_markdup,
    conda:
        "../../envs/mc_bioinfo_tools.yaml"
    envmodules:
        "SAMtools/1.21-GCC-13.3.0",
    shell:
        "samtools sort -O BAM -o {output} {input} 2>&1 > {log}"


rule ashleys_mark_duplicates:
    input:
        bam="{folder}/{sample}/bam/{cell}.bam.sort",
    output:
        "{folder}/{sample}/bam/{cell}.sort.mdup.bam",
    log:
        "{folder}/{sample}/log/markdup/{cell}.log",
    group:
        "postalign_per_cell"
    conda:
        "../../envs/mc_bioinfo_tools.yaml"
    envmodules:
        "sambamba/1.0.1-GCC-12.3.0",
    # Intermittent markdup failures were previously blamed on CPU architecture
    # (constraint "milan"), but the bioconda sambamba 1.0.1 binary contains no AVX
    # instructions at all. Two node-dependent defaults explain them instead:
    # - no -t: sambamba sizes its pool from the node's cores, not the SLURM
    #   allocation (measured: 83 threads on a 56-core host for a 1-CPU job);
    # - no --tmpdir: overflow lists go to the node's shared /tmp, and markdup dies
    #   with "No space left on device" when it is full (reproduced on el10-env-test).
    #   Use the job's own $TMPDIR instead: the EMBL SLURM prolog sets it to
    #   /scratch/jobs/$SLURM_JOB_ID on every node (node-local /tmp is only 9 GB,
    #   shared by all jobs, on milan nodes). Falls back to /tmp elsewhere.
    # The log also captures stderr now: "2>&1 > {log}" sent errors to the SLURM
    # log, which is deleted, so the real failure reason was never kept.
    threads: 2
    resources:
        mem_mb=get_mem_mb_sort_markdup,
        runtime=runtime_sort_markdup,
    shell:
        """
        tmp=$(mktemp -d "${{TMPDIR:-/tmp}}/markdup_{wildcards.cell}.XXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        sambamba markdup -t {threads} --tmpdir "$tmp" {input.bam} {output} > {log} 2>&1
        """


rule ashleys_symlink_bam_ashleys:
    # Two symlinks per cell. Its input list depends on the mosaic_count
    # checkpoint (cells with mapped reads), so it never joined the
    # postalign_per_cell chain: each cell became its own 1-min SLURM job (96 per
    # plate, sacct Nov 2026). On the controller host it takes milliseconds.
    localrule: True
    input:
        bam="{folder}/{sample}/bam/{cell}.sort.mdup.bam",
        bai="{folder}/{sample}/bam/{cell}.sort.mdup.bam.bai",
    output:
        bam="{folder}/{sample}/bam_ashleys/{cell}.sort.mdup.bam",
        bai="{folder}/{sample}/bam_ashleys/{cell}.sort.mdup.bam.bai",
    log:
        "{folder}/log/symlink_selected_bam/{sample}/{cell}.log",
    conda:
        "../../envs/mc_base.yaml"
    # no container start on the login node (as symlink_selected_bam)
    container:
        None
    script:
        "../../scripts/ashleys/utils/symlink_selected_bam.py"
