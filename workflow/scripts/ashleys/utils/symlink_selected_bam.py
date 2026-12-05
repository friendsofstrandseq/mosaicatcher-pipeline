import subprocess

if snakemake.config["use_light_data"] is False:
    subprocess.run(
        "ln -s  {input_bam} {output_bam}".format(input_bam=snakemake.input.bam, output_bam=snakemake.output.bam),
        shell=True,
        check=True,
    )
    subprocess.run(
        "ln -s  {input_bai} {output_bai}".format(input_bai=snakemake.input.bai, output_bai=snakemake.output.bai),
        shell=True,
        check=True,
    )
else:
    subprocess.run(
        "cp {input_bam} {output_bam}".format(input_bam=snakemake.input.bam, output_bam=snakemake.output.bam),
        shell=True,
        check=True,
    )
    subprocess.run(
        "cp {input_bai} {output_bai}".format(input_bai=snakemake.input.bai, output_bai=snakemake.output.bai),
        shell=True,
        check=True,
    )
