"""A retry of the bgzip + tabix chain of the StrandPhaseR VCFs must work.

Runs the two rules of workflow/rules/utils.smk, grouped as in the EMBL profile,
with a tabix that fails on its first call. Groups only become one job with a
remote executor: cluster-generic, running each job script on this machine.

Run with:  pytest workflow/scripts/utils/strandphaser_vcf_chain_test.py
(needs pytest, pyyaml, Snakemake, snakemake-executor-plugin-cluster-generic,
bgzip and tabix)
"""

import importlib.util
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

WORKFLOW = Path(__file__).resolve().parents[2]
PROFILES = WORKFLOW / "snakemake_profiles" / "mosaicatcher-pipeline" / "v9" / "HPC"
VCF = "d/S/strandphaser/StrandPhaseR_analysis.chr1/VCFfiles/chr1_phased.vcf"

pytestmark = pytest.mark.skipif(
    not (
        importlib.util.find_spec("snakemake")
        and importlib.util.find_spec("snakemake_executor_plugin_cluster_generic")
        and shutil.which("bgzip")
        and shutil.which("tabix")
    ),
    reason="needs Snakemake, its cluster-generic executor, bgzip and tabix",
)


def _phased_vcf_output():
    """The VCF output as run_strandphaser_per_chrom declares it."""
    text = (WORKFLOW / "rules" / "strandphaser.smk").read_text()
    return re.search(r'^ +((?:temp\()?"\{folder\}[^"]*_phased\.vcf"\)?),$', text, re.M).group(1)


def _rule(name):
    text = (WORKFLOW / "rules" / "utils.smk").read_text()
    return re.search(rf"^rule {name}:\n.*?(?=^rule |\Z)", text, re.S | re.M).group(0)


@pytest.mark.parametrize("profile", ["slurm_EMBL_apptainer", "slurm_EMBL_conda"])
def test_retry_of_the_chain_succeeds(tmp_path, profile):
    groups = yaml.safe_load((PROFILES / profile / "config.v9+.yaml").read_text())["groups"]
    assert set(groups) == {"compress_indiv_strandphaser_vcf", "index_indiv_strandphaser_vcf"}

    snakefile = tmp_path / "rules" / "Snakefile"
    snakefile.parent.mkdir()
    (tmp_path / "envs").mkdir()  # named by the rules, not built without --sdm
    (tmp_path / "envs" / "mc_bioinfo_tools.yaml").write_text("dependencies: []\n")
    snakefile.write_text(
        "def get_mem_mb(wildcards, attempt):\n    return 100\n\n"
        f"rule all:\n    input: '{VCF}.gz.tbi'\n\n"
        # stands for run_strandphaser_per_chrom
        "rule make:\n"
        f"    output: {_phased_vcf_output()}\n"
        "    shell: \"printf '##fileformat=VCFv4.2\\\\n#CHROM\\\\tPOS\\\\tID\\\\tREF\\\\tALT\\\\tQUAL\\\\tFILTER\\\\tINFO\\\\n' > {output}\"\n\n"
        + _rule("compress_indiv_strandphaser_vcf")
        + _rule("index_indiv_strandphaser_vcf")
    )
    fake = tmp_path / "bin"
    fake.mkdir()
    (fake / "tabix").write_text(
        "#!/bin/sh\n"
        f'[ -e "{tmp_path}/failed" ] || {{ touch "{tmp_path}/failed"; exit 1; }}\n'
        f'exec "{shutil.which("tabix")}" "$@"\n'
    )
    (fake / "tabix").chmod(0o755)
    # the job script reports success or failure itself
    (fake / "submit").write_text('#!/bin/sh\nbash "$1" >&2\necho "$$"\n')
    (fake / "submit").chmod(0o755)

    run = subprocess.run(
        [sys.executable, "-m", "snakemake", "--jobs", "1", "--retries", "1",
         "--executor", "cluster-generic", "--cluster-generic-submit-cmd", str(fake / "submit"),
         "--latency-wait", "5", "--seconds-between-status-checks", "1",
         "--directory", str(tmp_path), "--snakefile", str(snakefile),
         "--groups", *(f"{rule}={group}" for rule, group in groups.items())],
        env={**os.environ, "PATH": f"{fake}{os.pathsep}{os.environ['PATH']}"},
        capture_output=True, text=True,
    )

    assert (tmp_path / "failed").exists(), "the simulated tabix failure did not happen"
    assert run.returncode == 0, run.stderr[-3000:]
    assert (tmp_path / f"{VCF}.gz").exists() and (tmp_path / f"{VCF}.gz.tbi").exists()
    assert not (tmp_path / VCF).exists(), "uncompressed VCF left behind"
