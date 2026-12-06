"""ashleys_symlink_bam_ashleys runs on the controller host: its script must be
done when the rule ends, and fail the rule when a link or copy fails.

Run with:  pytest workflow/scripts/utils/symlink_bam_ashleys_test.py
(needs pytest only; no Snakemake)
"""

import os
import runpy
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "ashleys" / "utils" / "symlink_selected_bam.py"


def _run(tmp_path, use_light_data, out_dir):
    for name in ("in.bam", "in.bam.bai"):
        (tmp_path / name).write_text(name)
    snakemake = SimpleNamespace(
        config={"use_light_data": use_light_data},
        input=SimpleNamespace(bam=str(tmp_path / "in.bam"), bai=str(tmp_path / "in.bam.bai")),
        output=SimpleNamespace(bam=str(out_dir / "out.bam"), bai=str(out_dir / "out.bam.bai")),
    )
    runpy.run_path(str(SCRIPT), init_globals={"snakemake": snakemake})


@pytest.mark.parametrize("use_light_data", [False, True])
def test_outputs_are_complete_when_the_script_returns(tmp_path, monkeypatch, use_light_data):
    slow = tmp_path / "bin"  # ln and cp that take a while
    slow.mkdir()
    for tool in ("ln", "cp"):
        (slow / tool).write_text(f'#!/bin/sh\nsleep 1\nexec {shutil.which(tool)} "$@"\n')
        (slow / tool).chmod(0o755)
    monkeypatch.setenv("PATH", f"{slow}{os.pathsep}{os.environ['PATH']}")
    out = tmp_path / "out"
    out.mkdir()

    _run(tmp_path, use_light_data, out)

    assert (out / "out.bam").exists() and (out / "out.bam.bai").exists()
    assert (out / "out.bam").read_text() == "in.bam"
    assert (out / "out.bam").is_symlink() is not use_light_data


@pytest.mark.parametrize("use_light_data", [False, True])
def test_a_failed_link_or_copy_fails_the_script(tmp_path, use_light_data):
    with pytest.raises(subprocess.CalledProcessError):
        _run(tmp_path, use_light_data, tmp_path / "no_such_directory")
