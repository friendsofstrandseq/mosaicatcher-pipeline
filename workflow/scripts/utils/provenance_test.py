"""Tests of the run provenance (provenance.py and rules/provenance.smk).

Run with:  pytest workflow/scripts/utils/provenance_test.py
(needs pytest and pyyaml; no SLURM, sacct is mocked)
The tests that run the pipeline (one local rule, no conda, no mail) are skipped
without snakemake, pandas, snakemake-storage-plugin-http and -fs.
"""

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

UTILS = Path(__file__).resolve().parent
REPO = UTILS.parents[2]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, UTILS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


prov = _load("provenance")


# ------------------------------------------------ recovery of .running records

OTHER_HOST = "node12.cluster.example"


def _start(sample, host=None, pid=None, slurm_job_id=None):
    """A .running record with the layout rules/provenance.smk writes."""
    agent = prov.environment()
    agent["host"] = host or agent["host"]
    agent["pid"] = pid or agent["pid"]
    prov.write_running(
        str(sample),
        {
            "invocation_id": "earlier",
            "status": "running",
            "agent": agent,
            "slurm_job_id": slurm_job_id,
        },
    )


def _running_files(sample):
    return sorted(
        os.listdir(os.path.join(prov.provenance_dir(str(sample)), ".running"))
    )


def _lines(sample):
    path = Path(prov.provenance_dir(str(sample))) / prov.INVOCATIONS
    return (
        [json.loads(l) for l in path.read_text().splitlines()] if path.exists() else []
    )


def _assert_left_alone(sample):
    assert prov.recover_interrupted(str(sample), "current") == 0
    assert _running_files(sample) == ["earlier.json"]
    assert _lines(sample) == []


def _assert_recovered(sample):
    assert prov.recover_interrupted(str(sample), "current") == 1
    assert _running_files(sample) == []
    (line,) = _lines(sample)
    assert (line["status"], line["recovered_by"]) == ("interrupted", "current")


@pytest.fixture
def live_pid():
    proc = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    yield proc.pid
    proc.kill()
    proc.wait()


@pytest.fixture
def sacct(monkeypatch):
    """Answer of sacct (None: not available); the commands run are recorded."""

    class Sacct:
        answer = None
        calls = []

    fake = Sacct()
    fake.calls = []

    def run(cmd, *args, **kwargs):
        fake.calls.append(cmd)
        return fake.answer

    monkeypatch.setattr(prov, "run", run)
    return fake


def test_live_process_on_this_host_is_left_alone(tmp_path, live_pid):
    _start(tmp_path, pid=live_pid)
    _assert_left_alone(tmp_path)


def test_dead_process_on_this_host_is_recovered(tmp_path):
    proc = subprocess.Popen([sys.executable, "-c", "pass"])
    proc.wait()
    _start(tmp_path, pid=proc.pid)
    _assert_recovered(tmp_path)


def test_earlier_invocation_of_this_process_is_recovered(tmp_path):
    """The watcher runs several invocations in one process, one after the other."""
    _start(tmp_path)
    _assert_recovered(tmp_path)


def test_other_host_without_slurm_job_is_left_alone(tmp_path, sacct):
    _start(tmp_path, host=OTHER_HOST, pid=1)
    _assert_left_alone(tmp_path)


def test_record_without_host_is_left_alone(tmp_path):
    prov.write_running(str(tmp_path), {"invocation_id": "earlier", "status": "running"})
    _assert_left_alone(tmp_path)


@pytest.mark.parametrize(
    "answer",
    [
        None,  # no sacct, or it failed
        "",  # job unknown to the accounting
        "RUNNING|node12",
        "PENDING|None assigned",
        "COMPLETING|node12",
        "FAILED|node07",  # the job did not run on the record's host
        "FAILED|node[11-12]",
        "FAILED|node12\nRUNNING|node12",
    ],
)
def test_other_host_without_proof_of_death_is_left_alone(tmp_path, sacct, answer):
    sacct.answer = answer
    _start(tmp_path, host=OTHER_HOST, pid=1, slurm_job_id="4242")
    _assert_left_alone(tmp_path)


@pytest.mark.parametrize(
    "state", ["FAILED", "CANCELLED by 1000", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL"]
)
def test_other_host_with_finished_slurm_job_is_recovered(tmp_path, sacct, state):
    sacct.answer = "{}|node12".format(state)
    _start(tmp_path, host=OTHER_HOST, pid=1, slurm_job_id="4242")
    _assert_recovered(tmp_path)
    assert any("4242" in cmd for cmd in sacct.calls)


# --------------------------------------------- credentials of the recorded remote


@pytest.mark.parametrize(
    "url, recorded",
    [
        ("https://oauth2:TOKEN@host.org/o/r.git", "https://host.org/o/r.git"),
        ("https://TOKEN@host.org/o/r.git", "https://host.org/o/r.git"),
        ("http://user:p@ss@host.org:8080/o/r", "http://host.org:8080/o/r"),
        ("https://user:pa/ss@host.org/o/r", None),  # unencoded: not separable
        ("ssh://git@host.org:22/o/r.git", "ssh://host.org:22/o/r.git"),
        ("git+ssh://u:TOKEN@host.org/o/r", "git+ssh://host.org/o/r"),
        ("hg::https://u:TOKEN@host.org/o/r", "hg::https://host.org/o/r"),
        ("git@github.com:o/r.git", "github.com:o/r.git"),
        ("u:TOKEN@host.org:o/r.git", "host.org:o/r.git"),
        ("git@[::1]:o/r.git", "[::1]:o/r.git"),
        ("[git@host.org:2222]:o/r", "[host.org:2222]:o/r"),
        # nothing to remove
        ("https://github.com/o/r.git", "https://github.com/o/r.git"),
        ("https://host.org:8080/o/r@v2", "https://host.org:8080/o/r@v2"),
        ("https://[::1]:8080/o/r", "https://[::1]:8080/o/r"),
        ("host.org:o/r@v2.git", "host.org:o/r@v2.git"),
        ("/home/user@domain.org/r.git", "/home/user@domain.org/r.git"),
        ("../user@domain.org/r", "../user@domain.org/r"),
        ("file:///home/user@domain.org/r", "file:///home/user@domain.org/r"),
        (None, None),
    ],
)
def test_strip_userinfo(url, recorded):
    assert prov.strip_userinfo(url) == recorded


def test_git_info_records_the_remote_without_credentials(tmp_path):
    git = ["git", "-C", str(tmp_path), "-c", "user.name=t", "-c", "user.email=t@t"]
    subprocess.run(git + ["init", "-q"], check=True)
    subprocess.run(git + ["commit", "-q", "--allow-empty", "-m", "x"], check=True)
    url = "https://oauth2:TOKEN@host.org/o/r.git"
    subprocess.run(git + ["remote", "add", "origin", url], check=True)
    info = prov.git_info(str(tmp_path))
    assert info["remote"] == "https://host.org/o/r.git"
    assert "TOKEN" not in json.dumps(info)


# ------------------------------------- status of a run with missing outputs (#172)

SAMPLE = "SAMPLE"


@pytest.fixture
def data(tmp_path):
    for module in (
        "snakemake",
        "pandas",
        "snakemake_storage_plugin_http",
        "snakemake_storage_plugin_fs",
    ):
        pytest.importorskip(module)
    bam = tmp_path / SAMPLE / "bam"
    bam.mkdir(parents=True)
    for i in range(1, 7):
        (bam / "CELL{}.sort.mdup.bam".format(i)).touch()
    return tmp_path


def _final_outputs(data):
    """get_final_output() with the default config."""
    sample = data / SAMPLE
    envs = ("mc_base", "rtools", "mc_bioinfo_tools")
    return [sample / "plots" / "final_results" / "{}.txt".format(SAMPLE)] + [
        sample / "config" / "conda_export" / "{}.yaml".format(e) for e in envs
    ]


def _run_save_config(data):
    """A run that Snakemake reports as successful: it only (re)writes the saved
    config, which is also one of the final outputs."""
    target = data / SAMPLE / "config" / "config.yaml"
    out = subprocess.run(
        [sys.executable, "-m", "snakemake", "--cores", "1", "--nolock"]
        + ["--configfile", "config/config.yaml"]
        + ["--config", "data_location={}".format(data), "email="]
        + ["--forcerun", "save_config", "--", str(target)],
        cwd=REPO,
        env=dict(os.environ, LC_CTYPE="en_US.UTF-8", PYTHONDONTWRITEBYTECODE="1"),
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert out.returncode == 0, out.stderr[-3000:]
    pdir = Path(prov.provenance_dir(str(data / SAMPLE)))
    return _lines(data / SAMPLE)[-1], json.loads((pdir / prov.MANIFEST).read_text())


def test_run_with_all_final_outputs_is_a_success(data):
    for path in _final_outputs(data):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()
    record, manifest = _run_save_config(data)
    assert record["status"] == "success"
    assert "missing_outputs" not in record
    assert (
        manifest["last_successful_invocation"]["invocation_id"]
        == record["invocation_id"]
    )


def test_run_with_missing_final_outputs_is_not_a_success(data):
    final, *others = _final_outputs(data)
    for path in [final] + others:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()
    complete, _ = _run_save_config(data)
    final.unlink()
    record, manifest = _run_save_config(data)
    assert record["status"] == "incomplete"
    assert record["missing_outputs"] == [str(final)]
    assert manifest["last_invocation"]["status"] == "incomplete"
    assert (
        manifest["last_successful_invocation"]["invocation_id"]
        == complete["invocation_id"]
    )
