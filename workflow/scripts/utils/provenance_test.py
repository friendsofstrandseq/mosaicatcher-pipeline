"""Tests of the run provenance (provenance.py and rules/provenance.smk).

Run with:  pytest workflow/scripts/utils/provenance_test.py
(needs pytest and pyyaml; no SLURM, sacct is mocked)
"""

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

UTILS = Path(__file__).resolve().parent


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
    return sorted(os.listdir(os.path.join(prov.provenance_dir(str(sample)), ".running")))


def _lines(sample):
    path = Path(prov.provenance_dir(str(sample))) / prov.INVOCATIONS
    return [json.loads(l) for l in path.read_text().splitlines()] if path.exists() else []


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
