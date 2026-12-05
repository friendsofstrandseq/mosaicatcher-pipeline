"""Tests of the profile -> Snakemake settings translation of the watcher.

Run in the Snakemake environment used in production (and in the latest one):

    cd workflow/scripts/toolbox/watcher
    python -m unittest discover -s tests -p test_config.py -v

Each test builds a tiny pipeline in a temporary directory and launches it
through PipelineConfig.execute_pipeline, the code path of `watch` and `rerun`.
The settings the watcher hands to Snakemake are compared with those of the
equivalent `snakemake --profile ...` command line; the pipeline itself runs
only with the local executor.
"""

import dataclasses
import enum
import json
import os
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

try:
    import snakemake.api as sapi  # noqa: E402
except ImportError:  # the other watcher tests run without Snakemake
    raise unittest.SkipTest("needs Snakemake")

import yaml  # noqa: E402
from snakemake.cli import args_to_api, parse_args, parse_config  # noqa: E402

import config as watcher_config  # noqa: E402
from config import PipelineConfig  # noqa: E402

SNAKEFILE = """
rule all:
    input: "results/r.txt", "results/s.txt"

rule r:
    output: "results/r.txt"
    run:
        with open(output[0], "w") as f:
            f.write(f"runtime={resources.runtime} constraint={resources.constraint}\\n")
            f.write(f"reference={config['reference']} flag={config['flag']!r} "
                    f"samples={config['samples']!r} window={config['window']!r}\\n")

rule s:
    output: "results/s.txt"
    run:
        with open(output[0], "w") as f:
            f.write(f"runtime={resources.runtime} mem_mb={resources.mem_mb}\\n")
"""

# Every kind of key of the EMBL v9 profiles, plus rerun-triggers (#155) and
# set-resources values that are expressions or carry units.
PROFILE = """
executor: {executor}
config:
  reference: from_profile
  window: 100000
default-resources:
  - mem_mb=500
  - runtime=15*attempt
  - constraint=''
  - slurm_partition="htc-el8,htc-el10"
  - slurm_extra="" if attempt == 1 else "--begin=now+" + str(120 * (attempt - 1))
set-resources:
  r:
    runtime: "3*attempt"
    constraint: "milan|genoa|bergamo"
  s:
    runtime: "2h"
    mem: "4GB"
groups:
  r: g1
group-components:
  g1: 2
resources:
  - serial=1
set-resource-scopes:
  - serial=local
max-jobs-per-timespan: "10/10s"
slurm-init-seconds-before-status-checks: 60
max-status-checks-per-second: 0.1
default-storage-provider: none
local-storage-prefix: /tmp/snakemake/local-storage
local-cores: 4
latency-wait: 7
jobs: 150
keep-going: True
rerun-incomplete: True
rerun-triggers: mtime
retries: 2
software-deployment-method:
  - conda
conda-frontend: "conda"
conda-prefix: {tmp}/conda_envs
slurm-logdir: {tmp}/slurm_logs
slurm-keep-successful-logs: false
slurm-delete-logfiles-older-than: 30
slurm-efficiency-report: true
slurm-efficiency-report-path: "{tmp}/slurm_efficiency_report.txt"
slurm-efficiency-threshold: 0.8
"""

REPO_PROFILES = (
    Path(__file__).resolve().parents[4]
    / "snakemake_profiles" / "mosaicatcher-pipeline" / "v9" / "HPC"
)

OVERRIDES = {"flag": True, "samples": ["S1", "S2"], "reference": "hg38", "unset": None}


def _norm(o):
    """Settings objects -> plain JSON, comparable across Snakemake versions."""
    cls = type(o).__name__
    if o is None or isinstance(o, (bool, int, float, str)):
        return o
    if isinstance(o, enum.Enum):
        return o.name
    if isinstance(o, Path):
        return str(o)
    if cls == "DefaultResources":  # Snakemake < 9.23
        return sorted(o.args)
    if cls == "ParsedResource":  # Snakemake < 9.23
        return o.orig_arg
    if cls == "Resource":  # Snakemake >= 9.23
        return [repr(o), _norm(o.raw)]
    if cls == "MaxJobsPerTimespan":
        return [o.max_jobs, str(o.timespan)]
    if callable(o) and not dataclasses.is_dataclass(o):
        return "<callable>"
    if dataclasses.is_dataclass(o):
        return {
            f.name: _norm(getattr(o, f.name, None))
            for f in dataclasses.fields(o)
            if not f.name.startswith("_")
        }
    if hasattr(o, "items"):
        return {str(k): _norm(v) for k, v in sorted(o.items(), key=lambda kv: str(kv[0]))}
    if isinstance(o, (set, frozenset)):
        return sorted(json.dumps(_norm(x), sort_keys=True) for x in o)
    if isinstance(o, (list, tuple)):
        return [_norm(x) for x in o]
    return repr(o)


class Capture:
    """Records the settings DAGApi.execute_workflow receives, without running."""

    def __init__(self):
        self.settings = None

    def __call__(self, dag_api, executor="local", *args, **kwargs):
        wf = dag_api.workflow_api
        names = ["execution_settings", "remote_execution_settings",
                 "scheduling_settings", "group_settings", "executor_settings"]
        call = dict(zip(names, args), **kwargs)
        self.settings = {
            "executor": executor,
            "output": wf.snakemake_api.output_settings,
            "config": wf.config_settings,
            "resource": wf.resource_settings,
            "storage": wf.storage_settings,
            "workflow": wf.workflow_settings,
            "deployment": wf.deployment_settings,
            "dag": dag_api.dag_settings,
            **call,
        }

    def normalised(self):
        return _norm(self.settings)


class PipelineTestCase(unittest.TestCase):
    executor = "slurm"

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.pipeline = self.tmp / "pipeline"
        (self.pipeline / "workflow").mkdir(parents=True)
        (self.pipeline / "config").mkdir()
        (self.pipeline / "workflow" / "Snakefile").write_text(SNAKEFILE)
        (self.pipeline / "config" / "config.yaml").write_text(
            "reference: from_configfile\nflag: False\nsamples: []\nwindow: 1\n"
        )
        self.profile_dir = self.pipeline / "profiles" / "test"
        self.profile_dir.mkdir(parents=True)
        self.write_profile(PROFILE)
        self.data = self.tmp / "data"
        self.data.mkdir()
        self.cwd = os.getcwd()

    def tearDown(self):
        os.chdir(self.cwd)
        self._tmp.cleanup()

    def write_profile(self, text):
        (self.profile_dir / "config.v9+.yaml").write_text(
            text.format(executor=self.executor, tmp=self.tmp)
        )

    def pipeline_config(self, profile="profiles/test/config.v9+.yaml"):
        pc = PipelineConfig(
            pipeline_dir=self.pipeline,
            profile=profile,
            configfile="config/config.yaml",
            state_db=self.tmp / "state" / "watcher.db",
            max_concurrent_runs=0,
        )
        pc.config_overrides = dict(OVERRIDES)
        return pc

    def watcher_settings(self, dry_run=False, nolock=False, profile=None):
        capture = Capture()
        pc = self.pipeline_config(profile) if profile else self.pipeline_config()
        with mock.patch.object(sapi.DAGApi, "execute_workflow",
                               lambda dag, *a, **k: capture(dag, *a, **k)):
            pc.execute_pipeline(
                data_location=str(self.data), dry_run=dry_run, nolock=nolock
            )
        os.chdir(self.cwd)
        self.assertIsNotNone(capture.settings, "Snakemake was not launched")
        return capture

    def cli_settings(self, extra, profile_file=None):
        """Settings of the equivalent command line (profile config repeated:
        on the command line --config replaces the profile's config block). Lists
        are in a configfile; the watcher's rerun triggers are spelled out when
        the profile sets none."""
        capture = Capture()
        profile_file = profile_file or self.profile_dir / "config.v9+.yaml"
        profile = yaml.safe_load(profile_file.read_text()) or {}
        profile_config = profile.get("config", {})
        _, lists = PipelineConfig.split_structured_config(
            {"reference": "hg38", "samples": ["S1", "S2"]}, str(self.data)
        )
        if "rerun-triggers" not in profile:
            extra = [*extra, "--rerun-triggers", *watcher_config.SAFE_RERUN_TRIGGERS]
        argv = [
            "all", "--profile", str(profile_file.parent),
            "--snakefile", str(self.pipeline / "workflow" / "Snakefile"),
            "--directory", str(self.pipeline),
            "--configfile", str(self.pipeline / "config" / "config.yaml"),
            *map(str, lists),
            "--show-failed-logs", *extra,
            "--config", *(f"{k}={v}" for k, v in profile_config.items()),
            "flag=True", "reference='hg38'", "unset=",
            f"data_location='{self.data}'",
        ]
        with mock.patch.object(sapi.DAGApi, "execute_workflow",
                               lambda dag, *a, **k: capture(dag, *a, **k)):
            parser, args = parse_args(argv)
            self.assertTrue(args_to_api(args, parser))
        os.chdir(self.cwd)
        return capture


class ProfileToSettingsTest(PipelineTestCase):
    def test_same_settings_as_cli(self):
        for dry_run, extra in ((False, []), (True, ["--dry-run"])):
            with self.subTest(dry_run=dry_run):
                watcher = self.watcher_settings(dry_run=dry_run).normalised()
                cli = self.cli_settings(extra).normalised()
                self.assertEqual(json.dumps(watcher, indent=1, sort_keys=True),
                                 json.dumps(cli, indent=1, sort_keys=True))

    def test_repository_profiles_same_as_cli(self):
        """The EMBL v9 profiles of this repository, watcher vs command line."""
        for name in ("slurm_EMBL_apptainer", "slurm_EMBL_conda"):
            profile = REPO_PROFILES / name / "config.v9+.yaml"
            for dry_run, extra in ((False, []), (True, ["--dry-run"])):
                with self.subTest(profile=name, dry_run=dry_run):
                    watcher = self.watcher_settings(dry_run=dry_run, profile=str(profile))
                    cli = self.cli_settings(extra, profile_file=profile)
                    self.assertEqual(
                        json.dumps(watcher.normalised(), indent=1, sort_keys=True),
                        json.dumps(cli.normalised(), indent=1, sort_keys=True),
                    )

    def test_profile_keys_reach_settings(self):
        s = self.watcher_settings().settings
        self.assertEqual(s["executor"], "slurm")
        self.assertEqual({t.name for t in s["dag"].rerun_triggers}, {"MTIME"})
        self.assertTrue(s["dag"].force_incomplete)
        self.assertEqual(set(s["dag"].targets), {"all"})
        self.assertEqual(Path(s["storage"].local_storage_prefix),
                         Path("/tmp/snakemake/local-storage"))
        self.assertIsNone(s["storage"].default_storage_provider)
        self.assertEqual(dict(s["group_settings"].overwrite_groups), {"r": "g1"})
        self.assertEqual(dict(s["group_settings"].group_components), {"g1": 2})
        self.assertEqual(s["execution_settings"].retries, 2)
        self.assertEqual(s["execution_settings"].latency_wait, 7)
        self.assertTrue(s["execution_settings"].keep_going)
        self.assertTrue(s["execution_settings"].lock)
        self.assertEqual(s["resource"].nodes, 150)
        self.assertEqual(s["resource"].local_cores, 4)
        self.assertEqual(s["scheduling_settings"].max_jobs_per_timespan.max_jobs, 10)
        self.assertEqual(s["remote_execution_settings"].max_status_checks_per_second, 0.1)
        ex = s["executor_settings"]
        self.assertEqual(ex.init_seconds_before_status_checks, 60)
        self.assertEqual(Path(ex.logdir), self.tmp / "slurm_logs")
        self.assertTrue(ex.efficiency_report)
        self.assertEqual(Path(s["deployment"].conda_prefix), self.tmp / "conda_envs")
        self.assertEqual({m.name for m in s["deployment"].deployment_method}, {"CONDA"})
        self.assertTrue(s["output"].show_failed_logs)

    def test_config_merge_order(self):
        """configfile < profile config < watcher overrides < data_location.
        Lists go to a configfile, never to --config."""
        config = parse_config(self.watcher_settings().settings["config"].config_args)
        self.assertEqual(config["reference"], "hg38")  # override beats profile
        self.assertEqual(config["window"], 100000)  # profile beats configfile
        self.assertIs(config["flag"], True)
        self.assertNotIn("samples", config)
        self.assertIsNone(config["unset"])
        self.assertEqual(config["data_location"], str(self.data))
        cs = self.watcher_settings().settings["config"]
        self.assertEqual(cs.overwrite_config["window"], 100000)
        self.assertEqual(cs.overwrite_config["reference"], "hg38")
        self.assertEqual(cs.overwrite_config["samples"], ["S1", "S2"])

    def test_nolock(self):
        s = self.watcher_settings(nolock=True).settings
        self.assertFalse(s["execution_settings"].lock)

    def test_safe_defaults_for_missing_keys(self):
        """Keys missing from the profile fall back to the watcher's safe values
        (the CLI/API defaults would be unlimited)."""
        minimal = "executor: slurm\n"
        self.write_profile(minimal)
        s = self.watcher_settings().settings
        self.assertEqual(s["resource"].nodes, watcher_config.SAFE_JOBS)
        self.assertEqual(s["resource"].local_cores, watcher_config.SAFE_LOCAL_CORES)
        timespan = s["scheduling_settings"].max_jobs_per_timespan
        self.assertEqual((timespan.max_jobs, timespan.timespan), (100, 1))
        self.assertEqual({t.name for t in s["dag"].rerun_triggers}, {"MTIME", "INPUT"})
        self.assertEqual(s["remote_execution_settings"].max_status_checks_per_second,
                         watcher_config.SAFE_MAX_STATUS_CHECKS_PER_SECOND)
        self.assertEqual(s["executor_settings"].init_seconds_before_status_checks,
                         watcher_config.SAFE_INIT_SECONDS_BEFORE_STATUS_CHECKS)
        self.assertEqual(s["execution_settings"].retries, 4)
        self.assertTrue(s["execution_settings"].keep_going)
        self.assertTrue(s["dag"].force_incomplete)

    def test_profile_without_executor_runs_on_slurm(self):
        """Snakemake's own default is the local executor: the watcher would run a
        whole plate on the login node."""
        self.write_profile("jobs: 150\n")
        s = self.watcher_settings().settings
        self.assertEqual(s["executor"], "slurm")
        self.assertEqual(s["executor_settings"].init_seconds_before_status_checks,
                         watcher_config.SAFE_INIT_SECONDS_BEFORE_STATUS_CHECKS)
        dry = self.watcher_settings(dry_run=True).settings
        # recent Snakemake keeps the executor and adds a dry-run "pseudo executor"
        self.assertEqual(dry.get("pseudo_executor") or dry["executor"], "dryrun")

    def test_profile_executor_wins(self):
        self.write_profile("executor: local\n")
        self.assertEqual(self.watcher_settings().settings["executor"], "local")

    def test_profile_given_as_file(self):
        """The watcher's --profile option names the YAML file; Snakemake reads
        exactly that file (a directory with config.yaml and config.v9+.yaml
        resolves to config.v9+.yaml)."""
        (self.profile_dir / "config.yaml").write_text("executor: local\nlatency-wait: 99\n")
        s = self.watcher_settings().settings
        self.assertEqual(s["execution_settings"].latency_wait, 7)


class SetResourcesTest(PipelineTestCase):
    """set-resources values are parsed like on the command line: expressions
    (evaluated per attempt) and units, not only integers."""

    executor = "local"

    def test_expressions_and_units_reach_the_job(self):
        self.pipeline_config().execute_pipeline(data_location=str(self.data))
        os.chdir(self.cwd)
        r = (self.pipeline / "results" / "r.txt").read_text().splitlines()
        self.assertEqual(r[0], "runtime=3 constraint=milan|genoa|bergamo")  # 3*attempt
        self.assertEqual(r[1], "reference=hg38 flag=True samples=['S1', 'S2'] window=100000")
        s = (self.pipeline / "results" / "s.txt").read_text().splitlines()
        self.assertEqual(s[0], "runtime=120 mem_mb=4000")  # 2h, 4GB

    def test_dry_run(self):
        self.pipeline_config().execute_pipeline(data_location=str(self.data), dry_run=True)
        os.chdir(self.cwd)
        self.assertFalse((self.pipeline / "results" / "r.txt").exists())

    def test_failure_raises(self):
        (self.pipeline / "workflow" / "Snakefile").write_text(
            "rule all:\n    input: 'missing_input_without_rule.txt'\n"
        )
        with self.assertRaises(RuntimeError):
            self.pipeline_config().execute_pipeline(data_location=str(self.data))
        os.chdir(self.cwd)

    def test_bad_profile_raises_instead_of_exiting(self):
        self.write_profile("executor: local\nno-such-option: 1\n")
        with self.assertRaises(RuntimeError):
            self.pipeline_config().execute_pipeline(data_location=str(self.data))
        os.chdir(self.cwd)


class ConfigEntriesTest(unittest.TestCase):
    def test_round_trip_through_snakemake_parser(self):
        values = {
            "b_true": True, "b_false": False, "an_int": 5, "a_float": 0.5, "reference": "hg38",
            "path": "/g/korbel/STOCKS_WF/x", "email": "a.b@embl.de",
            "lst": ["S1", "S2"], "none": None,
        }
        parsed = parse_config(watcher_config._config_entries(values))
        self.assertEqual(parsed, values)


if __name__ == "__main__":
    unittest.main()
