"""PipelineConfig dataclass for the sequencing run watcher (AVITI + Illumina).

The Snakemake profile YAML is the single source of truth for execution
settings: the watcher hands it to Snakemake's own command-line parser, so every
profile key is read exactly as `snakemake --profile ...` reads it. Only
watcher-specific settings and pipeline config overrides live here.
"""

import fcntl
import os
import shlex
import time
from contextlib import contextmanager
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path
from datetime import datetime
import logging

import yaml

from runs import (
    DEFAULT_MOUSE_PLATE_PATTERN,
    DEFAULT_MOUSE_REFERENCE,
    classify_run,
    missing_final_results,
)

logger = logging.getLogger(__name__)

# Pipeline modes whose targets are not plots/final_results/{sample}.txt
MODES_WITHOUT_FINAL_RESULTS = ("ashleys_pipeline_only", "breakpointR_only", "whatshap_only")


class IncompleteRunError(RuntimeError):
    """Snakemake reported success, but plates are missing their final results."""


# SLURM load safety defaults, used when the profile does not set the key
# (see "Being nice to SLURM" in the docs and the EMBL v9 profiles).
SAFE_JOBS = 150
SAFE_LOCAL_CORES = 16
# Same as the CLI default, which never throttles in practice. A throttling limit
# leaks scheduler timer threads in Snakemake <= 9.27.2 (snakemake#4372), see the
# EMBL profiles.
SAFE_MAX_JOBS_PER_TIMESPAN = "100/1s"
SAFE_MAX_STATUS_CHECKS_PER_SECOND = 0.1
SAFE_INIT_SECONDS_BEFORE_STATUS_CHECKS = 60
# What makes Snakemake rerun a job that already has its output. Snakemake's own default
# also reruns on changed code, parameters and software environment, so moving the
# watcher to a new pipeline version (or restarting it) would recompute finished work.
# The watcher only reruns a job when its inputs are newer or changed.
SAFE_RERUN_TRIGGERS = ("mtime", "input")
RERUN_TRIGGERS = ("mtime", "params", "input", "software-env", "code")

# Command-line defaults of the watcher, added only when the profile does not set
# the key (any of the keys of the tuple): the command-line defaults would be the
# local executor (a whole plate on the login node), no retries, no --keep-going,
# 5 s latency wait.
# Keys are profile keys (long option names); SLURM-only ones apply only when the
# profile's executor is slurm.
WATCHER_DEFAULTS = [
    (("executor",), ["--executor", "slurm"], False),
    (("jobs",), ["--jobs", str(SAFE_JOBS)], False),
    (("local-cores",), ["--local-cores", str(SAFE_LOCAL_CORES)], False),
    (
        ("max-jobs-per-timespan", "max-jobs-per-second"),
        ["--max-jobs-per-timespan", SAFE_MAX_JOBS_PER_TIMESPAN],
        False,
    ),
    (
        ("max-status-checks-per-second",),
        ["--max-status-checks-per-second", str(SAFE_MAX_STATUS_CHECKS_PER_SECOND)],
        False,
    ),
    (
        ("slurm-init-seconds-before-status-checks",),
        [
            "--slurm-init-seconds-before-status-checks",
            str(SAFE_INIT_SECONDS_BEFORE_STATUS_CHECKS),
        ],
        True,
    ),
    (("retries",), ["--retries", "4"], False),
    (("latency-wait",), ["--latency-wait", "60"], False),
    (("keep-going",), ["--keep-going"], False),
    (("rerun-incomplete",), ["--rerun-incomplete"], False),
    (("show-failed-logs",), ["--show-failed-logs"], False),
]


@contextmanager
def run_slot(slots_dir: Path, max_runs: int, poll_seconds: int = 60):
    """Hold one of `max_runs` per-user run slots while Snakemake runs.

    Every `watch` and `rerun` process of the same user shares `slots_dir`, so at
    most `max_runs` SLURM-executing controllers run at once; the next one waits.
    The slots are flock()ed files: the kernel releases them when the process
    exits, even after a crash or `kill -9`, so a slot can never stay stuck.
    """
    if max_runs <= 0:  # 0 disables the guard
        yield None
        return
    slots_dir.mkdir(parents=True, exist_ok=True)
    waited = 0
    while True:
        for i in range(max_runs):
            fh = open(slots_dir / f"slot-{i}.lock", "a+")
            try:
                fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError:
                fh.close()
                continue
            fh.seek(0)
            fh.truncate()
            fh.write(f"pid={os.getpid()} since={datetime.now().isoformat()}\n")
            fh.flush()
            logger.info("Acquired run slot %d/%d (%s)", i + 1, max_runs, slots_dir)
            try:
                yield i
            finally:
                fcntl.flock(fh, fcntl.LOCK_UN)
                fh.close()
            return
        if waited % 600 == 0:
            logger.info(
                "All %d run slots busy (%s): waiting for a running pipeline to "
                "finish before submitting to SLURM",
                max_runs,
                slots_dir,
            )
        time.sleep(poll_seconds)
        waited += poll_seconds


def _current_year() -> int:
    return datetime.now().year


def rerun_trigger_names(profile: dict) -> list:
    """Names of the rerun triggers: `rerun-triggers` of the profile, else SAFE_RERUN_TRIGGERS."""
    raw = profile.get("rerun-triggers", SAFE_RERUN_TRIGGERS)
    names = [raw] if isinstance(raw, str) else list(raw)
    names = [str(n).strip().lower().replace("_", "-") for n in names]
    unknown = [n for n in names if n not in RERUN_TRIGGERS]
    if unknown or not names:
        raise ValueError(
            "rerun-triggers: unknown or empty (%s); choose among %s" % (", ".join(unknown) or "empty", ", ".join(RERUN_TRIGGERS))
        )
    return names


def _load_profile(profile_path: Path) -> dict:
    """Load and return a Snakemake profile YAML."""
    with open(profile_path) as f:
        data = yaml.safe_load(f)
    return data or {}


def _profile_arg(profile_path: Path) -> str:
    """Value of --profile that makes Snakemake read exactly `profile_path`.

    Snakemake 9.13 only accepts a profile directory, in which it picks the
    config.vN+.yaml of the highest N it supports (config.v9+.yaml over
    config.yaml); recent versions (9.27) also accept the YAML file itself.
    """
    from snakemake.cli import get_profile_dir

    target = profile_path.resolve()
    for candidate in (profile_path.parent, profile_path):
        try:
            entry = get_profile_dir(str(candidate))
        except OSError:  # a file given to a version that expects a directory
            entry = None
        if entry is not None and Path(entry[1]).resolve() == target:
            return str(candidate)
    raise ValueError(
        f"This Snakemake version does not read {profile_path} as a profile: "
        f"given its directory, it selects another file of that directory. "
        f"Put the profile in a directory of its own."
    )


def _watcher_default_args(prof: dict) -> list:
    """WATCHER_DEFAULTS for the keys the profile does not set."""
    slurm = prof.get("executor", "slurm") == "slurm"
    argv = []
    for keys, args, slurm_only in WATCHER_DEFAULTS:
        if any(key in prof for key in keys) or (slurm_only and not slurm):
            continue
        argv.extend(args)
    return argv


def _config_entries(config: dict) -> list:
    """`--config` entries for a dict of Python values.

    Encoded as Snakemake encodes the config it passes to its own jobs
    (snakemake.common.dict_to_key_value_args with repr_obj=True), so the main
    process and the SLURM jobs parse the same values; None is an empty value,
    which Snakemake parses back to None.
    """
    entries = []
    for key, value in config.items():
        if value is None:
            entries.append(f"{key}=")
        elif isinstance(value, str):
            entries.append(f"{key}='{value}'")
        else:
            entries.append(f"{key}={value!r}")
    return entries


@dataclass
class PipelineConfig:
    """All settings for the AVITI watcher and MosaiCatcher pipeline execution.

    Execution/deployment/resource settings are loaded from the Snakemake profile
    YAML. Only watcher-specific settings and pipeline config overrides are defined here.
    """

    # --- Watcher settings ---
    watch_dir: Path = Path("/g/korbel/STOCKS/Data/Assay/sequencing")
    dest_base: Path = Path("/g/korbel/STOCKS_WF/mosaicatcher-pipeline")
    poll_interval: int = 300  # seconds between scans
    # First year folder to scan. Every year from since_year to the current year is
    # scanned, and the current year is re-read on every scan (no restart in January).
    since_year: int = 2025
    # Plates with fewer libraries are not Strand-seq plates (bulk, test libraries).
    min_libs_per_plate: int = 16
    # Plates whose name matches this pattern are run with mouse_reference, the
    # others with config_overrides["reference"]. Empty pattern: no mouse plates.
    mouse_plate_pattern: str = DEFAULT_MOUSE_PLATE_PATTERN
    mouse_reference: str = DEFAULT_MOUSE_REFERENCE

    # --- Pipeline settings ---
    pipeline_dir: Path = Path(
        "/g/korbel2/weber/workspace/StrandSeq_workspace/DEV/"
        "mosaicatcher-pipeline-friendsofstrandseq"
    )
    configfile: str = "config/config.yaml"

    # Profile YAML — single source of truth for execution settings
    # Relative to pipeline_dir
    profile: str = (
        "workflow/snakemake_profiles/mosaicatcher-pipeline/"
        "v9/HPC/slurm_EMBL_apptainer/config.v9+.yaml"
    )

    @property
    def profile_path(self) -> Path:
        return self.pipeline_dir / self.profile

    def years_to_scan(self) -> list[int]:
        return list(range(self.since_year, _current_year() + 1))

    def classify(self, info):
        """Strand-seq plates of a run and the reference of each (runs.RunPlan)."""
        return classify_run(
            info,
            min_libs=self.min_libs_per_plate,
            default_reference=self.config_overrides.get("reference", "hg38"),
            mouse_reference=self.mouse_reference,
            mouse_pattern=self.mouse_plate_pattern or None,
        )


    # Pipeline config overrides (merged on top of profile's config section).
    # Booleans must be real bool values: the pipeline uses `is True` / `is False`
    # identity checks (see workflow/Snakefile and common.smk), which the strings
    # "True" / "False" silently fail.
    config_overrides: dict = field(
        default_factory=lambda: {
            "reference": "hg38",
            "reference_base_dir": "/scratch/korbel/shared/references",
            "multistep_normalisation": True,
            "MultiQC": False,
            "genome_browsing_files_generation": False,
            "ashleys_pipeline": True,
            "ashleys_pipeline_only": False,
            "hgsvc_based_normalized_counts": False,
            "bypass_ashleys": False,
            "breakpointR": False,
            "email": "thomas.weber@embl.de",
            # SUCCESS e-mails also reach the team list and the plate owner (first name in
            # the EMBL group 321); failures go to `email` only. Needs pipeline >= 2.5.2.
            "email_team": "korbeltechs@embl.de",
            "email_owner_lookup": True,
        }
    )

    # --- State tracking ---
    state_db: Path = Path.home() / ".mosaicatcher-watcher" / "watcher.db"

    # --- SLURM load safety ---
    # Maximum number of pipelines that submit to SLURM at the same time, over all
    # `watch` and `rerun` processes of this user (they share the slot files below).
    # Each controller polls sacct, submits jobs and starts local rules on the
    # login node; 0 disables the limit.
    max_concurrent_runs: int = 2
    run_slots_dir: Path = Path.home() / ".mosaicatcher-watcher" / "run_slots"
    # Runs the watcher processes at the same time. 1: one run after the other, in
    # this process. N > 1: N runs in parallel, each Snakemake controller in its own
    # subprocess (Snakemake keeps global state, so two cannot share a process).
    # Raise max_concurrent_runs to at least N, or the extra runs wait for a slot.
    parallel_runs: int = 1

    def to_json(self) -> str:
        """Serialise the settings, for a subprocess that executes one pipeline group."""
        return json.dumps(asdict(self), default=str)

    @classmethod
    def from_json(cls, text: str) -> "PipelineConfig":
        data = json.loads(text)
        for key in ("watch_dir", "dest_base", "pipeline_dir", "state_db", "run_slots_dir"):
            if key in data:
                data[key] = Path(data[key])
        return cls(**data)

    def verify_outputs(self, config: dict, data_location: str) -> None:
        """Raise IncompleteRunError when a requested plate has no final_results.

        Snakemake can end successfully although restarted jobs were never
        resubmitted (issue #172), so its exit status alone is not enough.
        """
        if any(str(config.get(mode, False)).lower() == "true" for mode in MODES_WITHOUT_FINAL_RESULTS):
            return
        plates = list(config.get("samples_to_process") or [])
        missing = missing_final_results(Path(data_location), plates)
        if missing:
            total = f" of {len(plates)}" if plates else ""
            raise IncompleteRunError(
                f"Snakemake reported success but {len(missing)}{total} plates have no "
                f"final_results: {', '.join(missing)}"
            )

    def fetch_overrides(self, run_id: str) -> dict:
        """Override in subclass to connect to LIMS/API for per-run config."""
        return {}

    @staticmethod
    def split_structured_config(config: dict, data_location: str) -> tuple[dict, list[Path]]:
        """Move list/dict config values into a YAML configfile.

        Snakemake copies --config values into the sbatch --wrap command of every
        SLURM job. A list such as samples_to_process=['A', 'B'] contains quotes
        and a space, and breaks the quoting ("sbatch: error: Script arguments not
        permitted with --wrap option"). Configfiles are passed by path instead.
        Values passed via --config win over configfiles, so the structured keys
        are dropped from the returned dict and the file holds their final value.
        """
        structured = {k: v for k, v in config.items() if isinstance(v, (list, tuple, dict))}
        if not structured:
            return config, []
        scalars = {k: v for k, v in config.items() if k not in structured}
        cfg_dir = Path(data_location) / "config"
        cfg_dir.mkdir(parents=True, exist_ok=True)
        ref = config.get("reference", "default")
        path = cfg_dir / f"watcher_overrides_{ref}.yaml"
        with open(path, "w") as f:
            yaml.safe_dump(
                {k: list(v) if isinstance(v, tuple) else v for k, v in structured.items()},
                f,
                default_flow_style=False,
            )
        return scalars, [path]

    def snakemake_argv(
        self, dry_run: bool = False, nolock: bool = False, extra_configfiles: tuple = ()
    ) -> list:
        """Snakemake command line of a launch, without the pipeline config.

        The profile, the pipeline (Snakefile, working directory, config files),
        the target, the rerun triggers (the profile's, else SAFE_RERUN_TRIGGERS)
        and the watcher defaults for keys the profile does not set.
        """
        prof = _load_profile(self.profile_path)
        argv = [
            "all",
            "--profile",
            _profile_arg(self.profile_path),
            "--snakefile",
            str(self.pipeline_dir / "workflow" / "Snakefile"),
            "--directory",
            str(self.pipeline_dir),
            "--configfile",
            str(self.pipeline_dir / self.configfile),
            *map(str, extra_configfiles),
            "--rerun-triggers",
            *rerun_trigger_names(prof),
        ]
        argv += _watcher_default_args(prof)
        if dry_run:
            argv.append("--dry-run")
        # --nolock: skip Snakemake's working-directory lock, e.g. to resume
        # after the previous run was killed and left a stale lock.
        if nolock:
            argv.append("--nolock")
        return argv

    def execute_pipeline(
        self,
        data_location: str,
        dry_run: bool = False,
        nolock: bool = False,
        run_overrides: dict | None = None,
    ) -> bool:
        """Run the pipeline through Snakemake's own command-line front end.

        The profile is read by Snakemake's argument parser and turned into API
        settings by snakemake.cli.args_to_api, as for `snakemake --profile ...`:
        every profile key (set-resources expressions, storage, executor plugin
        settings, ...) means the same as on the command line, in every Snakemake
        version. The watcher only adds the pipeline config, merged as: profile
        config block < config_overrides < run_overrides < data_location <
        fetch_overrides, and the run slot. List and dict values go to a
        configfile (see split_structured_config).

        Returns True on success; raises RuntimeError when Snakemake fails, and
        IncompleteRunError when it succeeds but plates lack their final results.
        """
        from snakemake.cli import args_to_api, parse_args

        run_id = Path(data_location).name
        overrides = dict(self.config_overrides)
        overrides.update(run_overrides or {})
        overrides["data_location"] = data_location
        overrides.update(self.fetch_overrides(run_id))
        profile_config = _load_profile(self.profile_path).get("config")
        if not isinstance(profile_config, dict):  # unset, or a list of "key=value"
            profile_config = {}
        requested = {**profile_config, **overrides}
        scalars, extra_configfiles = self.split_structured_config(requested, data_location)

        argv = self.snakemake_argv(
            dry_run=dry_run, nolock=nolock, extra_configfiles=extra_configfiles
        )
        try:
            parser, args = parse_args(argv)
        except SystemExit as e:  # argparse error: must not end the watcher
            raise RuntimeError(
                f"Snakemake rejected the command line (exit status {e.code}): "
                f"snakemake {shlex.join(argv)}"
            ) from None
        # The profile's config block, then ours. (On the command line, --config
        # would replace the profile's block instead of adding to it.) Keys moved
        # to the configfile are left out: --config would win over the file.
        from_profile = [
            entry
            for entry in args.config or []
            if entry.split("=", 1)[0] in scalars or entry.split("=", 1)[0] not in requested
        ]
        args.config = from_profile + _config_entries(
            {k: v for k, v in overrides.items() if k in scalars}
        )

        logger.info(
            "Launching Snakemake: data_location=%s, profile=%s, command line: "
            "snakemake %s --config %s",
            data_location,
            self.profile_path,
            shlex.join(argv),
            shlex.join(args.config),
        )

        # A dry run submits nothing: it does not need a run slot.
        max_runs = 0 if dry_run else self.max_concurrent_runs
        with run_slot(self.run_slots_dir, max_runs):
            try:
                # Snakemake logs the error itself and returns False.
                ok = args_to_api(args, parser)
            except SystemExit as e:
                raise RuntimeError(f"Snakemake exited (status {e.code})") from None
        if not ok:
            raise RuntimeError(
                f"Snakemake failed for {data_location}: see the Snakemake log "
                f"({self.pipeline_dir / '.snakemake' / 'log'})"
            )

        if not dry_run:
            self.verify_outputs(requested, data_location)
        logger.info("Snakemake execution completed successfully.")
        return True
