"""PipelineConfig dataclass for the AVITI run watcher.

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
from dataclasses import dataclass, field
from pathlib import Path
from datetime import datetime
import logging

import yaml

logger = logging.getLogger(__name__)

# SLURM load safety defaults, used when the profile does not set the key
# (see "Being nice to SLURM" in the docs and the EMBL v9 profiles).
SAFE_JOBS = 150
SAFE_LOCAL_CORES = 4
SAFE_MAX_JOBS_PER_TIMESPAN = "10/10s"
SAFE_MAX_STATUS_CHECKS_PER_SECOND = 0.1
SAFE_INIT_SECONDS_BEFORE_STATUS_CHECKS = 60

# Command-line defaults of the watcher, added only when the profile does not set
# the key (any of the keys of the tuple): the command-line defaults would be an
# unlimited submission rate, no retries, no --keep-going, 5 s latency wait.
# Keys are profile keys (long option names); SLURM-only ones apply only when the
# profile's executor is slurm.
WATCHER_DEFAULTS = [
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
    slurm = prof.get("executor") == "slurm"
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
    year: int = field(default_factory=lambda: datetime.now().year)
    run_pattern: str = r"^\d{4}-\d{2}-\d{2}_AV\d+_.+$"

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

    def fetch_overrides(self, run_id: str) -> dict:
        """Override in subclass to connect to LIMS/API for per-run config."""
        return {}

    def snakemake_argv(
        self, dry_run: bool = False, nolock: bool = False
    ) -> list:
        """Snakemake command line of a launch, without the pipeline config.

        The profile, the pipeline (Snakefile, working directory, config file),
        the target, and the watcher defaults for keys the profile does not set.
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
        self, data_location: str, dry_run: bool = False, nolock: bool = False
    ) -> bool:
        """Run the pipeline through Snakemake's own command-line front end.

        The profile is read by Snakemake's argument parser and turned into API
        settings by snakemake.cli.args_to_api, as for `snakemake --profile ...`:
        every profile key (rerun-triggers, set-resources expressions, storage,
        executor plugin settings, ...) means the same as on the command line,
        in every Snakemake version. The watcher only adds the pipeline config
        (profile config block, then config_overrides, data_location and
        fetch_overrides, later ones winning) and the run slot.

        Returns True on success; raises RuntimeError when Snakemake fails.
        """
        from snakemake.cli import args_to_api, parse_args

        run_id = Path(data_location).name
        config = dict(self.config_overrides)
        config["data_location"] = data_location
        config.update(self.fetch_overrides(run_id))

        argv = self.snakemake_argv(dry_run=dry_run, nolock=nolock)
        try:
            parser, args = parse_args(argv)
        except SystemExit as e:  # argparse error: must not end the watcher
            raise RuntimeError(
                f"Snakemake rejected the command line (exit status {e.code}): "
                f"snakemake {shlex.join(argv)}"
            ) from None
        # The profile's config block, then ours. (On the command line, --config
        # would replace the profile's block instead of adding to it.)
        args.config = list(args.config or []) + _config_entries(config)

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

        logger.info("Snakemake execution completed successfully.")
        return True
