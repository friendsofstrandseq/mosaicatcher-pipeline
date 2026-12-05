"""PipelineConfig dataclass for the sequencing run watcher (AVITI + Illumina).

Loads execution settings from a Snakemake v9 profile YAML so the profile
remains the single source of truth. Only watcher-specific settings and
pipeline config overrides live here.
"""

import fcntl
import os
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


def _expand_user_vars(value):
    """Expand $USER and ~ in string values."""
    if isinstance(value, str):
        return os.path.expandvars(os.path.expanduser(value))
    return value


def _key_values(value) -> dict:
    """Profile value given as a mapping or as a list of "key=value" strings
    (e.g. `resources: [serial=1]`) -> dict; integer strings become int."""
    if not value:
        return {}
    if isinstance(value, dict):
        items = value.items()
    else:
        items = (str(entry).split("=", 1) for entry in value)
    out = {}
    for key, val in items:
        key = str(key).strip()
        if isinstance(val, str):
            val = val.strip()
            if val.lstrip("-").isdigit():
                val = int(val)
        out[key] = val
    return out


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

    def execute_pipeline(
        self,
        data_location: str,
        dry_run: bool = False,
        nolock: bool = False,
        run_overrides: dict | None = None,
    ) -> bool:
        """Run pipeline via Snakemake v9 Python API.

        All execution settings are read from the profile YAML. Config is merged
        as: profile config < config_overrides < run_overrides < fetch_overrides.
        Returns True on success.
        """
        import immutables
        from snakemake.api import (
            SnakemakeApi,
            OutputSettings,
            ConfigSettings,
            ResourceSettings,
            DeploymentSettings,
            DeploymentMethod,
            DefaultResources,
            DAGSettings,
            ExecutionSettings,
            SchedulingSettings,
            RemoteExecutionSettings,
            StorageSettings,
        )
        from snakemake.settings.types import GroupSettings, MaxJobsPerTimespan
        from snakemake.settings.enums import RerunTrigger
        from snakemake_executor_plugin_slurm import (
            ExecutorSettings as SlurmExecutorSettings,
        )

        # Load profile
        prof = _load_profile(self.profile_path)

        # --- SLURM load safety ---
        # Unlike the CLI, the API has no default submission limit (None means
        # unlimited), so pass the CLI default unless the profile sets one.
        # "max-jobs-per-timespan" wins over the deprecated "max-jobs-per-second",
        # as on the command line.
        if "max-jobs-per-timespan" in prof:
            max_jobs_per_timespan = MaxJobsPerTimespan.parse_choice(
                str(prof["max-jobs-per-timespan"])
            )
        elif "max-jobs-per-second" in prof:
            max_jobs_per_timespan = MaxJobsPerTimespan(int(prof["max-jobs-per-second"]))
        else:
            max_jobs_per_timespan = MaxJobsPerTimespan.parse_choice(
                SAFE_MAX_JOBS_PER_TIMESPAN
            )

        # --- Config ---
        # Start with profile's config section, layer our overrides, then per-run
        run_id = Path(data_location).name
        config = dict(prof.get("config", {}))
        config.update(self.config_overrides)
        config.update(run_overrides or {})
        config["data_location"] = data_location
        config.update(self.fetch_overrides(run_id))
        requested = dict(config)  # lists move to a configfile below
        config, extra_configfiles = self.split_structured_config(config, data_location)

        # --- Resources ---
        default_resources_list = prof.get("default-resources", [])
        set_resources = prof.get("set-resources", {})
        overwrite_resources = immutables.Map(
            {
                rule: immutables.Map(resources)
                for rule, resources in set_resources.items()
            }
        )

        # Global resources and their scopes (e.g. the local "serial" resource
        # that sizes packed job groups for sequential execution, see the profile).
        global_resources = _key_values(prof.get("resources"))
        resource_scopes = _key_values(prof.get("set-resource-scopes"))

        # --- Job groups ---
        # Rule-to-group overrides (`groups`) and the number of independent group
        # jobs packed into one SLURM job (`group-components`). Without them the
        # API runs every group with one component, i.e. the profile's packing
        # would be silently ignored.
        group_settings = GroupSettings(
            overwrite_groups=immutables.Map(_key_values(prof.get("groups"))),
            group_components=immutables.Map(
                {k: int(v) for k, v in _key_values(prof.get("group-components")).items()}
            ),
        )

        # --- Deployment ---
        deployment_methods_raw = prof.get("software-deployment-method", [])
        deployment_map = {
            "conda": DeploymentMethod.CONDA,
            "apptainer": DeploymentMethod.APPTAINER,
        }
        deployment_methods = frozenset(
            deployment_map[m] for m in deployment_methods_raw if m in deployment_map
        )

        # --- Executor ---
        executor_name = "dryrun" if dry_run else prof.get("executor", "slurm")

        logger.info(
            "Launching Snakemake API: executor=%s, data_location=%s, profile=%s",
            executor_name,
            data_location,
            self.profile_path,
        )

        # A dry run submits nothing: it does not need a run slot.
        max_runs = 0 if dry_run else self.max_concurrent_runs
        with run_slot(self.run_slots_dir, max_runs), SnakemakeApi(
            OutputSettings(verbose=False, show_failed_logs=True, dryrun=dry_run)
        ) as api:
            workflow_api = api.workflow(
                resource_settings=ResourceSettings(
                    nodes=prof.get("jobs", SAFE_JOBS),
                    local_cores=prof.get("local-cores", SAFE_LOCAL_CORES),
                    default_resources=DefaultResources(default_resources_list),
                    overwrite_resources=overwrite_resources,
                    resources=immutables.Map(global_resources),
                    overwrite_resource_scopes=immutables.Map(resource_scopes),
                ),
                config_settings=ConfigSettings(
                    configfiles=[self.pipeline_dir / self.configfile, *extra_configfiles],
                    config=config,
                ),
                deployment_settings=DeploymentSettings(
                    deployment_method=deployment_methods,
                    conda_prefix=Path(_expand_user_vars(prof.get("conda-prefix", ""))),
                    conda_frontend=prof.get("conda-frontend", "conda"),
                    apptainer_prefix=Path(
                        _expand_user_vars(prof.get("apptainer-prefix", ""))
                    ),
                    apptainer_args=prof.get("apptainer-args", ""),
                ),
                storage_settings=StorageSettings(
                    default_storage_provider=(
                        None
                        if str(prof.get("default-storage-provider", "")).lower()
                        in ("none", "")
                        else prof["default-storage-provider"]
                    ),
                ),
                snakefile=self.pipeline_dir / "workflow" / "Snakefile",
                workdir=self.pipeline_dir,
            )

            dag_api = workflow_api.dag(
                dag_settings=DAGSettings(
                    targets=frozenset({"all"}),
                    force_incomplete=prof.get("rerun-incomplete", True),
                    rerun_triggers=frozenset(RerunTrigger[n.upper().replace("-", "_")] for n in rerun_trigger_names(prof)),
                )
            )

            dag_api.execute_workflow(
                executor=executor_name,
                execution_settings=ExecutionSettings(
                    retries=prof.get("retries", 4),
                    latency_wait=prof.get("latency-wait", 60),
                    keep_going=prof.get("keep-going", True),
                    # --nolock: skip Snakemake's working-directory lock, e.g. to resume
                    # after the previous run was killed and left a stale lock.
                    lock=not nolock,
                ),
                scheduling_settings=SchedulingSettings(
                    max_jobs_per_timespan=max_jobs_per_timespan,
                ),
                group_settings=group_settings,
                remote_execution_settings=RemoteExecutionSettings(
                    max_status_checks_per_second=prof.get(
                        "max-status-checks-per-second",
                        SAFE_MAX_STATUS_CHECKS_PER_SECOND,
                    ),
                ),
                executor_settings=SlurmExecutorSettings(
                    init_seconds_before_status_checks=prof.get(
                        "slurm-init-seconds-before-status-checks",
                        SAFE_INIT_SECONDS_BEFORE_STATUS_CHECKS,
                    ),
                    logdir=Path(_expand_user_vars(prof.get("slurm-logdir", ""))),
                    keep_successful_logs=prof.get("slurm-keep-successful-logs", False),
                    delete_logfiles_older_than=prof.get(
                        "slurm-delete-logfiles-older-than", 30
                    ),
                    efficiency_report=prof.get("slurm-efficiency-report", False),
                    efficiency_report_path=(
                        Path(
                            _expand_user_vars(
                                prof.get("slurm-efficiency-report-path", "")
                            )
                        )
                        if prof.get("slurm-efficiency-report-path")
                        else None
                    ),
                    efficiency_threshold=prof.get("slurm-efficiency-threshold", 0.8),
                ),
            )

        if not dry_run:
            self.verify_outputs(requested, data_location)
        logger.info("Snakemake API execution completed successfully.")
        return True
