"""PipelineConfig dataclass for the sequencing run watcher (AVITI + Illumina).

Loads execution settings from a Snakemake v9 profile YAML so the profile
remains the single source of truth. Only watcher-specific settings and
pipeline config overrides live here.
"""

import os
from dataclasses import dataclass, field
from pathlib import Path
from datetime import datetime
import logging

import yaml

from runs import DEFAULT_MOUSE_PLATE_PATTERN, DEFAULT_MOUSE_REFERENCE, classify_run

logger = logging.getLogger(__name__)


def _expand_user_vars(value):
    """Expand $USER and ~ in string values."""
    if isinstance(value, str):
        return os.path.expandvars(os.path.expanduser(value))
    return value


def _current_year() -> int:
    return datetime.now().year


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
        from snakemake_executor_plugin_slurm import (
            ExecutorSettings as SlurmExecutorSettings,
        )

        # Load profile
        prof = _load_profile(self.profile_path)

        # --- Config ---
        # Start with profile's config section, layer our overrides, then per-run
        run_id = Path(data_location).name
        config = dict(prof.get("config", {}))
        config.update(self.config_overrides)
        config.update(run_overrides or {})
        config["data_location"] = data_location
        config.update(self.fetch_overrides(run_id))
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

        with SnakemakeApi(
            OutputSettings(verbose=False, show_failed_logs=True, dryrun=dry_run)
        ) as api:
            workflow_api = api.workflow(
                resource_settings=ResourceSettings(
                    nodes=prof.get("jobs", 150),
                    local_cores=prof.get("local-cores", 32),
                    default_resources=DefaultResources(default_resources_list),
                    overwrite_resources=overwrite_resources,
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
                    max_jobs_per_second=prof.get("max-jobs-per-second", 10),
                ),
                remote_execution_settings=RemoteExecutionSettings(
                    max_status_checks_per_second=prof.get(
                        "max-status-checks-per-second", 10
                    ),
                ),
                executor_settings=SlurmExecutorSettings(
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

        logger.info("Snakemake API execution completed successfully.")
        return True
