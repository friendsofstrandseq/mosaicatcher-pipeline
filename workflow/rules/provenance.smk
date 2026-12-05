# Run provenance of output folders (docs/provenance.md).
#
# Each <data_location>/<sample>/config/provenance/ keeps:
#   invocations.jsonl  one line per Snakemake invocation (append only)
#   manifest.json      current state (run_id, last invocations, key outputs)
#   config/<sha12>.yaml, envs/<hash>.txt   effective config, conda packages
#
# Written by the onstart/onsuccess/onerror handlers of the main process (no extra
# job), and on "Nothing to be done" (no handler runs then: a log handler catches
# the message). Dry-runs, --lint and remote jobs write nothing. A provenance
# error never stops the run: it is logged as a warning.
#
# config["provenance"]: True (default) or False to disable.
import json
import logging
import time
import traceback

from scripts.utils import provenance as _prov

_PROV = {
    "invocation_id": _prov.new_id(),
    "start": _prov.now_iso(),
    "t0": time.monotonic(),
    # Read now: the SLURM executor removes SLURM_* variables when it starts.
    "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
    "base": None,  # invocation fields shared by all samples, set at onstart
    "done": False,
}

# Config keys deciding which cells are analysed (EVAs keys: #135).
CELL_SELECTION_KEYS = [
    "ashleys_pipeline",
    "ashleys_threshold",
    "bypass_ashleys",
    "hand_selection",
    "use_light_data",
    "keep_ashleys_predictions",
    "use_strandscape_labels",
    "strandscape_labels_path",
    "cell_selection",
]


def _prov_enabled():
    return (
        workflow.is_main_process
        and config.get("provenance", True) is not False
        and config.get("list_commands") is not True
    )


def _prov_sample_dirs():
    return [os.path.join(config["data_location"], s) for s in samples]


def _prov_warn(where):
    logger.warning(
        "provenance: {} failed (the run is not affected):\n{}".format(
            where, traceback.format_exc(limit=3)
        )
    )


def _prov_versions():
    import platform
    from importlib import metadata
    from snakemake import __version__ as smk_version

    plugins = {}
    for dist in metadata.distributions():
        name = (dist.metadata.get("Name") or "").lower()
        if name.startswith("snakemake-") and name != "snakemake":
            plugins[name] = dist.version
    return {
        "snakemake": smk_version,
        "python": platform.python_version(),
        "plugins": dict(sorted(plugins.items())),
    }


def _prov_settings():
    """Effective execution settings, as Snakemake resolved them (CLI, profile
    or Python API: the watcher passes no command line)."""
    s = {}
    cs = workflow.config_settings
    s["configfiles"] = [os.path.abspath(str(p)) for p in (cs.configfiles or [])]
    s["config_overrides"] = _prov.jsonable(dict(cs.config or {}))
    ds = workflow.deployment_settings
    if ds is not None:
        s["software_deployment"] = sorted(m.name.lower() for m in ds.deployment_method)
        s["conda_prefix"] = str(ds.conda_prefix) if ds.conda_prefix else None
        s["conda_frontend"] = ds.conda_frontend
        s["apptainer_prefix"] = (
            str(ds.apptainer_prefix) if ds.apptainer_prefix else None
        )
        s["apptainer_args"] = ds.apptainer_args
    dag = workflow.dag_settings
    if dag is not None:
        s["targets"] = sorted(str(t) for t in dag.targets)
        s["forcerun"] = sorted(str(t) for t in dag.forcerun)
        s["forceall"] = dag.forceall
        s["until"] = sorted(str(t) for t in dag.until)
        s["rerun_triggers"] = sorted(t.name.lower() for t in dag.rerun_triggers)
    es = workflow.execution_settings
    if es is not None:
        s["keep_going"] = es.keep_going
        s["retries"] = es.retries
        s["latency_wait"] = es.latency_wait
    rs = workflow.resource_settings
    s["cores"] = rs.cores
    s["jobs"] = rs.nodes
    s["default_resources"] = (
        _prov.jsonable(getattr(rs.default_resources, "args", None))
        if rs.default_resources is not None
        else None
    )
    try:
        s["executor"] = workflow.executor_plugin.name
    except AttributeError:
        s["executor"] = None
    return s


def _prov_launcher():
    """Command line, profile and launcher. The watcher calls the Python API:
    sys.argv is then the watcher's, and it exports MOSAICATCHER_LAUNCHER and
    MOSAICATCHER_PROFILE."""
    argv = list(sys.argv)
    profile = os.environ.get("MOSAICATCHER_PROFILE")
    for i, a in enumerate(argv):
        if a in ("--profile", "--workflow-profile") and i + 1 < len(argv):
            profile = argv[i + 1]
        elif a.startswith("--profile="):
            profile = a.split("=", 1)[1]
    return {
        "type": os.environ.get("MOSAICATCHER_LAUNCHER", "snakemake-cli"),
        "argv": argv,
        "cwd": os.getcwd(),
        "profile": profile or os.environ.get("SNAKEMAKE_PROFILE"),
    }


def _prov_conda_envs(sample_dir):
    """Conda envs of this invocation (Snakemake's own env objects). Host envs:
    package list read from conda-meta once into envs/<hash>.txt. Envs inside the
    image are listed by the save_conda_versions rules (config/conda_export/)."""
    envs = []
    seen = set()
    for env in getattr(workflow.dag, "conda_envs", {}).values():
        try:
            if (env.hash, str(env.address)) in seen:
                continue
            seen.add((env.hash, str(env.address)))
            in_image = env.is_containerized
            entry = {
                "file": (
                    os.path.relpath(str(env.file), workflow.basedir)
                    if not str(env.file).startswith("http")
                    else str(env.file)
                ),
                "hash": env.hash,
                "content_hash": env.content_hash,
                "address": str(env.address),
                "in_container": bool(in_image),
                "container": (
                    str(env._container_img.url)
                    if getattr(env, "_container_img", None)
                    else None
                ),
            }
            if not in_image:
                pkgs = _prov.conda_packages(str(env.address))
                if pkgs is not None:
                    entry["packages_file"] = _prov.archive_env_packages(
                        sample_dir, env.hash, pkgs
                    )
                    entry["packages"] = len(pkgs)
            else:
                # `conda env export` run inside the image by save_conda_versions_*
                export = os.path.join(
                    "config", "conda_export", os.path.basename(str(env.file))
                )
                if os.path.exists(os.path.join(sample_dir, export)):
                    entry["packages_file"] = export
            envs.append(entry)
        except Exception:
            continue
    return sorted(envs, key=lambda e: e["file"])


def _prov_base():
    """Fields shared by every sample folder of this invocation (computed once)."""
    t = time.monotonic()
    repo = os.path.dirname(workflow.basedir)
    ds = workflow.deployment_settings
    methods = {m.name for m in ds.deployment_method} if ds is not None else set()
    image = None
    if "APPTAINER" in methods:
        image = _prov.container_info(
            docker_container, ds.apptainer_prefix or ".snakemake/singularity"
        )
    assembly = config["reference"]
    meta = config["references_data"].get(assembly, {})
    cfg_sha = _prov.config_sha256(config)
    base = {
        "schema_version": _prov.SCHEMA_VERSION,
        "invocation_id": _PROV["invocation_id"],
        "start": _PROV["start"],
        "data_location": os.path.abspath(config["data_location"]),
        "samples": list(samples),
        "agent": _prov.environment(),
        "slurm_job_id": _PROV["slurm_job_id"],
        "pipeline": {
            "name": "mosaicatcher-pipeline",
            "version": str(__version__),
            "path": repo,
            **_prov.git_info(repo),
        },
        "engine": _prov_versions(),
        "launcher": _prov_launcher(),
        "settings": _prov_settings(),
        "config_sha256": cfg_sha,
        "container": image,
        "reference": _prov.reference_info(
            assembly, get_reference_fasta(), meta.get("R_reference")
        ),
        "cell_selection": {
            k: _prov.jsonable(config[k]) for k in CELL_SELECTION_KEYS if k in config
        },
    }
    base["cost_s"] = {"collect": round(time.monotonic() - t, 3)}
    return base


def _prov_record_for(sample_dir, base):
    """Invocation record of one sample folder (run_id, config archive, diff)."""
    rec = dict(base)
    rec["run_id"] = _prov.read_run_id(sample_dir) or _prov.new_id()
    rec["sample"] = os.path.basename(sample_dir)
    rec["config_file"] = _prov.archive_config(sample_dir, config, base["config_sha256"])
    last, _ = _prov.last_invocations(sample_dir)
    rec["previous_invocation_id"] = last.get("invocation_id") if last else None
    if last and last.get("config_sha256") != base["config_sha256"]:
        old = _prov.load_archived_config(sample_dir, last.get("config_file"))
        rec["config_changes"] = (
            _prov.config_changes(old, _prov.jsonable(config))
            if old is not None
            else "previous config not archived"
        )
    else:
        rec["config_changes"] = {}
    rec["conda_envs"] = _prov_conda_envs(sample_dir)
    rec["version_stamp"] = _prov_version_stamp(sample_dir)
    _prov_refresh_config_snapshots(sample_dir, rec)
    return rec


def _prov_refresh_config_snapshots(sample_dir, rec):
    """config/config.yaml and the config section of run_summary.txt show the
    config of the last invocation (#143). Called at onstart, at the end of the
    run (files created by this run get their header) and on "Nothing to be
    done" (a config change that reruns no job)."""
    try:
        _prov.refresh_config_snapshots(
            sample_dir,
            config,
            configfile_location,
            rec["config_sha256"],
            rec["config_file"],
        )
    except Exception:
        _prov_warn("refresh of the saved config in {}".format(sample_dir))


def _prov_version_stamp(sample_dir):
    """Content of config/pipeline_version (version_stamp.smk, #155)."""
    try:
        with open(version_stamp_path(os.path.basename(sample_dir))) as f:
            return _prov.jsonable(yaml.safe_load(f))
    except Exception:
        return None


def provenance_onstart():
    """Called by onstart (real runs only)."""
    if not _prov_enabled():
        return
    try:
        t = time.monotonic()
        base = _prov_base()
        _PROV["base"] = base
        for d in _prov_sample_dirs():
            os.makedirs(_prov.provenance_dir(d), exist_ok=True)
            _prov.recover_interrupted(d, base["invocation_id"])
            rec = _prov_record_for(d, base)
            rec["status"] = "running"
            rec["jobs_start"] = _prov.now_iso()
            _prov.write_running(d, rec)
        base["cost_s"]["onstart"] = round(time.monotonic() - t, 3)
    except Exception:
        _prov_warn("onstart")


def _prov_jobs():
    """Jobs of this invocation per rule, from the in-memory DAG and scheduler."""
    dag = workflow.dag
    sched = getattr(workflow, "scheduler", None)
    failed = set()
    for j in getattr(sched, "failed", set()) or set():
        failed.update(getattr(j, "jobs", [j]))
    jobs = set(dag.needrun_jobs(exclude_finished=False)) | set(
        getattr(dag, "_finished", set())
    )
    per_rule = {}
    for job in jobs:
        r = per_rule.setdefault(
            job.rule.name, {"planned": 0, "finished": 0, "failed": 0, "retries": 0}
        )
        r["planned"] += 1
        if dag.finished(job):
            r["finished"] += 1
        if job in failed:
            r["failed"] += 1
        r["retries"] += max(0, getattr(job, "attempt", 1) - 1)
    total = {
        k: sum(r[k] for r in per_rule.values())
        for k in ("planned", "finished", "failed", "retries")
    }
    return dict(total, per_rule=dict(sorted(per_rule.items())))


def _prov_end_status():
    sched = getattr(workflow, "scheduler", None)
    if sched is None:
        return "error"
    if getattr(sched, "_user_kill", None):
        # SIGTERM (scancel, timeout): jobs failing after it are a consequence.
        return "interrupted"
    if getattr(sched, "failed", None) or getattr(sched, "_executor_error", None):
        return "error"
    # No failed job: stopped by Ctrl-C or similar.
    return "interrupted"


def _prov_slurm_run_id():
    executor = getattr(getattr(workflow, "scheduler", None), "_executor", None)
    return getattr(executor, "run_uuid", None)


def _prov_end_sample(d, base, status, jobs, slurm_usage, t, t_sacct):
    """Final record of one sample folder: invocations.jsonl line, manifest."""
    os.makedirs(_prov.provenance_dir(d), exist_ok=True)
    try:
        with open(
            os.path.join(
                _prov.provenance_dir(d),
                _prov.RUNNING_DIR,
                base["invocation_id"] + ".json",
            )
        ) as f:
            rec = json.load(f)
    except (OSError, ValueError):
        _prov.recover_interrupted(d, base["invocation_id"])
        rec = _prov_record_for(d, base)
    rec["status"] = status
    if "missing_outputs" in base:
        rec["missing_outputs"] = base["missing_outputs"]
    rec["end"] = _prov.now_iso()
    # conda_export/ files of a first run exist only now
    rec["conda_envs"] = _prov_conda_envs(d)
    rec["duration_s"] = round(time.monotonic() - _PROV["t0"], 1)
    rec["jobs"] = jobs
    rec["slurm"] = slurm_usage
    rec["slurm_efficiency_report"] = base.get("slurm_efficiency_report")
    rec["cost_s"] = dict(base["cost_s"])
    rec["cost_s"]["sacct"] = round(t_sacct, 3)
    rec["cost_s"]["end"] = round(time.monotonic() - t, 3)
    _prov.append_line(os.path.join(_prov.provenance_dir(d), _prov.INVOCATIONS), rec)
    _prov.clear_running(d, base["invocation_id"])
    _prov_refresh_config_snapshots(d, rec)
    _prov_write_manifest(d, rec)


def provenance_end(status):
    """Called by onsuccess/onerror, and on "Nothing to be done"."""
    if not _prov_enabled() or _PROV["done"]:
        return
    _PROV["done"] = True
    try:
        base = _PROV["base"] or _prov_base()
        t = time.monotonic()
        if status == "error":
            status = _prov_end_status()
        elif status == "success":
            missing = missing_final_outputs()
            if missing:
                status = "incomplete"
                base["missing_outputs"] = missing
        jobs = _prov_jobs() if status != "nothing_to_be_done" else None
        slurm_usage = None
        slurm_run_id = _prov_slurm_run_id()
        if jobs and slurm_run_id:
            slurm_usage = _prov.sacct_by_rule(slurm_run_id)
        if workflow.executor_plugin is not None and slurm_run_id:
            es = getattr(workflow, "executor_settings", None)
            if getattr(es, "efficiency_report", False):
                # The plugin writes efficiency_report_<run id>.csv in this directory.
                base["slurm_efficiency_report"] = os.path.join(
                    str(getattr(es, "efficiency_report_path", None) or "."),
                    "efficiency_report_{}.csv".format(slurm_run_id),
                )
        t_sacct = time.monotonic() - t
        for d in _prov_sample_dirs():
            try:
                _prov_end_sample(d, base, status, jobs, slurm_usage, t, t_sacct)
            except Exception:
                _prov_warn("end of run ({}) in {}".format(status, d))
        logger.info(
            "Provenance: {} ({}) recorded in {} folder(s), {:.2f} s".format(
                base["invocation_id"],
                status,
                len(samples),
                time.monotonic()
                - t
                + base["cost_s"].get("onstart", base["cost_s"]["collect"]),
            )
        )
    except Exception:
        _prov_warn("end of run ({})".format(status))


def _prov_summary(rec):
    if not rec:
        return None
    return {
        k: rec.get(k)
        for k in (
            "invocation_id",
            "status",
            "start",
            "end",
            "config_sha256",
            "config_file",
        )
    } | {
        "pipeline_version": (rec.get("pipeline") or {}).get("version"),
        "commit": (rec.get("pipeline") or {}).get("commit"),
    }


def _prov_write_manifest(sample_dir, rec):
    last, last_ok = _prov.last_invocations(sample_dir)
    image = rec.get("container") or {}
    manifest = {
        "schema_version": _prov.SCHEMA_VERSION,
        "run_id": rec["run_id"],
        "sample": rec["sample"],
        "data_location": rec["data_location"],
        "updated": _prov.now_iso(),
        "pipeline_version": rec.get("version_stamp"),
        "pipeline_version_file": "config/pipeline_version",
        "last_invocation": _prov_summary(last),
        "last_successful_invocation": _prov_summary(last_ok),
        "software": {
            "pipeline": {
                k: (rec.get("pipeline") or {}).get(k)
                for k in ("version", "commit", "tag", "dirty", "remote")
            },
            "snakemake": (rec.get("engine") or {}).get("snakemake"),
            "container": (
                {k: image.get(k) for k in ("uri", "digest", "revision")}
                if image
                else None
            ),
            "conda_envs": [
                {k: e.get(k) for k in ("file", "hash", "in_container", "packages_file")}
                for e in rec.get("conda_envs") or []
            ],
        },
        "reference": rec.get("reference"),
        "cell_selection": rec.get("cell_selection"),
        "effective_config": rec.get("config_file"),
        "invocations_file": os.path.join(_prov.PROVENANCE_DIR, _prov.INVOCATIONS),
        "outputs": _prov.list_outputs(sample_dir),
    }
    _prov.write_atomic(
        os.path.join(_prov.provenance_dir(sample_dir), _prov.MANIFEST),
        json.dumps(manifest, indent=1, default=_prov._json_default) + "\n",
    )


class _ProvNothingToBeDone(logging.Handler):
    """No handler runs when there is nothing to do: record it from the log."""

    def emit(self, record):
        try:
            if (
                record.getMessage().startswith("Nothing to be done")
                and not workflow.dryrun
                and not getattr(workflow, "touch", False)
            ):
                provenance_end("nothing_to_be_done")
        except Exception:
            pass


if _prov_enabled():
    # Snakemake's LoggerManager removes every handler at setup and cleanup, so
    # repeated API calls (watcher) never accumulate this handler.
    logger.addHandler(_ProvNothingToBeDone(level=logging.INFO))
