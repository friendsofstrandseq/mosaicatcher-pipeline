# Preflight check, printed at the start of every run and dry-run (main process
# only): reference files, container image, conda environments, BSgenome package
# and disk space. It lists what the run would download or build before the first
# useful job, with an estimate of the time it takes.
#
# config["preflight"]:
#   "warn"   (default) print the report, never stop
#   "strict" stop if anything has to be downloaded/built or will fail
#   "off"    skip the check
from snakemake.exceptions import WorkflowError
from scripts.utils import preflight as _pf


def _host_conda_envs():
    """{conda env file: {rule names}} for rules of this run that bypass the container."""
    envs = {}
    for r in workflow.rules:
        if r.container_img or not r.conda_env:
            continue
        env = str(r.conda_env)
        if not os.path.isabs(env):
            env = os.path.normpath(os.path.join(os.path.dirname(r.snakefile), env))
        envs.setdefault(env, set()).add(r.name)
    return envs


def _preflight_items():
    methods = {m.name for m in workflow.deployment_settings.deployment_method}
    use_apptainer = "APPTAINER" in methods
    use_conda = "CONDA" in methods
    repo_root = os.path.dirname(workflow.basedir)

    items = [_pf.check_submodules(repo_root)]
    items += _pf.check_reference(
        get_reference_fasta(), needs_bwa=config.get("ashleys_pipeline") is True
    )

    meta = get_genome_metadata()
    bsgenome = None if meta.get("custom_bsgenome_tarball") else meta.get("R_reference")
    env_files = [
        os.path.join(
            workflow.basedir,
            "envs",
            "scNOVA" if e.startswith("scNOVA") else "",
            f"{e}.yaml",
        )
        for e in conda_envs
    ]

    if use_apptainer:
        # Conda envs and the BSgenome package are baked into the image.
        item, image = _pf.check_container(
            docker_container, workflow.deployment_settings.apptainer_prefix
        )
        items.append(item)
        if bsgenome and image:
            bs = _pf.check_bsgenome_image(bsgenome, image)
            if bs:
                items.append(bs)
        # Rules with `container: None` run on the host, in a conda env of
        # conda-prefix (shared and pre-built at EMBL).
        host_envs = _host_conda_envs()
        if host_envs and use_conda:
            env_items = _pf.check_conda_envs(
                sorted(host_envs), workflow.deployment_settings.conda_prefix
            )
            for i in env_items:
                i.name = "Host envs"
                i.detail += " (rules outside the container: {})".format(
                    ", ".join(sorted(set().union(*host_envs.values())))
                )
            items += env_items
    elif use_conda:
        items.append(
            _pf.Item(
                "Profile",
                "warn",
                "conda without container: for pipeline development only",
                hints=[
                    "users: --profile workflow/snakemake_profiles/mosaicatcher-pipeline/v9/HPC/slurm_EMBL_apptainer"
                ],
            )
        )
        prefix = workflow.deployment_settings.conda_prefix
        items += _pf.check_conda_envs(env_files, prefix)
        if bsgenome:
            items.append(
                _pf.check_bsgenome_conda(
                    bsgenome,
                    os.path.join(workflow.basedir, "envs", "rtools.yaml"),
                    prefix,
                )
            )

    disk = _pf.check_disk(config["data_location"])
    if disk:
        items.append(disk)
    return items


_preflight_mode = str(config.get("preflight", "warn")).lower()

_items = None
if (
    workflow.is_main_process
    and _preflight_mode != "off"
    and config.get("list_commands") is not True
):
    try:
        _items = _preflight_items()
        _report = _pf.format_report(_items, __version__)
    except Exception as _e:
        # A bug in the check itself must not block a run in warn mode.
        if _preflight_mode == "strict":
            raise WorkflowError(
                f"preflight: strict: the check itself failed "
                f"({type(_e).__name__}: {_e}). Set preflight: warn to run "
                "without it, and report the error."
            ) from _e
        logger.warning(
            f"preflight: the check itself failed ({type(_e).__name__}: {_e}); "
            "skipping it, the run continues."
        )
        _items = None

if _items is not None:
    _blocking = [
        i for i in _items if i.status == "fail" or (i.status == "todo" and i.cost)
    ]
    if any(i.status in ("fail", "warn", "todo") for i in _items):
        logger.warning(_report)
    else:
        logger.info(_report)
    if _preflight_mode == "strict" and _blocking:
        raise WorkflowError(
            "preflight: strict: the run would download/build or fail on: "
            + ", ".join(i.name for i in _blocking)
            + ". Fix the items above or set preflight: warn."
        )
