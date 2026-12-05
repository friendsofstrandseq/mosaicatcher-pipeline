"""Run provenance of output folders: helpers without Snakemake dependencies.

Used by workflow/rules/provenance.smk, from the onstart/onsuccess/onerror
handlers of the main Snakemake process. Everything here is a file lookup, a
small read, or one short subprocess (git, `apptainer inspect`, one grouped
`sacct`). Large files (BAM, FASTQ, images) are never hashed.

Layout, per sample folder (<data_location>/<sample>/config/provenance/):

    invocations.jsonl      one JSON line per Snakemake invocation (append only)
    manifest.json          current state: run_id, last invocations, key outputs
    config/<sha12>.yaml    effective config, content-addressed (one per distinct config)
    envs/<hash>.txt        packages of a conda env (from conda-meta, read once)
    .running/<id>.json     invocation in progress; turned into an "interrupted"
                           line by the next invocation if the process was killed

The format is plain JSON (schema_version below). docs/provenance.md maps every
field to the Workflow Run RO-Crate profiles (https://w3id.org/ro/wfrun).
"""

import datetime
import getpass
import glob
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import uuid

import yaml

SCHEMA_VERSION = "0.1.0"
# SLURM job states after which no process of the job is left.
SLURM_ENDED_STATES = (
    "BOOT_FAIL",
    "CANCELLED",
    "COMPLETED",
    "DEADLINE",
    "FAILED",
    "NODE_FAIL",
    "OUT_OF_MEMORY",
    "PREEMPTED",
    "TIMEOUT",
)
PROVENANCE_DIR = os.path.join("config", "provenance")
INVOCATIONS = "invocations.jsonl"
MANIFEST = "manifest.json"
RUNNING_DIR = ".running"

# Small final tables get a sha256; anything above this size, and every BAM,
# FASTQ, PDF or image, only gets size and mtime.
SHA256_MAX_BYTES = 20 * 1024 * 1024

# Key outputs of a sample folder: (role, glob relative to the sample folder,
# checksum). Globs stay within known directories (no recursive walk).
OUTPUTS = [
    ("final_marker", "plots/final_results/*.txt", True),
    ("sv_calls", "mosaiclassifier/sv_calls/*.tsv", True),
    ("sv_calls_complex", "mosaiclassifier/complex/*.tsv", True),
    ("sv_calls_merged", "mosaiclassifier/postprocessing/merge/*.tsv", True),
    ("sv_stats", "stats/*.tsv", True),
    ("sv_stats_report", "stats/stats-merged.html", True),
    ("cell_labels", "cell_selection/labels*.tsv", True),
    ("cell_labels_used", "config/labels.tsv", True),
    ("counts", "counts/*.txt.gz", False),
    ("counts_info", "counts/*.info_raw", True),
    ("counts_info_selected", "counts/*.info", True),
    ("segmentation", "segmentation/Selection_jointseg.txt", True),
    ("strand_states", "strandphaser/StrandPhaseR_final_output.txt", True),
    ("ploidy", "ploidy/ploidy_summary.txt", True),
    ("run_summary", "config/run_summary.txt", True),
    ("saved_config", "config/config.yaml", True),
    ("pipeline_version_stamp", "config/pipeline_version", True),
    ("conda_export", "config/conda_export/*.yaml", True),
    ("qc_plot", "plots/counts/CountComplete.*.pdf", False),
    ("ploidy_plot", "plots/ploidy/*.pdf", False),
    ("multiqc_report", "multiqc/multiqc_report/multiqc_report.html", False),
]
# Directories with many files: one entry with file count and total size.
OUTPUT_DIRS = [
    ("bam", "bam", ".bam"),
    ("selected_bam", "selected", ".bam"),
    ("sv_call_plots", "plots/sv_calls", ".pdf"),
    ("sv_clustering_plots", "plots/sv_clustering", ".pdf"),
]


# ---------------------------------------------------------------- utilities


def now_iso():
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


def new_id():
    return str(uuid.uuid4())


def jsonable(obj):
    """Config/settings values to plain JSON types (Paths, sets, enums...)."""
    return json.loads(json.dumps(obj, default=_json_default, sort_keys=True))


def _json_default(o):
    if isinstance(o, (set, frozenset)):
        return sorted(str(x) for x in o)
    if hasattr(o, "items"):
        return dict(o.items())
    if hasattr(o, "name") and o.__class__.__module__.startswith("snakemake"):
        return o.name  # enums
    return str(o)


def config_sha256(config):
    return hashlib.sha256(
        json.dumps(jsonable(config), sort_keys=True).encode()
    ).hexdigest()


def file_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def file_md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_atomic(path, text):
    tmp = "{}.tmp.{}".format(path, os.getpid())
    with open(tmp, "w") as f:
        f.write(text)
    os.replace(tmp, path)


def append_line(path, record):
    """One write() per line: concurrent appends never interleave inside a line."""
    line = json.dumps(record, separators=(",", ":"), default=_json_default) + "\n"
    with open(path, "a") as f:
        f.write(line)


def run(cmd, timeout=10, cwd=None, strip=True):
    """stdout of a short command, or None (never raises)."""
    try:
        out = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout,
            cwd=cwd,
            env=dict(os.environ, LC_ALL="C"),
        )
    except (OSError, subprocess.SubprocessError):
        return None
    if out.returncode != 0:
        return None
    return out.stdout.strip() if strip else out.stdout


def flatten(d, prefix=""):
    out = {}
    if isinstance(d, dict):
        for k, v in d.items():
            out.update(flatten(v, "{}{}.".format(prefix, k) if prefix or k else ""))
            if not isinstance(v, dict):
                out["{}{}".format(prefix, k)] = v
    return out


def config_changes(old, new, limit=50):
    """{key: [old, new]} for leaf keys that differ (dotted paths)."""
    fo, fn = flatten(old or {}), flatten(new or {})
    changed = {}
    for k in sorted(set(fo) | set(fn)):
        if fo.get(k, "<absent>") != fn.get(k, "<absent>"):
            changed[k] = [fo.get(k, "<absent>"), fn.get(k, "<absent>")]
            if len(changed) >= limit:
                changed["..."] = "truncated at {} keys".format(limit)
                break
    return changed


# --------------------------------------------------------------- collectors


def environment():
    return {"user": getpass.getuser(), "host": socket.getfqdn(), "pid": os.getpid()}


# Tracked paths that are not part of the pipeline (editor and assistant
# settings): modified, they are listed but do not make the checkout dirty.
DIRTY_IGNORED_PREFIXES = (".claude/", ".vscode/", ".idea/")


def affects_pipeline(path):
    """False for a modified tracked path outside the pipeline. `git status
    --porcelain` gives renames as "old -> new": both sides must be outside."""
    return any(
        not p.strip('"').startswith(DIRTY_IGNORED_PREFIXES) for p in path.split(" -> ")
    )


# scp-like "[user[:password]@]host:path": the userinfo ends at the "@" that is
# followed by "host:".
SCP_USERINFO = re.compile(r"^(\[?)[^/]*@(?=(?:\[[^\]/]*\]|[^/@:\[\]]+)(?::\d+\])?:)")


def strip_userinfo(url):
    """Git remote URL without user, password or token, for scheme://,
    helper::scheme:// and scp-like forms. Local paths are unchanged. None if
    the credentials cannot be told apart from the rest."""
    if not url:
        return url
    if "://" not in url:
        return SCP_USERINFO.sub(r"\1", url)
    scheme, rest = url.split("://", 1)
    authority, slash, path = rest.partition("/")
    authority = authority.rsplit("@", 1)[-1]
    # A "/" left unencoded in a password cuts the authority at "user:pass".
    port = re.search(r":([^:\]]*)$", authority)
    if port and not port.group(1).isdigit() and "@" in path:
        return None
    return scheme + "://" + authority + slash + path


def git_info(repo_dir):
    """Version-control state of the pipeline code (no write in the repo).

    --no-optional-locks: `git status` must not refresh .git/index.
    safe.directory: the checkout may belong to another user (shared install).
    """
    base = [
        "git",
        "--no-optional-locks",
        "-c",
        "safe.directory=*",
        "-C",
        repo_dir,
    ]
    commit = run(base + ["rev-parse", "HEAD"])
    if commit is None:
        return {"commit": None, "describe": None, "dirty": None, "tag": None}
    describe = run(base + ["describe", "--tags", "--long", "--always"])
    tag = None
    if describe:
        m = re.match(r"^(.*)-(\d+)-g[0-9a-f]+$", describe)
        if m and m.group(2) == "0":
            tag = m.group(1)
    # Tracked files only; submodules (workflow/data, .tests) are data, not code.
    status = run(
        base
        + ["status", "--porcelain", "--untracked-files=no", "--ignore-submodules=all"],
        strip=False,
    )
    modified = (
        [l[3:] for l in status.splitlines() if l.strip()]
        if status is not None
        else None
    )
    ignored = [f for f in modified or [] if not affects_pipeline(f)]
    dirty = len(ignored) < len(modified) if modified is not None else None
    return {
        "commit": commit,
        "describe": describe,
        "dirty": dirty,
        "modified_files": modified,
        "dirty_ignored_files": ignored if modified is not None else None,
        "tag": tag,
        "branch": run(base + ["rev-parse", "--abbrev-ref", "HEAD"]),
        "remote": strip_userinfo(run(base + ["config", "--get", "remote.origin.url"])),
    }


def apptainer_image_path(url, prefix):
    """Path of the image Snakemake pulls: <apptainer-prefix>/<md5 of the URL>.simg
    (same rule as snakemake.deployment.singularity and the preflight check)."""
    return os.path.join(prefix, hashlib.md5(url.encode()).hexdigest() + ".simg")


def container_info(url, prefix):
    """URI, cached path and OCI labels of the pipeline image.

    `apptainer inspect --json` reads the SIF descriptors only (~0.1 s, no
    container started). The labels give the registry digest
    (org.opencontainers.image.base.digest, recorded by apptainer at pull time),
    the git revision the image was built from and Snakemake's env hash.
    """
    info = {"uri": url, "image_path": None, "cached": False}
    if not url or not prefix:
        return info
    path = apptainer_image_path(url, str(prefix))
    info["image_path"] = path
    if not os.path.exists(path):
        return info
    info["cached"] = True
    st = os.stat(path)
    info["size"] = st.st_size
    info["mtime"] = datetime.datetime.fromtimestamp(st.st_mtime).isoformat(
        timespec="seconds"
    )
    exe = shutil.which("apptainer") or shutil.which("singularity")
    out = run([exe, "inspect", "--json", path], timeout=20) if exe else None
    labels = {}
    if out:
        try:
            labels = json.loads(out)["data"]["attributes"]["labels"] or {}
        except (ValueError, KeyError, TypeError):
            labels = {}
    keep = {
        "org.opencontainers.image.base.digest": "digest",
        "org.opencontainers.image.revision": "revision",
        "org.opencontainers.image.version": "version",
        "org.opencontainers.image.created": "created",
        "org.opencontainers.image.source": "source",
        "io.github.snakemake.conda_env_hash": "conda_env_hash",
        "assembly": "assembly",
        "bsgenome": "bsgenome",
    }
    for label, key in keep.items():
        if label in labels:
            info[key] = labels[label]
    return info


def conda_packages(env_dir):
    """Package list of a conda env from conda-meta/*.json file names
    (name-version-build), without starting conda. None if not readable."""
    meta = os.path.join(env_dir, "conda-meta")
    try:
        names = sorted(f[:-5] for f in os.listdir(meta) if f.endswith(".json"))
    except OSError:
        return None
    return names


def reference_info(assembly, fasta, bsgenome=None):
    fai = "{}.fai".format(fasta)
    info = {"assembly": assembly, "fasta": os.path.abspath(fasta), "bsgenome": bsgenome}
    if os.path.isfile(fai):
        st = os.stat(fai)
        info["fai"] = {
            "path": os.path.abspath(fai),
            "md5": file_md5(fai),
            "size": st.st_size,
        }
    else:
        info["fai"] = None
    return info


def sacct_by_rule(slurm_run_id, timeout=30):
    """Resources of the SLURM jobs of this invocation, aggregated per rule.

    One grouped sacct query on the job name the SLURM executor gives to every
    job of a run (its run UUID), never one query per job.
    """
    if not slurm_run_id or not shutil.which("sacct"):
        return None
    out = run(
        [
            "sacct",
            "--name={}".format(slurm_run_id),
            "--parsable2",
            "--noheader",
            "--format=JobID,Comment,State,ElapsedRaw,TotalCPU,AllocCPUS,MaxRSS,ReqMem",
        ],
        timeout=timeout,
    )
    if out is None:
        return None
    jobs = {}
    for line in out.splitlines():
        f = line.split("|")
        if len(f) < 8:
            continue
        jobid, comment, state, elapsed, _, cpus, maxrss, _ = f[:8]
        main = jobid.split(".")[0]
        j = jobs.setdefault(
            main,
            {"rule": None, "state": None, "elapsed": 0, "cpus": 0, "maxrss_mb": 0.0},
        )
        if "." not in jobid:
            m = re.match(r"^rule_(.+?)(?:_wildcards_.*)?$", comment or "")
            j["rule"] = m.group(1) if m else (comment or "unknown")
            j["state"] = state.split()[0] if state else None
            j["elapsed"] = int(elapsed or 0)
            j["cpus"] = int(cpus or 0)
        j["maxrss_mb"] = max(j["maxrss_mb"], _mem_mb(maxrss))
    per_rule = {}
    for j in jobs.values():
        r = per_rule.setdefault(
            j["rule"] or "unknown",
            {
                "slurm_jobs": 0,
                "states": {},
                "elapsed_s": 0,
                "core_hours": 0.0,
                "max_rss_mb": 0.0,
            },
        )
        r["slurm_jobs"] += 1
        r["states"][j["state"]] = r["states"].get(j["state"], 0) + 1
        r["elapsed_s"] += j["elapsed"]
        r["core_hours"] += j["elapsed"] * j["cpus"] / 3600.0
        r["max_rss_mb"] = max(r["max_rss_mb"], j["maxrss_mb"])
    for r in per_rule.values():
        r["core_hours"] = round(r["core_hours"], 3)
        r["max_rss_mb"] = round(r["max_rss_mb"], 1)
    return {"slurm_run_id": slurm_run_id, "jobs": len(jobs), "per_rule": per_rule}


def _mem_mb(value):
    m = re.match(r"^(\d+(?:\.\d+)?)([KMGT]?)", value or "")
    if not m:
        return 0.0
    return (
        float(m.group(1))
        * {"": 1 / 1024**2, "K": 1 / 1024, "M": 1, "G": 1024, "T": 1024**2}[m.group(2)]
    )


# ------------------------------------------------------------ folder state


def provenance_dir(sample_dir):
    return os.path.join(sample_dir, PROVENANCE_DIR)


def read_run_id(sample_dir):
    """Stable id of the folder: from manifest.json, else the first line of
    invocations.jsonl. None for a folder without provenance yet."""
    pdir = provenance_dir(sample_dir)
    try:
        with open(os.path.join(pdir, MANIFEST)) as f:
            rid = json.load(f).get("run_id")
            if rid:
                return rid
    except (OSError, ValueError):
        pass
    try:
        with open(os.path.join(pdir, INVOCATIONS)) as f:
            first = f.readline()
            if first:
                return json.loads(first).get("run_id")
    except (OSError, ValueError):
        pass
    return None


def last_invocations(sample_dir):
    """(last invocation, last successful invocation) from invocations.jsonl.
    Reads the file backwards from its end: cost independent of its length."""
    path = os.path.join(provenance_dir(sample_dir), INVOCATIONS)
    last = last_ok = None
    try:
        with open(path, "rb") as f:
            f.seek(0, os.SEEK_END)
            size = f.tell()
            block = min(size, 2 * 1024 * 1024)
            f.seek(size - block)
            lines = f.read().decode(errors="replace").splitlines()
    except OSError:
        return None, None
    for line in reversed(lines):
        try:
            rec = json.loads(line)
        except ValueError:
            continue
        if last is None:
            last = rec
        if rec.get("status") == "success":
            last_ok = rec
            break
    return last, last_ok


def archive_config(sample_dir, config, sha):
    """config/provenance/config/<sha12>.yaml, written once per distinct config."""
    rel = os.path.join(PROVENANCE_DIR, "config", "{}.yaml".format(sha[:12]))
    path = os.path.join(sample_dir, rel)
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        write_atomic(path, yaml.safe_dump(jsonable(config), sort_keys=True))
    return rel


# Config snapshots written once by rules (save_config, config_run_summary):
# refreshed at each invocation so that they show the configuration of the last
# one (#143). Their only consumer, final_results, takes them as ancient().
SAVED_CONFIGS = [os.path.join("config", "config.yaml")]
RUN_SUMMARY = os.path.join("config", "run_summary.txt")
RUN_SUMMARY_CONFIG_TITLE = "==============YAML configuration used=============="


def _snapshot_header(sha, archived_rel):
    return (
        "# Effective configuration of the last Snakemake invocation on this folder,\n"
        "# refreshed at each invocation.\n"
        "# config_sha256: {}\n"
        "# Archived copy: {}\n"
        "# Every invocation: {} (config_file, config_changes)\n"
    ).format(sha, archived_rel, os.path.join(PROVENANCE_DIR, INVOCATIONS))


def _rewrite_if_changed(path, text):
    try:
        with open(path) as f:
            if f.read() == text:
                return False
    except OSError:
        return False
    write_atomic(path, text)
    return True


def refresh_config_snapshots(sample_dir, config, defaults_file, sha, archived_rel):
    """Rewrite config/config.yaml and the configuration section of
    config/run_summary.txt with this invocation's config.

    Same content as the rules that create them (dump_config.py: the default
    config file updated with the effective config; run_summary.py: the
    effective config), with a header pointing to config/provenance/. Only files
    that exist are refreshed (a missing one is created by its rule), and only
    when their content changes. Their only consumer (final_results) takes them
    as ancient(): rewriting them never triggers a rerun. Returns the refreshed
    paths.
    """
    header = _snapshot_header(sha, archived_rel)
    refreshed = []
    merged = None
    for rel in SAVED_CONFIGS:
        path = os.path.join(sample_dir, rel)
        if not os.path.exists(path):
            continue
        if merged is None:
            try:
                with open(defaults_file) as f:
                    merged = yaml.safe_load(f) or {}
            except (OSError, yaml.YAMLError):
                merged = {}
            merged.update(config)
        if _rewrite_if_changed(path, header + yaml.dump(merged)):
            refreshed.append(rel)
    path = os.path.join(sample_dir, RUN_SUMMARY)
    try:
        with open(path) as f:
            summary = f.read()
    except OSError:
        summary = ""
    pos = summary.find(RUN_SUMMARY_CONFIG_TITLE)
    if pos >= 0:
        text = (
            summary[: pos + len(RUN_SUMMARY_CONFIG_TITLE)]
            + "\n\n"
            + header
            + yaml.dump(config)
        )
        if _rewrite_if_changed(path, text):
            refreshed.append(RUN_SUMMARY)
    return refreshed


def load_archived_config(sample_dir, rel):
    try:
        with open(os.path.join(sample_dir, rel)) as f:
            return yaml.safe_load(f)
    except (OSError, yaml.YAMLError, TypeError):
        return None


def archive_env_packages(sample_dir, env_hash, packages):
    rel = os.path.join(PROVENANCE_DIR, "envs", "{}.txt".format(env_hash))
    path = os.path.join(sample_dir, rel)
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        write_atomic(path, "\n".join(packages) + "\n")
    return rel


def write_running(sample_dir, record):
    d = os.path.join(provenance_dir(sample_dir), RUNNING_DIR)
    os.makedirs(d, exist_ok=True)
    write_atomic(
        os.path.join(d, record["invocation_id"] + ".json"),
        json.dumps(record, default=_json_default),
    )


def clear_running(sample_dir, invocation_id):
    try:
        os.remove(
            os.path.join(
                provenance_dir(sample_dir), RUNNING_DIR, invocation_id + ".json"
            )
        )
    except OSError:
        pass


def recover_interrupted(sample_dir, current_id):
    """Invocations whose process died without onsuccess/onerror (SIGKILL, node
    failure, out of memory): their .running file becomes an 'interrupted' line.
    Only with proof that the process is gone (_is_dead), else the file stays."""
    d = os.path.join(provenance_dir(sample_dir), RUNNING_DIR)
    try:
        names = os.listdir(d)
    except OSError:
        return 0
    n = 0
    for name in names:
        if not name.endswith(".json") or name[:-5] == current_id:
            continue
        path = os.path.join(d, name)
        try:
            with open(path) as f:
                rec = json.load(f)
        except (OSError, ValueError):
            continue
        if not _is_dead(rec):
            continue
        rec["status"] = "interrupted"
        rec["end"] = None
        rec["recovered_by"] = current_id
        append_line(os.path.join(provenance_dir(sample_dir), INVOCATIONS), rec)
        os.remove(path)
        n += 1
    return n


def _is_dead(rec):
    """True only with positive evidence that the process of a .running record is
    gone: on this host its pid, on another host the end of its SLURM job."""
    agent = rec.get("agent") or {}
    host, pid = agent.get("host"), agent.get("pid")
    if not host or not pid:
        return False
    if host == socket.getfqdn():
        # Our own pid: an earlier invocation of this process (watcher).
        return pid == os.getpid() or not _alive(pid)
    return _slurm_job_ended(rec.get("slurm_job_id"), host)


def _slurm_job_ended(job_id, host):
    """True if sacct reports that the job, run on this one node, has ended."""
    if not job_id:
        return False
    out = run(
        ["sacct", "-j", str(job_id), "-X", "--noheader", "--parsable2"]
        + ["--format=State,NodeList"]
    )
    rows = [line.split("|") for line in (out or "").splitlines()]
    return bool(rows) and all(
        len(row) == 2
        # "CANCELLED by <uid>"
        and row[0].split(" ")[0] in SLURM_ENDED_STATES
        and row[1] in (host, host.split(".")[0])
        for row in rows
    )


def _alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def list_outputs(sample_dir):
    """Key outputs with role, relative path, size, mtime; sha256 of small tables."""
    files = []
    for role, pattern, checksum in OUTPUTS:
        for path in sorted(glob.glob(os.path.join(sample_dir, pattern))):
            try:
                st = os.stat(path)
            except OSError:
                continue
            entry = {
                "role": role,
                "path": os.path.relpath(path, sample_dir),
                "size": st.st_size,
                "mtime": datetime.datetime.fromtimestamp(st.st_mtime).isoformat(
                    timespec="seconds"
                ),
            }
            if checksum and st.st_size <= SHA256_MAX_BYTES:
                entry["sha256"] = file_sha256(path)
            files.append(entry)
    for role, rel, ext in OUTPUT_DIRS:
        d = os.path.join(sample_dir, rel)
        if not os.path.isdir(d):
            continue
        n = size = 0
        newest = 0.0
        for root, _, names in os.walk(d):
            for name in names:
                if name.endswith(ext):
                    try:
                        st = os.stat(os.path.join(root, name))
                    except OSError:
                        continue
                    n += 1
                    size += st.st_size
                    newest = max(newest, st.st_mtime)
        files.append(
            {
                "role": role,
                "path": rel + "/",
                "files": n,
                "size": size,
                "mtime": (
                    datetime.datetime.fromtimestamp(newest).isoformat(
                        timespec="seconds"
                    )
                    if newest
                    else None
                ),
            }
        )
    return files
