"""Notification e-mail of the MosaiCatcher pipeline.

``build_subject`` and ``build_body`` are pure functions; ``make_log_useful``
reads the Snakemake log, writes the body next to it (processed_logs_for_mail/)
and returns its path. Sending stays with ``mail`` in workflow/rules/common.smk.

Subject:  [MosaiCatcher v2.5.1] SUCCESS - <run> - 2 samples - hg38
Body:     plain text, summary first, one line per sample; on error the failed
          rules with their log files and the tail of the first failing log;
          the configuration values that differ from the defaults at the end.
"""

import csv
import datetime
import os
import re
import socket

DOCS_URL = "https://friendsofstrandseq.github.io/mosaicatcher-docs/"
TAIL_LINES = 20
MAX_FAILED_SHOWN = 10
MAX_CONFIG_LINES = 60

# Not worth showing in the configuration block.
CONFIG_SKIP = {"version", "abs_path", "list_commands", "references_data"}

SNAKEMAKE_LOG_TIME = re.compile(r"(\d{4}-\d{2}-\d{2})T(\d{2})(\d{2})(\d{2})")


# ---------------------------------------------------------------- subject
def run_name(data_location):
    return os.path.basename(str(data_location).rstrip("/")) or str(data_location)


def build_subject(status, version, data_location, n_samples, reference):
    """[MosaiCatcher v2.5.1] SUCCESS - 2026-04-13-AAJ2CLFM5 - 2 samples - hg38"""
    plural = "sample" if n_samples == 1 else "samples"
    return "[MosaiCatcher v{}] {} - {} - {} {} - {}".format(
        version, status, run_name(data_location), n_samples, plural, reference
    )


def missing_outputs(targets):
    """Expected final outputs of the workflow that do not exist."""
    return [str(t) for t in targets if not os.path.exists(str(t))]


def incomplete_note(missing, data_location):
    """Explains why a run that Snakemake reported as successful is not (issue #172)."""
    base = str(data_location).rstrip("/") + "/"
    plates = sorted({p[len(base):].split("/")[0] for p in missing if p.startswith(base)})
    return (
        "Incomplete run: Snakemake reported success but {} expected output{} missing "
        "(plates: {}). Run the pipeline again to finish them.".format(
            len(missing), " is" if len(missing) == 1 else "s are", ", ".join(plates) or "unknown"
        )
    )


# ----------------------------------------------------------- log parsing
def _clean_log_path(value):
    return re.sub(r"\s*\(check log file\(s\) for error details\)\s*$", "", value).strip()


def parse_snakemake_log(text):
    """Extract the failed jobs and the host from a Snakemake log.

    Snakemake prints, for every failed job::

        Error in rule <rule>:
            message: ...
            jobid: 57
            log: path1, path2 (check log file(s) for error details)
            ...
    """
    failed = []
    host = None
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        m = re.match(r"^Error in rule (\S+):\s*$", line)
        if m:
            job = {"rule": m.group(1), "jobid": None, "message": None, "logs": []}
            i += 1
            while i < len(lines) and lines[i].startswith("    "):
                # top level keys have exactly 4 spaces; the shell command has more
                kv = re.match(r"^ {4}([\w-]+):\s*(.*)$", lines[i])
                if kv:
                    key, value = kv.groups()
                    if key == "jobid":
                        job["jobid"] = value
                    elif key == "message":
                        job["message"] = value
                    elif key == "log":
                        job["logs"] = [_clean_log_path(p) for p in re.split(r",\s+(?=/|\w)", _clean_log_path(value)) if p]
                i += 1
            failed.append(job)
            continue
        hm = re.match(r"^host:\s*(\S+)", line)
        if hm and host is None:
            host = hm.group(1)
        i += 1
    return {"failed": failed, "host": host}


def parse_start_time(log_path):
    """Start of the run, from the file name .snakemake/log/2026-04-13T101530.123456.snakemake.log"""
    m = SNAKEMAKE_LOG_TIME.search(os.path.basename(str(log_path)))
    if not m:
        return None
    date, hh, mm, ss = m.groups()
    try:
        return datetime.datetime.strptime(f"{date} {hh}:{mm}:{ss}", "%Y-%m-%d %H:%M:%S")
    except ValueError:
        return None


def format_duration(delta):
    seconds = int(delta.total_seconds())
    if seconds < 0:
        return "N/A"
    hours, rest = divmod(seconds, 3600)
    minutes, secs = divmod(rest, 60)
    if hours:
        return f"{hours}h {minutes:02d}m {secs:02d}s"
    if minutes:
        return f"{minutes}m {secs:02d}s"
    return f"{secs}s"


def tail_of_file(path, n=TAIL_LINES):
    """Last n non-empty lines of a file, or None if it cannot be read."""
    try:
        with open(path, "r", errors="replace") as f:
            lines = [l.rstrip() for l in f if l.strip()]
    except OSError:
        return None
    return lines[-n:]


def count_cells(data_location, sample):
    """(selected, total) from <sample>/cell_selection/labels.tsv, or None."""
    labels = os.path.join(str(data_location), sample, "cell_selection", "labels.tsv")
    try:
        with open(labels, newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
    except OSError:
        return None
    if not rows or "prediction" not in rows[0]:
        return None
    selected = sum(1 for r in rows if str(r["prediction"]).strip() in ("1", "1.0"))
    return selected, len(rows)


def cell_counts(data_location, samples, selected_by_sample, cells_by_sample):
    """{sample: {"selected", "total"}} shown by the notification e-mail.

    ``cell_selection/labels.tsv`` wins: the cell QC writes it after the workflow
    has been parsed. Without it, fall back to the parse-time lists, where a
    paired-end cell appears once per FASTQ file.
    """
    info = {}
    for sample in samples:
        selected, total = count_cells(data_location, sample) or (
            selected_by_sample.get(sample),
            len(set(cells_by_sample.get(sample, []))),
        )
        info[sample] = {"selected": selected, "total": total}
    return info


def _reference_chromosomes(config):
    try:
        return config["references_data"][config["reference"]]["chromosomes"]
    except (KeyError, TypeError):
        return None


def non_default_config(config, defaults):
    """Configuration entries that differ from the defaults (sorted by key)."""
    defaults = defaults or {}
    items = []
    for key in sorted(config):
        if key in CONFIG_SKIP or isinstance(config[key], dict):
            continue
        if key in defaults and defaults[key] == config[key]:
            continue
        if key == "chromosomes" and config[key] == _reference_chromosomes(config):
            continue  # filled in at run time from the reference
        items.append((key, config[key]))
    return items


# ------------------------------------------------------------------- body
def _kv(label, value):
    return f"{label + ':':<15}{value}"


def build_body(
    status,
    config,
    samples_info=None,
    container=None,
    defaults=None,
    snakemake_log=None,
    log_text="",
    start=None,
    end=None,
    host=None,
    executor=None,
    note=None,
):
    """Plain-text body. ``samples_info`` maps sample -> {"selected", "total"}."""
    samples_info = samples_info or {}
    data_location = str(config.get("data_location", ""))
    parsed = parse_snakemake_log(log_text or "")
    host = host or parsed["host"] or socket.gethostname()
    if executor is None:
        executor = f"slurm job {os.environ['SLURM_JOB_ID']}" if os.environ.get("SLURM_JOB_ID") else "local"

    out = [f"MosaiCatcher v{config.get('version', 'unknown')} - {status}", ""]
    if note:
        out += [note, ""]
    out.append(_kv("Run", run_name(data_location)))
    out.append(_kv("Status", status))
    out.append(_kv("Version", config.get("version", "unknown")))
    if container:
        out.append(_kv("Container", str(container).replace("docker://", "", 1)))
    out.append(_kv("Reference", config.get("reference", "N/A")))
    out.append(_kv("Data location", data_location))
    if start:
        out.append(_kv("Started", start.strftime("%Y-%m-%d %H:%M:%S")))
    if end:
        out.append(_kv("Finished", end.strftime("%Y-%m-%d %H:%M:%S")))
    if start and end:
        out.append(_kv("Duration", format_duration(end - start)))
    out.append(_kv("Host", f"{host} ({executor})"))
    if snakemake_log:
        out.append(_kv("Snakemake log", snakemake_log))

    out += ["", f"Samples ({len(samples_info)})"]
    for sample, info in samples_info.items():
        selected, total = info.get("selected"), info.get("total")
        counted = count_cells(data_location, sample)
        if counted:
            selected, total = counted
        if selected is not None and total is not None:
            cells = f"{selected}/{total} cells selected"
        elif total is not None:
            cells = f"{total} cells"
        else:
            cells = "cells N/A"
        out.append(f"  {sample}: {cells}")
        results = f"{data_location}/{sample}/" + ("plots/final_results/" if status == "SUCCESS" else "")
        out.append(f"    {'results' if status == 'SUCCESS' else 'folder'}: {results}")

    if status != "SUCCESS":
        out += [""]
        failed = parsed["failed"]
        if failed:
            out.append(f"Failed jobs ({len(failed)})")
            for job in failed[:MAX_FAILED_SHOWN]:
                jid = f" (job {job['jobid']})" if job["jobid"] else ""
                out.append(f"  {job['rule']}{jid}")
                if job["message"]:
                    out.append(f"    message: {job['message']}")
                for p in job["logs"]:
                    out.append(f"    log: {p}")
            if len(failed) > MAX_FAILED_SHOWN:
                out.append(f"  ... and {len(failed) - MAX_FAILED_SHOWN} more, see the Snakemake log")
            first_log = next((p for job in failed for p in job["logs"]), None)
            if first_log:
                tail = tail_of_file(first_log)
                out.append("")
                if tail is None:
                    out.append(f"First failing log not readable: {first_log}")
                else:
                    out.append(f"Last {len(tail)} lines of the first failing log ({first_log})")
                    out += [f"  | {l}" for l in tail]
        else:
            tail = [l.rstrip() for l in (log_text or "").splitlines() if l.strip()][-TAIL_LINES:]
            out.append("No failed job found in the Snakemake log. Last lines of the log:")
            out += [f"  | {l}" for l in tail]

    items = non_default_config(config, defaults)
    out += ["", "Configuration (values that differ from config/config.yaml)"]
    if not items:
        out.append("  all default")
    for key, value in items[:MAX_CONFIG_LINES]:
        text = str(value)
        text = text if len(text) <= 200 else text[:197] + "..."
        out.append(f"  {key}: {text}")
    if len(items) > MAX_CONFIG_LINES:
        out.append(f"  ... and {len(items) - MAX_CONFIG_LINES} more")

    out += ["", f"Documentation: {DOCS_URL}", ""]
    return "\n".join(out)


# ------------------------------------------------------------ entry point
def make_log_useful(
    log_path,
    status,
    config,
    config_definitions=None,
    samples_info=None,
    container=None,
    defaults=None,
    now=None,
    hostname=None,
    executor=None,
    note=None,
):
    """Write the e-mail body next to the Snakemake log and return its path.

    ``config_definitions`` is kept for backward compatibility and unused.
    """
    # Snakemake v9 passes log as a list
    if isinstance(log_path, list):
        log_path = log_path[0]
    log_dir = os.path.dirname(str(log_path))
    out_dir = os.path.join(log_dir, "processed_logs_for_mail")
    os.makedirs(out_dir, exist_ok=True)
    log_path_new = os.path.join(out_dir, os.path.basename(str(log_path)))

    try:
        with open(log_path, "r", errors="replace") as f:
            log_text = f.read()
    except OSError:
        log_text = ""

    body = build_body(
        status,
        config,
        samples_info=samples_info,
        container=container,
        defaults=defaults,
        snakemake_log=str(log_path),
        log_text=log_text,
        start=parse_start_time(log_path),
        end=now or datetime.datetime.now(),
        host=hostname,
        executor=executor,
        note=note,
    )
    with open(log_path_new, "w") as f:
        f.write(body)
    return log_path_new
