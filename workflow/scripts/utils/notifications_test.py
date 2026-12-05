"""Tests of the start banner, the help and the notification e-mail.

Run with:  pytest workflow/scripts/utils/notifications_test.py
(needs pytest and pyyaml; no Snakemake, no mail is sent)
"""

import datetime
import importlib.util
import io
import sys
from pathlib import Path

import pytest
import yaml

UTILS = Path(__file__).resolve().parent
REPO = UTILS.parents[2]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, UTILS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


banner = _load("pipeline_aesthetic_start")
mail = _load("make_log_useful")

ANSI = "\033["
CONFIG = {
    "version": "2.5.1",
    "data_location": "/data/2026-04-13-AAJ2CLFM5",
    "reference": "hg38",
    "paired_end": True,
    "ashleys_pipeline": True,
    "ashleys_pipeline_only": False,
    "input_bam_legacy": False,
    "genecore": False,
    "window": 200000,
    "hgsvc_based_normalized_counts": True,
    "chromosomes": ["chr1", "chr2"],
    "chromosomes_to_exclude": [],
    "references_data": {"hg38": {"chromosomes": ["chr1", "chr2"], "chromosome_pattern": "chr1..2"}},
}
SAMPLES = {"S1": 96, "S2": 12}


# ------------------------------------------------------------------ subject
def test_subject_success():
    assert (
        mail.build_subject("SUCCESS", "2.5.1", "/g/x/2026-04-13-AAJ2CLFM5/", 2, "hg38")
        == "[MosaiCatcher v2.5.1] SUCCESS - 2026-04-13-AAJ2CLFM5 - 2 samples - hg38"
    )


def test_subject_error_singular_and_status_first():
    subject = mail.build_subject("ERROR", "2.5.1", "/g/x/run", 1, "mm39")
    assert subject == "[MosaiCatcher v2.5.1] ERROR - run - 1 sample - mm39"


def test_subject_does_not_grow_with_samples():
    assert len(mail.build_subject("ERROR", "2.5.1", "/g/run", 40, "hg38")) < 80


# ------------------------------------------------------------- log parsing
SNK_LOG = """host: login1
Error in rule align:
    message: SLURM-job '1' failed
    jobid: 57
    input: a.fastq.gz
    log: /w/log/a.log, /w/log/b.log (check log file(s) for error details)
    shell:
        bwa mem ...
        (command exited with non-zero exit code)
    external_jobid: 1

Error in rule count:
    jobid: 60
    log: /w/log/c.log (check log file(s) for error details)

Complete log(s): x
"""


def test_parse_failed_rules():
    parsed = mail.parse_snakemake_log(SNK_LOG)
    assert parsed["host"] == "login1"
    assert [j["rule"] for j in parsed["failed"]] == ["align", "count"]
    assert parsed["failed"][0]["jobid"] == "57"
    assert parsed["failed"][0]["logs"] == ["/w/log/a.log", "/w/log/b.log"]
    assert parsed["failed"][1]["logs"] == ["/w/log/c.log"]


def test_parse_nothing_failed():
    assert mail.parse_snakemake_log("all good\n")["failed"] == []


def test_start_time_and_duration():
    start = mail.parse_start_time(".snakemake/log/2026-04-13T101530.482113.snakemake.log")
    assert start == datetime.datetime(2026, 4, 13, 10, 15, 30)
    assert mail.parse_start_time("other.log") is None
    assert mail.format_duration(datetime.timedelta(seconds=9999)) == "2h 46m 39s"
    assert mail.format_duration(datetime.timedelta(seconds=75)) == "1m 15s"


def test_non_default_config_only():
    cfg = {"a": 1, "b": 2, "c": {"x": 1}, "version": "1", "chromosomes": ["chr1"], "reference": "hg38",
           "references_data": {"hg38": {"chromosomes": ["chr1"]}}}
    defaults = {"a": 1, "b": 1, "chromosomes": []}
    assert mail.non_default_config(cfg, defaults) == [("b", 2), ("reference", "hg38")]


# --------------------------------------------------------------------- body
def _body(status, tmp_path, log_text="", samples=None):
    return mail.build_body(
        status,
        {**CONFIG, "data_location": str(tmp_path)},
        samples_info=samples or {"S1": {"selected": 90, "total": 96}, "S2": {"selected": None, "total": 12}},
        container="docker://ghcr.io/o/i:hg38-v2.5.1",
        defaults={"window": 200000, "reference": "hg19"},
        snakemake_log=".snakemake/log/x.log",
        log_text=log_text,
        start=datetime.datetime(2026, 4, 13, 10, 0, 0),
        end=datetime.datetime(2026, 4, 13, 11, 30, 5),
        host="login1",
        executor="local",
    )


def test_body_success(tmp_path):
    body = _body("SUCCESS", tmp_path)
    assert body.startswith("MosaiCatcher v2.5.1 - SUCCESS")
    assert "Duration:      1h 30m 05s" in body
    assert "Container:     ghcr.io/o/i:hg38-v2.5.1" in body
    assert "S1: 90/96 cells selected" in body
    assert "S2: 12 cells" in body
    assert "plots/final_results/" in body
    # config block: only the value that differs from the defaults
    assert "reference: hg38" in body
    assert "window:" not in body
    # irrelevant infrastructure fields are gone
    for word in ("DISPLAY", "Display", "Terminal", "Screen", "Conda ENV"):
        assert word not in body
    assert "Failed jobs" not in body
    assert ANSI not in body and "=====" not in body


def test_body_error_shows_failed_rules_and_log_tail(tmp_path):
    failing = tmp_path / "a.log"
    failing.write_text("\n".join(f"line {i}" for i in range(50)) + "\n[E::main_mem] fail to open file\n")
    log = SNK_LOG.replace("/w/log/a.log, /w/log/b.log", str(failing))
    body = _body("ERROR", tmp_path, log_text=log)
    assert "Failed jobs (2)" in body
    assert "align (job 57)" in body and "count (job 60)" in body
    assert f"log: {failing}" in body
    assert "[E::main_mem] fail to open file" in body
    assert "line 0" not in body  # only the tail
    assert "Last 20 lines of the first failing log" in body


def test_body_error_missing_log_file(tmp_path):
    body = _body("ERROR", tmp_path, log_text=SNK_LOG)
    assert "First failing log not readable: /w/log/a.log" in body


def test_body_error_without_failed_rule_shows_log_tail(tmp_path):
    body = _body("ERROR", tmp_path, log_text="one\ntwo\nKeyboardInterrupt\n")
    assert "No failed job found" in body
    assert "KeyboardInterrupt" in body


def test_cells_counted_from_labels(tmp_path):
    d = tmp_path / "S1" / "cell_selection"
    d.mkdir(parents=True)
    (d / "labels.tsv").write_text("cell\tprediction\tprobability\na\t1\t0.9\nb\t0\t0.1\nc\t1\t0.8\n")
    assert mail.count_cells(tmp_path, "S1") == (2, 3)
    assert mail.count_cells(tmp_path, "missing") is None


def test_make_log_useful_writes_next_to_log(tmp_path):
    log = tmp_path / "2026-04-13T101530.482113.snakemake.log"
    log.write_text(SNK_LOG)
    out = mail.make_log_useful(
        [str(log)],  # Snakemake v9 passes a list
        "ERROR",
        {**CONFIG, "data_location": str(tmp_path)},
        {},
        samples_info={"S1": {"selected": None, "total": 3}},
        now=datetime.datetime(2026, 4, 13, 10, 20, 0),
    )
    assert Path(out).parent.name == "processed_logs_for_mail"
    text = Path(out).read_text()
    assert "Started:       2026-04-13 10:15:30" in text and "Duration:      4m 30s" in text


# ------------------------------------------------------------------- banner
def test_banner_content():
    text = banner.render_banner(CONFIG, samples=SAMPLES, container="docker://ghcr.io/o/i:hg38-v2.5.1")
    lines = text.splitlines()
    assert lines[:len(banner.LOGO)] == banner.LOGO  # the ASCII logo opens the banner
    assert "v2.5.1" in lines[len(banner.LOGO) + 1]  # gradient rule, then the tagline with the version
    for title in ("Run", "Pipeline", "Modules"):
        assert any(l.startswith("\u256d\u2500 " + title) for l in lines), title
    assert "ghcr.io/o/i:hg38-v2.5.1" in text and "docker://" not in text
    for expected in ("S1: 96 cells", "S2: 12 cells", "2 (108 cells)", "hg38", "Paired-end  yes", "Ashleys     on",
                     "/data/2026-04-13-AAJ2CLFM5/<sample>/", "list_commands=True", banner.DOCS_URL):
        assert expected in text, expected
    assert "Folder to processed" not in text
    assert ANSI not in text
    assert len(text.splitlines()) < 40  # logo + three boxes


def test_banner_logo_is_optional():
    assert banner.render_banner(CONFIG, logo=False).splitlines()[0] == "MosaiCatcher v2.5.1"
    assert banner.render_banner(CONFIG, width=60).splitlines()[0] == "MosaiCatcher v2.5.1"  # too narrow for the logo
    assert banner.render_banner(CONFIG, name="Ashleys-QC").splitlines()[0].startswith("Ashleys-QC")


def test_banner_ashleys_off_and_without_samples():
    cfg = {**CONFIG, "ashleys_pipeline": False, "paired_end": False}
    text = banner.render_banner(cfg)
    assert "off (BAM input)" in text and "Paired-end  no" in text and "not listed" in text


def test_banner_wraps_long_lines():
    cfg = {**CONFIG, "data_location": "/very/long/" + "x" * 50}
    text = banner.render_banner(cfg, samples={f"sample_{i}": 1 for i in range(3)}, width=60)
    # long unbreakable words (paths, the documentation URL) may overflow, nothing else
    assert all(len(line) <= 60 for line in text.splitlines() if "/x" not in line and "http" not in line)
    assert "sample_2: 1 cells" in text


class _Stream(io.StringIO):
    def __init__(self, tty):
        super().__init__()
        self._tty = tty

    def isatty(self):
        return self._tty


def test_colour_only_on_tty(monkeypatch):
    monkeypatch.delenv("NO_COLOR", raising=False)
    monkeypatch.setenv("TERM", "xterm-256color")
    plain, tty = _Stream(False), _Stream(True)
    banner.pipeline_aesthetic_start(CONFIG, samples=SAMPLES, stream=plain)
    banner.pipeline_aesthetic_start(CONFIG, samples=SAMPLES, stream=tty)
    assert ANSI not in plain.getvalue()
    assert ANSI in tty.getvalue()
    assert "\033[30m" not in tty.getvalue()  # no black text
    monkeypatch.setenv("NO_COLOR", "1")
    forced = _Stream(True)
    banner.pipeline_aesthetic_start(CONFIG, samples=SAMPLES, stream=forced)
    assert ANSI not in forced.getvalue()


def test_ashleys_banner_shares_the_code():
    spec = importlib.util.spec_from_file_location(
        "ash", UTILS.parent / "ashleys" / "utils" / "pipeline_aesthetic_start_ashleys.py"
    )
    ash = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ash)
    out = _Stream(False)
    ash.pipeline_aesthetic_start(CONFIG, samples=SAMPLES, stream=out)
    assert out.getvalue().startswith("ashleys-qc-pipeline v2.5.1")


# --------------------------------------------------------------------- help
def _help(width=80, color=False):
    meta = yaml.safe_load((REPO / "config" / "config_metadata.yaml").read_text())
    return meta, banner.format_help(meta, "2.5.1", width=width, color=color)


def test_help_groups_and_required_first():
    meta, text = _help()
    lines = text.splitlines()
    for category in {m["category"] for m in meta.values()}:
        assert category in lines
    # in I/O, data_location (required) comes before the optional options
    assert lines.index("  data_location   string, required   default: \"\"") < lines.index(
        next(l for l in lines if l.startswith("  input_bam_legacy"))
    )
    assert lines.index("I/O") < lines.index("Reference genome") < lines.index("Downstream")


def test_help_every_option_present_with_description_on_own_line():
    meta, text = _help()
    lines = text.splitlines()
    for key, m in meta.items():
        i = next(n for n, l in enumerate(lines) if l.startswith(f"  {key} "))
        if m.get("desc"):
            assert lines[i + 1].startswith("      ")


def test_help_examples_docs_and_width():
    _, text = _help(width=80)
    for expected in ("BAM input", "FASTQ input", "HPC", "slurm_EMBL", banner.DOCS_URL):
        assert expected in text
    assert all(len(l) <= 80 for l in text.splitlines())


def test_help_no_black_text_and_plain_without_colour():
    _, plain = _help(color=False)
    _, coloured = _help(color=True)
    assert ANSI not in plain
    assert "\033[30m" not in coloured


def test_argparse_help_works_from_any_directory(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    banner.argparse_help(CONFIG, width=80)
    assert "configuration options" in capsys.readouterr().out


def test_banner_modules_show_on_and_off():
    text = banner.render_banner({**CONFIG, "MultiQC": True, "scNOVA": False})
    assert "\u2714 MultiQC" in text and "\u00b7 scNOVA" in text


def test_banner_ascii_fallback_has_no_unicode():
    text = banner.render_banner(CONFIG, unicode_ok=False)
    assert text.isascii()
    assert "[ ] scNOVA" in text


# ------------------------------------------------------------ cells per plate
def _notify_by_mail(namespace):
    """The real notify_by_mail of common.smk, run with the given workflow globals."""
    source = (REPO / "workflow" / "rules" / "common.smk").read_text()
    start = source.index("def notify_by_mail(")
    exec(source[start : source.index("def onsuccess_fct(")], namespace)
    return namespace["notify_by_mail"]


def test_email_counts_cells_not_fastq_files(tmp_path):
    """Paired-end plate, fresh run: two FASTQ rows per cell, QC done after parsing."""
    email_html = _load("email_html")
    cells = ["P1PE{:05d}".format(i) for i in range(96)]
    labels = tmp_path / "P1" / "cell_selection" / "labels.tsv"
    labels.parent.mkdir(parents=True)
    labels.write_text(
        "cell\tprobability\tprediction\n"
        + "".join(
            "{}.sort.mdup.bam\t0.5\t{}\n".format(c, int(i < 16))
            for i, c in enumerate(cells)
        )
    )
    log = tmp_path / "2026-12-03T202313.000000.snakemake.log"
    log.write_text(SNK_LOG)
    defaults = tmp_path / "config.yaml"
    defaults.write_text("{}\n")

    sent = {}
    email_html.send_email = lambda subject, sender, to, cc, text, html: sent.update(
        text=text, html=html
    )
    notify = _notify_by_mail(
        {
            "yaml": yaml,
            "datetime": datetime,
            "subprocess": None,  # the plain `mail` fallback must not be reached
            "make_log_useful": mail,
            "email_html": email_html,
            "configfile_location": str(defaults),
            "config": {
                **CONFIG,
                "data_location": str(tmp_path),
                "email": "someone@example.org",
            },
            "docker_container": "docker://ghcr.io/o/i:hg38-v2.5.4",
            "samples": ["P1"],
            # what common.smk holds after parsing: everything selected, one entry per FASTQ
            "dict_cells_nb_per_sample": {"P1": 96},
            "allbams_per_sample": {"P1": cells * 2},
        }
    )
    notify("SUCCESS", str(log))

    assert "P1: 16/96 cells selected" in sent["text"]
    assert ">16 / 96<" in sent["html"]
    assert "192" not in sent["html"]


# ------------------------------------- success without the expected outputs (#172)
def _onsuccess(tmp_path, targets, config=None, log_text=SNK_LOG):
    """Run the real onsuccess_fct/notify_by_mail; return what would be sent."""
    email_html = _load("email_html")
    log = tmp_path / "2026-12-04T080000.000000.snakemake.log"
    log.write_text(log_text)
    defaults = tmp_path / "config.yaml"
    defaults.write_text("{}\n")
    sent = {}
    email_html.send_email = lambda subject, sender, to, cc, text, html: sent.update(
        subject=subject, text=text, html=html, cc=cc
    )
    source = (REPO / "workflow" / "rules" / "common.smk").read_text()
    namespace = {
        "yaml": yaml,
        "datetime": datetime,
        "subprocess": None,
        "make_log_useful": mail,
        "email_html": email_html,
        "configfile_location": str(defaults),
        "config": {
            **CONFIG,
            "data_location": str(tmp_path),
            "email": "someone@example.org",
            "email_team": "team@example.org",
            "ashleys_pipeline": True,
            "ashleys_pipeline_only": False,
            **(config or {}),
        },
        "docker_container": "docker://ghcr.io/o/i:hg38-v2.5.5",
        "samples": ["P1", "P2"],
        "dict_cells_nb_per_sample": {"P1": 96, "P2": 96},
        "allbams_per_sample": {"P1": [], "P2": []},
        "get_final_output": lambda: [str(t) for t in targets],
    }
    start = source.index("def notify_by_mail(")
    exec(source[start : source.index("def get_scnova_final_output(")], namespace)
    namespace["onsuccess_fct"](str(log))
    return sent


def _target(tmp_path, plate, exists):
    path = tmp_path / plate / "plots" / "final_results" / (plate + ".txt")
    if exists:
        path.parent.mkdir(parents=True)
        path.write_text("")
    return path


def test_success_with_every_output_is_announced_as_success(tmp_path):
    sent = _onsuccess(tmp_path, [_target(tmp_path, "P1", True), _target(tmp_path, "P2", True)])
    assert "SUCCESS" in sent["subject"]
    assert sent["cc"] == ["team@example.org"]


def test_success_with_missing_outputs_is_reported_as_error_to_me_only(tmp_path):
    sent = _onsuccess(tmp_path, [_target(tmp_path, "P1", True), _target(tmp_path, "P2", False)])
    assert "ERROR" in sent["subject"]
    assert sent["cc"] == []
    for body in (sent["text"], sent["html"]):
        assert "Incomplete run" in body
        assert "P2" in body
        assert "1 expected output" in body


def test_ashleys_only_run_does_not_expect_final_results(tmp_path):
    sent = _onsuccess(
        tmp_path, [_target(tmp_path, "P1", False)], config={"ashleys_pipeline_only": True}
    )
    assert "SUCCESS" in sent["subject"]


def test_incomplete_run_without_failed_job_does_not_blame_a_stage(tmp_path):
    sent = _onsuccess(
        tmp_path,
        [_target(tmp_path, "P1", False)],
        log_text="host: login1\n1430 of 1956 steps (73%) done\n",
    )
    assert "No failed job found" in sent["html"]
    assert "Alignment" not in sent["html"] and "segmen&shy;tation" not in sent["html"]
