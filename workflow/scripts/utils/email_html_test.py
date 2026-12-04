"""Tests of the HTML notification e-mail (recipients, content, message).

Run with:  pytest workflow/scripts/utils/email_html_test.py   (no network, no mail sent)
"""

import datetime
import email
import sys
from pathlib import Path

import pytest

UTILS = Path(__file__).resolve().parent
sys.path.insert(0, str(UTILS))
import email_html as eh  # noqa: E402

MEMBERS = [
    {"name": "Marina Simunovic", "email": "marina.simunovic@embl.de"},
    {"name": "Frank Huang", "email": "frank.huang@embl.de"},
    {"name": "Eva Benito Garagorri", "email": "eva.benito@embl.de"},
    {"name": "Eva Other", "email": "eva.other@embl.de"},
]
CONFIG = {
    "version": "2.5.2",
    "data_location": "/g/korbel/STOCKS_WF/mosaicatcher-pipeline/2026-04-20_AV233002",
    "reference": "hg38",
    "paired_end": True,
    "email": "me@embl.de",
    "email_team": "team@embl.de",
    "email_owner_lookup": True,
}
INFO = {"MarinaCtrlp1": {"selected": 52, "total": 96}, "AliceX": {"selected": 3, "total": 96}}
ERROR_LOG = (
    "Error in rule ashleys_bwa_strandseq_to_reference_alignment:\n"
    "    message: boom\n    jobid: 5\n"
    "    log: /d/AliceX/log/ashleys_bwa/AliceX_17.log (check log file(s) for error details)\n"
)


# ------------------------------------------------------------- recipients
def test_failure_goes_to_me_only():
    to, cc = eh.resolve_recipients("ERROR", CONFIG, ["MarinaCtrlp1"], members=MEMBERS)
    assert to == ["me@embl.de"] and cc == []


def test_success_reaches_team_and_owner():
    to, cc = eh.resolve_recipients("SUCCESS", CONFIG, ["MarinaCtrlp1", "AliceX"], members=MEMBERS)
    assert to == ["me@embl.de"]
    assert cc == ["team@embl.de", "marina.simunovic@embl.de"]


def test_success_without_options_stays_private():
    to, cc = eh.resolve_recipients("SUCCESS", {"email": "me@embl.de"}, ["MarinaCtrlp1"], members=MEMBERS)
    assert (to, cc) == (["me@embl.de"], [])


def test_ambiguous_first_name_is_not_guessed():
    assert eh.find_owners(["EvaPlate1"], MEMBERS) == {}


def test_owner_lookup_survives_unreachable_api(monkeypatch):
    monkeypatch.setattr(eh, "fetch_group_members", lambda *_a, **_k: [])
    to, cc = eh.resolve_recipients("SUCCESS", CONFIG, ["MarinaCtrlp1"])
    assert cc == ["team@embl.de"]


def test_no_address_no_recipient():
    assert eh.resolve_recipients("SUCCESS", {}, ["x"], members=[]) == ([], [])


# ------------------------------------------------------------------ modes
def test_modes_from_config():
    on, off = eh.modes_from_config({"multistep_normalisation": True, "arbigent": False, "scNOVA": False})
    assert "Multistep normalisation" in on and "ArbiGent" in off and "SV calling" in on


@pytest.mark.parametrize(
    "rule,idx",
    [("ashleys_bwa_strandseq_to_reference_alignment", 0), ("ashleys_mark_duplicates", 0), ("mosaic_count", 2), ("strandphaser", 3), ("mosaiclassifier_calls", 4)],
)
def test_failed_stage(rule, idx):
    assert eh.failed_stage(rule) == idx


# ------------------------------------------------------------------ html
def test_success_html_flags_unusual_samples_only():
    html = eh.build_html("SUCCESS", CONFIG, INFO, start=datetime.datetime(2026, 4, 20, 10, 0), end=datetime.datetime(2026, 4, 20, 15, 12), host="login1")
    assert "run finished" in html and "5 h 12" in html
    assert "too few cells" in html  # AliceX has 3 cells
    assert html.count("&#9888;") == 1  # MarinaCtrlp1 at 54 % is normal


def test_part_banner_only_when_split():
    assert "Part 1 of 2" in eh.build_html("SUCCESS", CONFIG, INFO, run_part=(1, 2))
    assert "Part 1 of" not in eh.build_html("SUCCESS", CONFIG, INFO)


def test_error_html_names_the_failed_sample_and_stage():
    html = eh.build_html("ERROR", CONFIG, INFO, log_text=ERROR_LOG)
    assert "run stopped" in html and "Who failed" in html
    assert "AliceX" in html and "_17" in html
    assert "no failure, stopped with the run" in html  # the other sample


def test_html_escapes_sample_names():
    html = eh.build_html("SUCCESS", CONFIG, {"<b>x</b>": {"selected": 5, "total": 10}})
    assert "<b>x</b>" not in html and "&lt;b&gt;x&lt;/b&gt;" in html


def test_message_is_multipart_alternative():
    msg = eh.build_message("subj", "me@embl.de", ["me@embl.de"], ["team@embl.de"], "plain", "<p>html</p>")
    parsed = email.message_from_string(msg.as_string())
    assert parsed["Cc"] == "team@embl.de"
    assert [p.get_content_type() for p in parsed.get_payload()] == ["text/plain", "text/html"]


# -------------------------------------------------------------- dark mode
def _bodies():
    """The <body> of a success and of a failure mail (the <style> block is left out)."""
    info = dict(INFO, LowBob={"selected": 10, "total": 96})  # 10 %: the amber "low" tone
    ok = eh.build_html("SUCCESS", CONFIG, info, container="docker://x/y:hg38-v2.5.3", run_part=(1, 2))
    bad = eh.build_html("ERROR", CONFIG, INFO, log_text=ERROR_LOG)
    no_job = eh.build_html("ERROR", CONFIG, INFO, log_text="line one\nline two")  # shows the dark log box
    return "".join(doc.split("<body", 1)[1] for doc in (ok, bad, no_job))


def test_dark_theme_is_declared_for_mail_clients():
    html = eh.build_html("SUCCESS", CONFIG, INFO)
    assert '<meta name="color-scheme" content="light dark">' in html
    assert '<meta name="supported-color-schemes" content="light dark">' in html
    assert "@media (prefers-color-scheme:dark)" in html
    assert "<style>" in html.split("</head>")[0]


def test_every_dark_rule_matches_something_in_the_mail():
    """A colour changed in the light design must not silently leave its dark rule dangling."""
    body = _bodies()
    for selector, _decl in eh.DARK_RULES:
        needle = selector.split('*="', 1)[1].rstrip('"]')
        assert needle in body, "dark rule matches nothing: " + selector


def test_every_inline_colour_has_a_dark_counterpart():
    """Light text/background colours used inline must be re-coloured in dark mode (or be on the allowed list)."""
    import re

    body = _bodies()
    handled = {s.split('*="', 1)[1].rstrip('"]') for s, _ in eh.DARK_RULES}
    # coloured on purpose in both themes: brand greens/reds, white on those, the card's own bars
    kept = {"#ffffff", "#059669", "#047857", "#10b981", "#ef4444", "#f59e0b", "#4f46e5", "#e9ebef", "#e5e7eb"}
    for prop, hexa in set(re.findall(r"(?<![-\w])(color|background):(#[0-9a-fA-F]{6})", body)):
        if hexa.lower() in kept:
            continue
        if hexa in ("#dc2626", "#b91c1c") and prop == "background":
            continue  # error banner, red stage cell: same in both themes
        assert "{}:{}".format(prop, hexa) in handled, "no dark rule for {}:{}".format(prop, hexa)


# ------------------------------------------------------------- narrow screens
def test_sample_name_has_its_own_line_above_the_bar():
    """On a phone, a long plate name beside the bar leaves neither of them any room."""
    name = "OrlenaRPE1photoconvShortTermCentromerep1"
    html = eh._sample_rows([(name, 26, 96)])
    name_row = next(r for r in html.split("</tr>") if name in r)
    assert 'colspan="3"' in name_row and 'height="10"' not in name_row
    bar_cell = html.split(name, 1)[1]
    assert '<td valign="middle" width="100%"' in bar_cell
    assert "26 / 96" in bar_cell and "27%" in bar_cell


def test_flag_stays_with_the_sample_name():
    html = eh._sample_rows([("TooFewp1", 3, 96)])
    name_row = next(r for r in html.split("</tr>") if "TooFewp1" in r)
    assert "too few cells" in name_row


def test_long_stage_label_may_break_on_narrow_screens():
    assert "segmen&shy;tation" in eh._stages()
