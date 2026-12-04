"""HTML notification e-mail of the MosaiCatcher pipeline (table based, inline CSS, no images).

Pure builders (``build_html``, ``resolve_recipients``, ``modes_from_config``) plus
``send_email`` (multipart/alternative: plain text + HTML over SMTP).

Recipients
    ERROR    -> ``email`` only (the person who launched the run).
    SUCCESS  -> ``email`` + ``email_team`` (e.g. a mailing list) + the plate owner
                when ``email_owner_lookup`` is true and the first name that starts a
                sample name matches exactly one member of the EMBL group ``email_group_id``.
Nothing beyond ``email`` is added unless the configuration asks for it.
"""

import json
import re
import smtplib
import unicodedata
import urllib.request
from email.mime.multipart import MIMEMultipart
from email.mime.text import MIMEText
from html import escape

try:  # imported by the workflow as scripts.utils.*
    from scripts.utils.make_log_useful import DOCS_URL, MAX_FAILED_SHOWN, parse_snakemake_log, run_name, tail_of_file
except ImportError:  # imported as a plain module (tests, command line)
    from make_log_useful import DOCS_URL, MAX_FAILED_SHOWN, parse_snakemake_log, run_name, tail_of_file

FONT = "-apple-system,'Segoe UI',Helvetica,Arial,sans-serif"
MONO = "Menlo,Consolas,monospace"
INDIGO = "#4f46e5"
LOW_PCT = 25  # share of kept cells below which a sample is unusual (normal is about 50 %)
MIN_CELLS = 5  # fewer cells: the pipeline runs no downstream analysis
GROUP_API = "https://apis.embl.de/pgs/json/group/{}"

STAGES = [
    ("&#8649;", "Alignment", ("bwa", "fastq", "samtools", "mark_dup", "genecore", "symlink", "ashleys_features", "merge_bam")),
    ("&#9678;", "Cell QC", ("ashleys", "predict", "labels", "positive_negative", "plate")),
    ("&#9637;", "Counts &amp;<br>segmen&shy;tation", ("count", "segment", "normalis", "gc_", "vst", "bin", "ploidy", "exclude")),
    ("&#9680;", "Haplotypes", ("strandphaser", "whatshap", "haplotag", "phase", "vcf", "snv")),
    ("&#8644;", "SV calls", ("mosaiclassifier", "classif", "sv_", "plots", "final", "arbigent", "scnova", "breakpointr")),
]


# Dark theme (Apple Mail, iOS Mail and other clients that honour prefers-color-scheme).
# The light design stays inline; each rule below re-colours one inline colour, matched by its
# `style` text. email_html_test.py checks that every selector still matches the built HTML.
DARK_RULES = [
    ('[style*="max-width:620px"]', "background:#161a22;color:#e5e7eb"),  # the card
    ('[style*="color:#111827"]', "color:#f3f4f6"),
    ('[style*="color:#1f2937"]', "color:#e5e7eb"),
    ('[style*="color:#374151"]', "color:#d1d5db"),
    ('[style*="color:#4b5563"]', "color:#d1d5db"),
    ('[style*="color:#6b7280"]', "color:#9ca3af"),
    ('[style*="color:#9ca3af"]', "color:#6b7280"),
    ('[style*="color:#d1d5db"]', "color:#4b5563"),
    ('[style*="color:#4f46e5"]', "color:#a5b4fc"),
    ('[style*="color:#2563eb"]', "color:#60a5fa"),
    ('[style*="color:#b91c1c"]', "color:#fca5a5"),
    ('[style*="color:#dc2626"]', "color:#f87171"),
    ('[style*="color:#92400e"]', "color:#fcd34d"),
    ('[style*="color:#d97706"]', "color:#fbbf24"),
    ('[style*="color:#991b1b"]', "color:#fca5a5"),
    ('[style*="color:#3730a3"]', "color:#c7d2fe"),
    ('[style*="background:#eef2ff"]', "background:#262a52"),
    ('[style*="background:#fee2e2"]', "background:#4a1d1d"),
    ('[style*="background:#fef3c7"]', "background:#3d2e0a"),
    ('[style*="background:#fffbeb"]', "background:#2a2410"),
    ('[style*="background:#f3f4f6"]', "background:#0f1218"),
    ('[style*="background:#e5e7eb"]', "background:#2a303b"),
    ('[style*="background:#111827"]', "background:#0b0d12"),
    ('[style*="solid #e5e7eb"]', "border-color:#2a303b"),
    ('[style*="solid #f1f2f4"]', "border-color:#232833"),
    ('[style*="solid #f3f4f6"]', "border-color:#232833"),
    ('[style*="solid #fde68a"]', "border-color:#5b4a14"),
]


def dark_css():
    rules = "".join("{}{{{}!important}}".format(sel, decl.replace(";", "!important;")) for sel, decl in DARK_RULES)
    return (
        ":root{color-scheme:light dark;supported-color-schemes:light dark}"
        "@media (prefers-color-scheme:dark){body{background:#0b0d12!important}" + rules + "}"
    )


# ------------------------------------------------------------- recipients
def _norm(text):
    text = unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode().lower()
    return re.sub(r"[^a-z]", "", text)


def fetch_group_members(group_id, timeout=10):
    """[{"name", "email"}] of an EMBL group, or [] when the API is unreachable."""
    try:
        with urllib.request.urlopen(GROUP_API.format(group_id), timeout=timeout) as resp:
            people = json.loads(resp.read().decode("utf-8"))["groupMembers"]["person"]
    except Exception:
        return []
    return [{"name": p.get("name", ""), "email": p.get("email", "")} for p in people if p.get("email")]


def find_owners(samples, members):
    """Members whose first name starts a sample name, one unique match per sample."""
    owners = {}
    for sample in samples:
        key = _norm(sample)
        hits = []
        for m in members:
            parts = m["name"].split()
            first = _norm(parts[0]) if parts else ""
            if len(first) >= 3 and key.startswith(first):
                hits.append(m)
        if len(hits) == 1:
            owners[hits[0]["email"]] = hits[0]["name"]
    return owners


def resolve_recipients(status, config, samples, members=None):
    """``(to, cc)``: failures go to ``email`` only; successes also reach the team and the owner."""
    base = str(config.get("email") or "").strip()
    to = [base] if base else []
    if status != "SUCCESS":
        return to, []
    cc = []
    team = str(config.get("email_team") or "").strip()
    if team:
        cc.append(team)
    if config.get("email_owner_lookup"):
        if members is None:
            members = fetch_group_members(config.get("email_group_id", 321))
        cc += [addr for addr in find_owners(samples, members) if addr not in to and addr not in cc]
    return to, cc


# ------------------------------------------------------------------ modes
def modes_from_config(config):
    """``(on, off)``: lists of mode names, from the configuration."""
    table = [
        ("Multistep normalisation", config.get("multistep_normalisation")),
        ("HGSVC normalisation", config.get("hgsvc_based_normalized_counts")),
        ("SV calling", not (config.get("breakpointR_only") or config.get("whatshap_only") or config.get("ashleys_pipeline_only"))),
        ("ArbiGent", config.get("arbigent")),
        ("scNOVA", config.get("scNOVA")),
        ("BreakpointR", config.get("breakpointR")),
        ("MultiQC", config.get("MultiQC")),
    ]
    return [n for n, v in table if v], [n for n, v in table if not v]


def failed_stage(rule):
    """Index in STAGES of the stage a rule belongs to (the first matching one, Alignment otherwise)."""
    name = (rule or "").lower()
    for i in range(len(STAGES) - 1, -1, -1):
        if any(k in name for k in STAGES[i][2]):
            # the Cell QC keywords are generic ("ashleys"): alignment rules carry their own keywords
            if i == 1 and any(k in name for k in STAGES[0][2]):
                return 0
            return i
    return 0


# ---------------------------------------------------------------- building
def _section(icon, title, body, first=False, pad_top=18):
    rule = "" if first else "border-top:1px solid #f1f2f4;"
    return (
        '<tr><td style="padding:{}px 28px 16px;{}">'
        '<table role="presentation" cellpadding="0" cellspacing="0" style="border-collapse:collapse;margin:0 0 10px;"><tr>'
        '<td width="24" height="24" align="center" valign="middle" style="background:#eef2ff;color:{};border-radius:12px;font-size:13px;line-height:24px;">{}</td>'
        '<td valign="middle" style="padding-left:9px;font-size:12px;font-weight:700;letter-spacing:.07em;text-transform:uppercase;color:#374151;">{}</td>'
        "</tr></table>{}</td></tr>\n".format(pad_top, rule, INDIGO, icon, title, body)
    )


def _mono_box(text, extra=""):
    return (
        '<div style="font-family:{};font-size:13px;line-height:1.5;word-break:break-all;background:#f3f4f6;border:1px solid #e5e7eb;'
        'padding:9px 11px;border-radius:6px;color:#111827;{}">{}</div>'.format(MONO, extra, text)
    )


def _banner(ok, run, when, pills):
    color, dark, glyph = ("#059669", "#047857", "&#10003;") if ok else ("#dc2626", "#b91c1c", "&#10007;")
    kicker = "MosaiCatcher &middot; run finished" if ok else "MosaiCatcher &middot; run stopped"
    pill_html = "".join(
        '<span style="display:inline-block;margin:0 6px 0 0;padding:2px 10px;border-radius:999px;background:{};color:#ffffff;font-size:12px;font-weight:600;">{}</span>'.format(dark, escape(p))
        for p in pills
    )
    return (
        '<tr><td style="background:{c};padding:22px 28px 20px;color:#ffffff;"><table role="presentation" width="100%" cellpadding="0" cellspacing="0"><tr>'
        '<td valign="middle"><div style="font-size:12px;letter-spacing:.08em;text-transform:uppercase;opacity:.9;">{k}</div>'
        '<div style="font-size:22px;font-weight:700;margin:3px 0 4px;word-break:break-all;">{r}</div>'
        '<div style="font-size:13px;opacity:.92;margin:0 0 10px;">{w}</div>{p}</td>'
        '<td valign="middle" align="right" width="64"><div style="width:52px;height:52px;line-height:52px;text-align:center;border-radius:26px;background:#ffffff;color:{c};font-size:26px;font-weight:700;">{g}</div></td>'
        "</tr></table></td></tr>\n".format(c=color, k=kicker, r=escape(run), w=escape(when), p=pill_html, g=glyph)
    )


def _tiles(items):
    tones = {"n": ("#eef2ff", INDIGO, "#111827"), "bad": ("#fee2e2", "#dc2626", "#b91c1c")}
    n = len(items)
    tds = ""
    for value, label, tone, icon in items:
        circle_bg, glyph, vcol = tones[tone]
        tds += (
            '<td width="{w}%" valign="top" align="center" style="border:1px solid #e5e7eb;border-radius:10px;padding:12px 4px 11px;">'
            '<div style="width:30px;height:30px;line-height:30px;margin:0 auto 6px;text-align:center;border-radius:15px;background:{b};color:{g};font-size:15px;">{i}</div>'
            '<div style="font-size:22px;font-weight:700;color:{v};line-height:1.15;">{val}</div>'
            '<div style="font-size:12px;color:#6b7280;line-height:1.3;margin-top:1px;">{lab}</div></td>'.format(
                w=100 // n, b=circle_bg, g=glyph, i=icon, v=vcol, val=escape(str(value)), lab=escape(label)
            )
        )
    return (
        '<tr><td style="padding:18px 20px 6px;"><table role="presentation" width="100%" cellpadding="0" cellspacing="0" '
        'style="border-collapse:separate;border-spacing:8px 0;table-layout:fixed;margin:0 -4px;width:100%;"><tr>{}</tr></table></td></tr>\n'.format(tds)
    )


def _info_bar(text):
    return (
        '<tr><td style="padding:6px 20px 2px;"><table role="presentation" width="100%" cellpadding="0" cellspacing="0" style="border-collapse:separate;background:#fffbeb;border:1px solid #fde68a;border-radius:8px;">'
        '<tr><td width="34" valign="top" align="center" style="padding:10px 0 10px 10px;color:#d97706;font-size:15px;line-height:1.4;">&#9432;</td>'
        '<td style="padding:10px 14px 10px 6px;font-size:13px;line-height:1.4;color:#92400e;">{}</td></tr></table></td></tr>\n'.format(text)
    )


def _stages(fail_at=None):
    cells = ""
    for i, (glyph, label, _kw) in enumerate(STAGES):
        if fail_at is None or i < fail_at:
            bg, fg, w = "#10b981", "#ffffff", ""
        elif i == fail_at:
            bg, fg, w = "#dc2626", "#ffffff", "font-weight:600;"
        else:
            bg, fg, w = "#e5e7eb", "#6b7280", ""
        cells += (
            '<td width="20%" valign="middle" style="background:{};color:{};border-radius:6px;padding:9px 2px 8px;{}">'
            '<div style="font-size:17px;line-height:1.1;">{}</div><div style="font-size:12px;line-height:1.3;margin-top:3px;">{}</div></td>'.format(bg, fg, w, glyph, label)
        )
    return (
        '<table role="presentation" width="100%" cellpadding="0" cellspacing="0" '
        'style="border-collapse:separate;border-spacing:4px 0;text-align:center;table-layout:fixed;width:100%;margin-left:-4px;"><tr>{}</tr></table>'.format(cells)
    )


def _bar_tone(pct, kept):
    if kept < MIN_CELLS:
        return "#ef4444", "#fee2e2", "#991b1b", "too few cells"
    if pct < LOW_PCT:
        return "#f59e0b", "#fef3c7", "#92400e", "low"
    return INDIGO, "#eef2ff", "#3730a3", ""


def _sample_rows(rows):
    """rows: [(sample, kept, total)]; one colour unless the sample is unusual.

    Plate names are long: each sits on its own line, so the bar keeps its room on a phone.
    """
    out = ""
    for name, kept, total in rows:
        if kept is None or not total:
            out += (
                '<tr><td colspan="2" valign="middle" style="padding:6px 12px 6px 0;font-size:14px;color:#1f2937;word-break:break-all;">{}</td>'
                '<td valign="middle" align="right" style="padding:6px 0;font-size:13px;white-space:nowrap;color:#9ca3af;">cells N/A</td></tr>'.format(escape(name))
            )
            continue
        pct = int(round(100.0 * kept / total))
        bar, pbg, pfg, flag = _bar_tone(pct, kept)
        flag_html = ' <span style="font-size:12px;color:{};font-weight:600;white-space:nowrap;">&#9888; {}</span>'.format(pfg, flag) if flag else ""
        out += (
            '<tr><td colspan="3" style="padding:8px 0 2px;font-size:14px;line-height:1.3;color:#1f2937;word-break:break-all;">{n}{f}</td></tr>'
            '<tr><td valign="middle" width="100%" style="padding:0 0 6px;"><table role="presentation" width="100%" cellpadding="0" cellspacing="0" style="border-collapse:collapse;"><tr>'
            '<td width="{p}%" height="10" style="background:{b};font-size:1px;line-height:10px;border-radius:5px 0 0 5px;">&nbsp;</td>'
            '<td width="{r}%" height="10" style="background:#e5e7eb;font-size:1px;line-height:10px;border-radius:0 5px 5px 0;">&nbsp;</td></tr></table></td>'
            '<td valign="middle" align="right" style="padding:0 0 6px 14px;font-size:14px;white-space:nowrap;color:#4b5563;">{k} / {t}</td>'
            '<td valign="middle" align="right" width="64" style="padding:0 0 6px 12px;"><span style="display:inline-block;min-width:44px;padding:2px 8px;border-radius:999px;'
            'background:{pb};color:{pf};font-size:13px;font-weight:700;text-align:center;">{p}%</span></td></tr>'.format(
                n=escape(name), f=flag_html, p=max(pct, 1), r=max(100 - pct, 1), b=bar, k=kept, t=total, pb=pbg, pf=pfg
            )
        )
    return '<table role="presentation" width="100%" cellpadding="0" cellspacing="0" style="border-collapse:collapse;">' + out + "</table>"


def _bullet(icon, color, label, detail=""):
    d = ' <span style="color:#6b7280;">&mdash; {}</span>'.format(detail) if detail else ""
    return (
        '<tr><td width="26" valign="middle" align="center" style="padding:4px 0;color:{};font-size:15px;line-height:1.45;">{}</td>'
        '<td valign="middle" style="padding:4px 0;font-size:15px;line-height:1.45;"><b style="font-weight:600;color:#111827;">{}</b>{}</td></tr>'.format(color, icon, label, d)
    )


def _modes(config, container):
    on, off = modes_from_config(config)
    assembly = escape(str(config.get("reference", "N/A")))
    cont = ' <span style="font-family:{};font-size:13px;">({})</span>'.format(MONO, escape(str(container).replace("docker://", "", 1).rsplit("/", 1)[-1])) if container else ""
    rows = _bullet("&#9670;", INDIGO, "Assembly", assembly + cont)
    if config.get("ashleys_pipeline"):
        rows += _bullet("&#9656;", "#10b981", "Preprocessing", "ashleys-qc, FASTQ to BAM")
    rows += _bullet("&#9656;", "#10b981", "Reads", "paired-end" if config.get("paired_end", True) else "single-end")
    rows += "".join(_bullet("&#10003;", "#10b981", escape(n)) for n in on)
    if off:
        rows += (
            '<tr><td width="26" valign="middle" align="center" style="padding:4px 0;color:#d1d5db;font-size:15px;">&ndash;</td>'
            '<td valign="middle" style="padding:4px 0;font-size:14px;color:#9ca3af;">Not used: {}</td></tr>'.format(", ".join(escape(n) for n in off))
        )
    return '<table role="presentation" cellpadding="0" cellspacing="0" style="border-collapse:collapse;width:100%;">' + rows + "</table>"


def _failed_by_sample(failed, samples):
    """{sample: [rule, ...]} from the failed jobs (the sample is read from the log path)."""
    by = {}
    for job in failed:
        text = " ".join(job["logs"])
        owner = next((s for s in sorted(samples, key=len, reverse=True) if "/{}/".format(s) in text), None)
        by.setdefault(owner or "(unknown sample)", []).append(job)
    return by


def _failed_table(failed, samples):
    by = _failed_by_sample(failed, samples)
    rows = ""
    for sample in sorted(by):
        jobs = by[sample]
        cells = ", ".join(sorted({m.group(1) for j in jobs for m in [re.search(r"(_\d+)\.log$", p) for p in j["logs"]] if m}))
        rules = ", ".join(sorted({j["rule"] for j in jobs}))
        rows += (
            '<tr><td valign="top" style="padding:8px 8px 8px 0;word-break:break-all;"><span style="color:#dc2626;">&#10007;</span>&nbsp; <b style="font-weight:600;color:#111827;">{s}</b>'
            '<div style="font-size:12px;color:#6b7280;margin:2px 0 0 18px;">{r}</div></td>'
            '<td valign="top" style="padding:8px;font-family:{m};font-size:13px;">{c}</td>'
            '<td valign="top" align="right" style="padding:8px 0 8px 8px;color:#b91c1c;font-weight:700;">{n}</td></tr>'.format(
                s=escape(sample), r=escape(rules), m=MONO, c=escape(cells or "&ndash;"), n=len(jobs)
            )
        )
    others = [s for s in samples if s not in by]
    for s in others:
        rows += (
            '<tr style="border-top:1px solid #f3f4f6;"><td valign="top" style="padding:8px 8px 8px 0;word-break:break-all;"><span style="color:#9ca3af;">&ndash;</span>&nbsp; <span style="color:#6b7280;">{}</span>'
            '<div style="font-size:12px;color:#9ca3af;margin:2px 0 0 18px;">no failure, stopped with the run</div></td>'
            '<td valign="top" style="padding:8px;color:#9ca3af;">&ndash;</td><td valign="top" align="right" style="padding:8px 0 8px 8px;color:#9ca3af;">0</td></tr>'.format(escape(s))
        )
    head = (
        '<tr style="color:#6b7280;font-size:12px;text-align:left;border-bottom:1px solid #e5e7eb;"><th style="padding:4px 8px 6px 0;font-weight:600;">Sample</th>'
        '<th style="padding:4px 8px 6px;font-weight:600;">Failed cells</th><th style="padding:4px 0 6px 8px;font-weight:600;text-align:right;">Jobs</th></tr>'
    )
    more = len(failed) - MAX_FAILED_SHOWN
    note = '<div style="font-size:12px;color:#6b7280;margin:8px 0 0;">{} failed jobs in total, the Snakemake log has the full list.</div>'.format(len(failed)) if more > 0 else ""
    return '<table role="presentation" width="100%" cellpadding="0" cellspacing="0" style="border-collapse:collapse;font-size:14px;">' + head + rows + "</table>" + note


def _footer(text):
    return (
        '<tr><td style="padding:14px 28px 20px;font-size:12px;color:#6b7280;border-top:1px solid #f1f2f4;">{} &middot; '
        '<a href="{}" style="color:#2563eb;">documentation</a></td></tr>\n'.format(text, DOCS_URL)
    )


def build_html(status, config, samples_info, container=None, log_text="", start=None, end=None, host=None, run_part=None, snakemake_log=None, note=None):
    """HTML body. ``samples_info`` maps sample -> {"selected", "total"}; ``run_part`` is e.g. ``(1, 2)``."""
    ok = status == "SUCCESS"
    data_location = str(config.get("data_location", ""))
    run = run_name(data_location)
    samples_info = samples_info or {}
    samples = list(samples_info)
    parsed = parse_snakemake_log(log_text or "")
    when_end = end.strftime("%H:%M") if end else "N/A"
    on = " on {}".format(host or parsed["host"]) if (host or parsed["host"]) else ""
    duration = _duration(start, end)

    kept = sum(i.get("selected") or 0 for i in samples_info.values())
    total = sum(i.get("total") or 0 for i in samples_info.values())
    pills = [str(config.get("reference", "N/A"))] + (["part {} of {}".format(*run_part)] if run_part else [])
    rows = _banner(ok, run, ("Finished {}{}" if ok else "Stopped {}{}").format(when_end, on), pills)

    tiles = [(len(samples), "samples", "n", "&#9638;"), (total, "cells", "n", "&#9673;")]
    if ok:
        tiles.append(("{}%".format(int(round(100.0 * kept / total))) if total else "N/A", "{} cells kept".format(kept), "n", "&#10003;"))
    else:
        tiles.append((len(parsed["failed"]), "failed jobs", "bad", "&#10007;"))
    tiles.append((duration or "N/A", "duration" if ok else "before stop", "n", "&#9684;"))
    rows += _tiles(tiles)
    if note:
        rows += _info_bar(escape(note))
    if run_part:
        rows += _info_bar("<b>Part {} of {}.</b> The other assembly of this run is processed separately and reported in its own email.".format(*run_part))

    if ok:
        rows += _section("&#8674;", "Pipeline", _stages(), first=True, pad_top=16)
        sample_rows = [(s, i.get("selected"), i.get("total")) for s, i in samples_info.items()]
        rows += _section("&#9638;", "Cells kept per sample", _sample_rows(sample_rows))
        rows += _section("&#9672;", "Modes", _modes(config, container))
        rows += _section(
            "&#9635;", "Results",
            _mono_box(escape(data_location + "/"), "-webkit-user-select:all;user-select:all;")
            + '<div style="font-size:12px;color:#6b7280;margin:6px 0 0;">Click the path to select it, then copy. Per sample: '
            '<span style="font-family:{};">&lt;sample&gt;/plots/final_results/</span></div>'.format(MONO),
        )
    else:
        failed = parsed["failed"]
        stage = failed_stage(failed[0]["rule"]) if failed else 0
        what = '<div style="font-size:13px;color:#6b7280;margin:8px 0 0;">Failed in rule <span style="font-family:{};color:#111827;word-break:break-all;">{}</span></div>'.format(
            MONO, escape(failed[0]["rule"])
        ) if failed else ""
        if failed or not note:  # an incomplete run (note) names no failing stage
            rows += _section("&#8674;", "Pipeline", _stages(stage) + what, first=True, pad_top=16)
        if failed:
            rows += _section("&#10007;", "Who failed", _failed_table(failed, samples))
            first_log = next((p for j in failed for p in j["logs"]), None)
            tail = tail_of_file(first_log) if first_log else None
            body = ""
            if tail:
                body += (
                    '<div style="font-size:12px;color:#6b7280;margin:0 0 6px;">First failure</div>'
                    '<div style="font-family:{};font-size:13px;line-height:1.5;white-space:pre-wrap;word-break:break-all;background:#111827;color:#e5e7eb;padding:11px 13px;border-radius:6px;border-left:4px solid #ef4444;">{}</div>'.format(
                        MONO, escape("\n".join(tail))
                    )
                )
            if first_log:
                body += '<div style="margin-top:8px;">{}</div>'.format(_mono_box(escape(first_log)))
            if body:
                rows += _section("&#10095;", "Log", body)
        else:
            tail = [l.rstrip() for l in (log_text or "").splitlines() if l.strip()][-20:]
            rows += _section(
                "&#10095;", "Log",
                '<div style="font-size:12px;color:#6b7280;margin:0 0 6px;">No failed job found in the Snakemake log. Last lines:</div>'
                '<div style="font-family:{};font-size:13px;white-space:pre-wrap;word-break:break-all;background:#111827;color:#e5e7eb;padding:11px 13px;border-radius:6px;">{}</div>'.format(MONO, escape("\n".join(tail))),
            )
        rows += _section("&#9672;", "Modes", _modes(config, container))

    timing = "{} to {}".format(start.strftime("%H:%M"), when_end) if start else "ended {}".format(when_end)
    extra = ' &middot; <span style="font-family:{};">{}</span>'.format(MONO, escape(str(snakemake_log))) if (snakemake_log and not ok) else ""
    rows += _footer("MosaiCatcher v{} &middot; {}{}{}".format(escape(str(config.get("version", "?"))), timing, on, extra))
    card = (
        '<table role="presentation" width="620" align="center" cellpadding="0" cellspacing="0" style="max-width:620px;width:100%;margin:0 auto;'
        'border-collapse:separate;font-family:{};font-size:15px;line-height:1.5;color:#1f2937;background:#ffffff;border:1px solid #e5e7eb;border-radius:12px;overflow:hidden;">\n{}</table>\n'.format(FONT, rows)
    )
    head = (
        '<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
        '<meta name="color-scheme" content="light dark"><meta name="supported-color-schemes" content="light dark">'
        "<style>{}</style>".format(dark_css())
    )
    return '<!DOCTYPE html><html><head>{}</head><body style="margin:0;padding:16px 0;background:#e9ebef;">{}</body></html>'.format(head, card)


def _duration(start, end):
    if not (start and end):
        return None
    seconds = int((end - start).total_seconds())
    if seconds < 0:
        return None
    hours, rest = divmod(seconds, 3600)
    minutes, secs = divmod(rest, 60)
    if hours:
        return "{} h {:02d}".format(hours, minutes)
    if minutes:
        return "{} min".format(minutes)
    return "{} s".format(secs)


# ----------------------------------------------------------------- sending
def build_message(subject, sender, to, cc, text_body, html_body):
    msg = MIMEMultipart("alternative")
    msg["Subject"] = subject
    msg["From"] = sender
    msg["To"] = ", ".join(to)
    if cc:
        msg["Cc"] = ", ".join(cc)
    msg.attach(MIMEText(text_body, "plain", "utf-8"))
    msg.attach(MIMEText(html_body, "html", "utf-8"))
    return msg


def send_email(subject, sender, to, cc, text_body, html_body, host="smtp.embl.de", port=25, timeout=30):
    """Send over SMTP; raises on failure so that the caller can fall back to ``mail``."""
    msg = build_message(subject, sender, to, cc, text_body, html_body)
    with smtplib.SMTP(host, port, timeout=timeout) as server:
        server.sendmail(sender, list(to) + list(cc or []), msg.as_string())
