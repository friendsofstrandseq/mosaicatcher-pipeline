"""Start banner and help text of the MosaiCatcher pipeline.

Two entry points, both used from workflow/rules/common.smk:

* ``pipeline_aesthetic_start(config, samples=..., container=...)`` prints a
  short header and a compact table describing the run (``onstart``).
* ``argparse_help(config)`` prints the list of configuration options
  (``--config list_commands=True``).

The text is built by pure functions (``render_banner``, ``format_help``) so it
can be tested; colours are only added when ``color=True`` (the entry points
enable them only when the output is a terminal). The ashleys-qc banner shares
this module (see workflow/scripts/ashleys/utils/pipeline_aesthetic_start_ashleys.py).
"""

import os
import shutil
import sys
import textwrap
from pathlib import Path

DOCS_URL = "https://friendsofstrandseq.github.io/mosaicatcher-docs/"
# workflow/scripts/utils/<this file> -> repository root
REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_METADATA = REPO_ROOT / "config" / "config_metadata.yaml"

# Modules shown on the "Modules" line when switched on in the configuration.
MODULE_FLAGS = [
    ("multistep_normalisation", "multistep normalisation"),
    ("hgsvc_based_normalized_counts", "HGSVC counts normalisation"),
    ("blacklist_regions", "blacklisted regions"),
    ("MultiQC", "MultiQC"),
    ("scNOVA", "scNOVA"),
    ("arbigent", "ArbiGent"),
    ("breakpointR", "breakpointR"),
    ("whatshap_only", "WhatsHap only"),
    ("genome_browsing_files_generation", "genome browser files"),
]

# Logo of the original banner (4 lines); shown above the title for MosaiCatcher.
LOGO = r"""
 __  __              _  ___      _      _
|  \/  |___ ___ __ _(_)/ __|__ _| |_ __| |_  ___ _ _
| |\/| / _ (_-</ _` | | (__/ _` |  _/ _| ' \/ -_) '_|
|_|  |_\___/__/\__,_|_|\___\__,_|\__\__|_||_\___|_|
""".strip("\n").splitlines()
LOGO_WIDTH = max(len(l) for l in LOGO)

CATEGORY_ORDER = [
    "I/O",
    "Reference genome",
    "Data processing",
    "Quality Control",
    "Counts",
    "Normalisation",
    "Downstream",
    "Others",
]


# ---------------------------------------------------------------- helpers
class Style:
    """ANSI styling that degrades to plain text. Only colours readable on both
    dark and light terminals are used (no black, no dark blue)."""

    CODES = {"bold": "1", "cyan": "36", "green": "32", "yellow": "33", "red": "31"}

    def __init__(self, enabled=False):
        self.enabled = enabled

    def __call__(self, text, *styles):
        if not self.enabled or not styles:
            return text
        codes = ";".join(self.CODES[s] for s in styles)
        return f"\033[{codes}m{text}\033[0m"


def use_color(stream=None):
    """Colours only on a real terminal; honour NO_COLOR and TERM=dumb."""
    stream = stream if stream is not None else sys.stdout
    if os.environ.get("NO_COLOR") or os.environ.get("TERM") == "dumb":
        return False
    try:
        return bool(stream.isatty())
    except Exception:
        return False


def terminal_width(default=100, maximum=110, minimum=60):
    width = shutil.get_terminal_size(fallback=(default, 24)).columns
    return max(minimum, min(width, maximum))


def get_version(config):
    version = (config or {}).get("version")
    if version:
        return str(version)
    try:
        return (REPO_ROOT / "VERSION").read_text().strip()
    except OSError:
        return "unknown"


def short_container(container):
    """docker://ghcr.io/org/image:tag -> ghcr.io/org/image:tag"""
    if not container:
        return None
    return str(container).replace("docker://", "", 1)


def _wrap(text, width, indent):
    return textwrap.wrap(
        str(text),
        width=width,
        initial_indent=indent,
        subsequent_indent=indent,
        break_long_words=False,
        break_on_hyphens=False,
    ) or [indent.rstrip()]


# ----------------------------------------------------------------- banner
def _chromosomes_text(config):
    try:
        meta = config["references_data"][config["reference"]]
    except (KeyError, TypeError):
        return None
    chroms = config.get("chromosomes") or meta.get("chromosomes") or []
    if chroms == meta.get("chromosomes") and meta.get("chromosome_pattern"):
        text = meta["chromosome_pattern"]
    else:
        text = ",".join(chroms)
    excluded = config.get("chromosomes_to_exclude") or []
    if excluded:
        text += f"; excluded: {','.join(excluded)}"
    return text


def banner_rows(config, samples=None):
    """Rows of the start table: list of (label, [lines])."""
    data_location = str(config.get("data_location", ""))
    rows = []

    inp = [data_location]
    if config.get("genecore") is True:
        inp.append(f"Genecore folder: {config.get('genecore_date_folder')}")
    rows.append(("Input", inp))

    if samples:
        total = sum(n for n in samples.values() if isinstance(n, int))
        lines = [f"{len(samples)} ({total} cells)"]
        lines += [f"{name}: {n} cells" for name, n in samples.items()]
        rows.append(("Samples", lines))
    else:
        rows.append(("Samples", ["not listed"]))

    ref = str(config.get("reference", "N/A"))
    chroms = _chromosomes_text(config)
    rows.append(("Reference", [f"{ref} ({chroms})" if chroms else ref]))

    rows.append(("Paired-end", ["yes" if config.get("paired_end") else "no"]))

    if config.get("ashleys_pipeline") is True:
        stop = ", stops after cell selection" if config.get("ashleys_pipeline_only") else ""
        ash = f"on (FASTQ to BAM, cell QC{stop})"
    else:
        legacy = ", legacy bam/selected layout" if config.get("input_bam_legacy") else ""
        ash = f"off (BAM input{legacy})"
    rows.append(("Ashleys", [ash]))

    modules = [label for key, label in MODULE_FLAGS if config.get(key) is True]
    if config.get("window"):
        modules.append(f"window {config['window']} bp")
    rows.append(("Modules", [", ".join(modules) if modules else "default"]))

    rows.append(("Output", [f"{data_location}/<sample>/ (final results in plots/final_results/)"]))
    return rows


def render_banner(config, samples=None, container=None, name="MosaiCatcher", width=100, color=False, logo=True):
    """Return the start banner as a string (no trailing newline).

    The ASCII logo is added for MosaiCatcher when the terminal is wide enough."""
    st = Style(color)
    out = []
    if logo and name == "MosaiCatcher" and width >= LOGO_WIDTH + 2:
        out += [st(line, "yellow") for line in LOGO] + [""]
    out.append(st(f"{name} v{get_version(config)}", "bold", "green"))
    image = short_container(container)
    if image:
        out.append(f"container: {image}")
    out.append("")

    label_w = 12
    for label, lines in banner_rows(config, samples):
        indent = " " * (2 + label_w)
        first = True
        for line in lines:
            wrapped = _wrap(line, width - len(indent), "")
            for i, piece in enumerate(wrapped):
                if first and i == 0:
                    out.append("  " + st(f"{label:<{label_w}}", "cyan") + piece)
                else:
                    out.append(indent + piece)
            first = False
    out.append("")
    out.append(f"Documentation: {DOCS_URL}")
    out.append("All options:   snakemake ... --config list_commands=True")
    return "\n".join(out)


def pipeline_aesthetic_start(config, samples=None, container=None, name="MosaiCatcher", width=None, stream=None):
    """Print the start banner. ``samples`` maps sample name to its number of cells."""
    stream = stream if stream is not None else sys.stdout
    text = render_banner(
        config,
        samples=samples,
        container=container,
        name=name,
        width=width or terminal_width(),
        color=use_color(stream),
    )
    print(text + "\n", file=stream)


# ------------------------------------------------------------------- help
USAGE_EXAMPLES = [
    (
        "BAM input",
        [
            "snakemake --cores 8 --sdm conda --configfile config/config.yaml \\",
            "    --config data_location=/path/to/run reference=hg38",
        ],
    ),
    (
        "FASTQ input (ashleys-qc: alignment, cell QC, then SV calling)",
        [
            "snakemake --cores 8 --sdm conda --configfile config/config.yaml \\",
            "    --config data_location=/path/to/run ashleys_pipeline=True",
        ],
    ),
    (
        "HPC (Slurm) with an e-mail notification at the end",
        [
            "snakemake --profile workflow/snakemake_profiles/HPC/slurm_EMBL \\",
            "    --configfile config/config.yaml \\",
            "    --config data_location=/path/to/run email=you@example.org",
        ],
    ),
]


def _category_rank(category):
    if category in CATEGORY_ORDER:
        return (CATEGORY_ORDER.index(category), "")
    return (len(CATEGORY_ORDER), category)


def format_help(config_metadata, version, width=100, color=False):
    """Return the help text for ``--config list_commands=True``."""
    st = Style(color)
    out = [
        st(f"MosaiCatcher v{version} - configuration options", "bold", "green"),
        "",
        "Options are given on the command line with --config key=value, or in a",
        "configuration file passed with --configfile (default: config/config.yaml).",
        '"required" options must be present in the configuration; the default value',
        "shown is the one set in config/config.yaml.",
        "",
        st("Examples", "bold", "cyan"),
    ]
    for title, lines in USAGE_EXAMPLES:
        out.append(f"  # {title}")
        out += [f"  {line}" for line in lines]
        out.append("")
    out.append(f"Documentation: {DOCS_URL}")

    # group by category, required options first, file order otherwise
    groups = {}
    for key, meta in config_metadata.items():
        groups.setdefault(str(meta.get("category", "Others")), []).append((key, meta))
    for category in sorted(groups, key=_category_rank):
        out += ["", st(category, "bold", "cyan"), ""]
        options = sorted(groups[category], key=lambda kv: not kv[1].get("required", False))
        for key, meta in options:
            required = "required" if meta.get("required") else "optional"
            default = meta.get("default", "")
            default = '""' if default in ("", None) else default
            head = f"  {st(key, 'bold')}   {meta.get('type', '?')}, {required}   default: {default}"
            plain_head = f"  {key}   {meta.get('type', '?')}, {required}   default: {default}"
            if len(plain_head) <= width:
                out.append(head)
            else:
                out.append(f"  {st(key, 'bold')}   {meta.get('type', '?')}, {required}")
                out += _wrap(f"default: {default}", width - 6, "      ")
            desc = str(meta.get("desc") or "").strip()
            if desc:
                out += _wrap(desc, width - 6, "      ")
    return "\n".join(out)


def argparse_help(config, width=None, stream=None, metadata_path=None):
    """Print the option list. The metadata file is found relative to this
    script, not to the current directory."""
    import yaml

    stream = stream if stream is not None else sys.stdout
    with open(metadata_path or DEFAULT_METADATA, "r") as f:
        config_metadata = yaml.safe_load(f)
    text = format_help(
        config_metadata,
        version=get_version(config),
        width=width or terminal_width(),
        color=use_color(stream),
    )
    print(text + "\n", file=stream)
