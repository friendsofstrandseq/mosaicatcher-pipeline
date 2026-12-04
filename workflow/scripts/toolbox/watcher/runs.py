"""Run detection and Strand-seq plate classification for the run watcher.

Pure filesystem logic, no Snakemake or CLI dependency, so it can be unit tested.

Two sequencing platforms land in ``{watch_dir}/{year}/``:

* AVITI   ``2026-03-07_AV233002_Hasenfeld_2441597930/Samples/<tech>/<cell>/<cell>_R1.fastq.gz``
* Illumina (Genecore) ``2026-04-13-AAJ2CLFM5/<FC>_..._lane1<plate><PE20|iTRU><idx><nn>_1_sequence.txt.gz``
  plus ``<FC>_lane1.json`` holding the Genecore ``applicationname`` of each library.

Both are symlinked into the pipeline's standard layout
``{dest}/{plate}/fastq/{cell}.{1,2}.fastq.gz``. The pipeline's own genecore mode
is not used: with ashleys enabled (v2.5.1) it appends the run folder to
data_location twice (common.smk and ashleys/common.smk), giving {dest}/{run}/{run}.

Runs carry Strand-seq plates and, sometimes, other assays (SMART-seq, PTA,
sci-L3, AmpliSeq, RNA, bulk libraries). Only Strand-seq plates are kept.
"""

from __future__ import annotations

import importlib.util
import json
import re
from dataclasses import dataclass, field
from pathlib import Path

AVITI = "aviti"
ILLUMINA = "illumina"

AVITI_RUN_RE = re.compile(r"^\d{4}-\d{2}-\d{2}_AV\d+_.+$")
ILLUMINA_RUN_RE = re.compile(r"^\d{4}-\d{2}-\d{2}-[A-Za-z0-9-]+$")

# AVITI bcl-convert places these folders alongside the technician folder under
# Samples/. They contain QC reports and unassigned reads, not sample data.
NON_SAMPLE_SUBDIRS = {"Genecore_QC", "Unassigned"}

# Same pattern as HandleInput.handle_input_data_genecore in workflow/rules/common.smk,
# so plate (group 2) and cell names ({plate}{PE20|iTRU}{idx}{nn}) are those the
# genecore mode used for earlier Illumina runs.
GENECORE_FILE_RE = re.compile(r"(.*_lane1)(.*?)(iTRU|PE20)(.*?)(\d{2})(?:_1_|_2_)")
# Same split applied to the library keys of <FC>_lane1.json (no "_lane1" prefix there).
GENECORE_LIBRARY_RE = re.compile(r"^(.*?)(iTRU|PE20)(.*?)(\d{2})$")

# Plate names of non-Strand-seq assays. A bare "rna" is not used on purpose:
# Strand-seq plates of gRNA-transfected cells are named e.g. "HelagRNA13p1".
# PTA is matched case-sensitively so names like "BJ5TACTRL" are not caught.
EXCLUDED_PLATE_NAME_RE = re.compile(r"(?i:smart|scil3|ampli|rna-?seq)|PTA")
# Genecore applicationname of non-Strand-seq libraries ("AmpliSeq", "RNA-Seq",
# "gRNA-20 bases"...). Strand-seq comes as "Strand-Seq" or "De Novo-Seq".
EXCLUDED_APPLICATION_RE = re.compile(r"(?i)ampli|rna|smart|pta|scil")

# Mouse plates (KPC/CKP PDAC models and organoids, the PDAC652L line). The
# pipeline takes one reference per invocation, so these are run separately.
# KPC is case-sensitive: "SalkPC37" (human IMR90, Salk) must not match.
DEFAULT_MOUSE_PLATE_PATTERN = r"(?i:pdac|ckp|mouse|murine|organoid|652l)|KPC"
DEFAULT_REFERENCE = "hg38"
DEFAULT_MOUSE_REFERENCE = "mm39"

DEFAULT_MIN_LIBS_PER_PLATE = 16


def _load_split_sample_and_index():
    """Load the AVITI cell-folder splitter from reorganise_data (single source of truth).

    Loaded under a private module name so it does not shadow the
    ``reoganise_aviti_data`` module that watcher.py imports from pipeline_dir.
    """
    path = (
        Path(__file__).resolve().parent.parent
        / "reorganise_data"
        / "reoganise_aviti_data.py"
    )
    spec = importlib.util.spec_from_file_location("_watcher_reorganise_aviti", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module._split_sample_and_index


split_sample_and_index = _load_split_sample_and_index()


# ---------------------------------------------------------------------------
# Run folders
# ---------------------------------------------------------------------------
def detect_platform(folder_name: str) -> str | None:
    if AVITI_RUN_RE.match(folder_name):
        return AVITI
    if ILLUMINA_RUN_RE.match(folder_name):
        return ILLUMINA
    return None


@dataclass
class RunInfo:
    """A sequencing run folder.

    AVITI:    2026-03-07_AV233002_Hasenfeld_2441597930 -> run_id 2026-03-07_AV233002
    Illumina: 2026-04-13-AAJ2CLFM5                     -> run_id 2026-04-13-AAJ2CLFM5
    """

    folder_name: str
    source_path: Path
    # Set by assign_run_ids when two folders share the same run_id (see there).
    run_id_override: str | None = None

    def __post_init__(self):
        self.source_path = Path(self.source_path)
        platform = detect_platform(self.folder_name)
        if platform is None:
            raise ValueError(f"Not a sequencing run folder: {self.folder_name}")
        self.platform = platform

    @classmethod
    def from_path(cls, path: Path) -> "RunInfo | None":
        path = Path(path)
        if detect_platform(path.name) is None:
            return None
        return cls(folder_name=path.name, source_path=path)

    @property
    def date(self) -> str:
        return self.folder_name[:10]

    @property
    def base_run_id(self) -> str:
        if self.platform == AVITI:
            return "_".join(self.folder_name.split("_")[:2])
        return self.folder_name

    @property
    def run_id(self) -> str:
        return self.run_id_override or self.base_run_id

    @property
    def user(self) -> str:
        """AVITI: submitter in the folder name (2026-11-30_AV233002_Hasenfeld_26136 -> Hasenfeld)."""
        parts = self.folder_name.split("_")
        return parts[2] if self.platform == AVITI and len(parts) > 3 else ""

    def candidate_ids(self) -> list[str]:
        return [self.base_run_id] + ([f"{self.base_run_id}-{self.user}"] if self.user else [])

    @property
    def samples_dir(self) -> Path:
        """AVITI: technician subfolder under Samples/, ignoring metadata folders."""
        samples_root = self.source_path / "Samples"
        if not samples_root.exists():
            return samples_root
        subdirs = [
            d
            for d in samples_root.iterdir()
            if d.is_dir() and d.name not in NON_SAMPLE_SUBDIRS
        ]
        if len(subdirs) == 1:
            return subdirs[0]
        return samples_root


def assign_run_ids(infos: list[RunInfo], registered: dict[str, str] | None = None) -> list[RunInfo]:
    """Give every folder its own run_id.

    The two sides of an AVITI flow cell are separate folders with the same date and
    instrument (2026-11-30_AV233002_Benito_.. and ..._Hasenfeld_..), so they share the
    base run_id. The folder already registered under the base id (`registered`: run_id ->
    source path) keeps it; if none is, the first by name does; the others get
    `<base>-<User>`, with their own destination folder.
    """
    registered = registered or {}
    groups: dict[str, list[RunInfo]] = {}
    for info in infos:
        groups.setdefault(info.base_run_id, []).append(info)
    for base, group in groups.items():
        if len(group) < 2:
            continue
        keeper = next((i for i in group if registered.get(base) == str(i.source_path)), None)
        if keeper is None and base not in registered:
            keeper = sorted(group, key=lambda i: i.folder_name)[0]
        for info in group:
            if info is not keeper and info.user:
                info.run_id_override = f"{base}-{info.user}"
    return infos


def years_to_scan(since_year: int, current_year: int) -> list[int]:
    return list(range(since_year, current_year + 1))


# ---------------------------------------------------------------------------
# Plates
# ---------------------------------------------------------------------------
def missing_final_results(dest: Path, plates: list[str] | None = None) -> list[str]:
    """Plates of a destination run folder without plots/final_results/{plate}.txt.

    ``plates`` are the requested ones; without them every sub-folder holding
    sequencing input (bam/ or fastq/) is expected to have its target.
    """
    dest = Path(dest)
    if not plates:
        plates = sorted(
            d.name for d in dest.iterdir() if (d / "bam").is_dir() or (d / "fastq").is_dir()
        )
    return [p for p in plates if not (dest / p / "plots" / "final_results" / f"{p}.txt").exists()]


@dataclass
class PlateStats:
    n_libs: int = 0
    n_files: int = 0
    paired: bool = False
    cell_entries: list[str] = field(default_factory=list)  # AVITI cell folders
    applications: set[str] = field(default_factory=set)  # Illumina only
    # Illumina only: (source file name, pipeline FASTQ name)
    links: list[tuple[str, str]] = field(default_factory=list)


def _aviti_plates(info: RunInfo) -> dict[str, PlateStats]:
    plates: dict[str, PlateStats] = {}
    root = info.samples_dir
    if not root.is_dir():
        return plates
    for entry in sorted(root.iterdir()):
        if not entry.is_dir() or entry.name in NON_SAMPLE_SUBDIRS:
            continue
        plate, index = split_sample_and_index(entry.name)
        if index is None or not plate:
            continue
        stats = plates.setdefault(plate, PlateStats())
        fastqs = [f.name for f in entry.iterdir() if f.name.endswith(".fastq.gz")]
        stats.n_libs += 1
        stats.n_files += len(fastqs)
        stats.paired = stats.paired or any("_R2.fastq.gz" in f for f in fastqs)
        stats.cell_entries.append(entry.name)
    return plates


def _illumina_applications(run_dir: Path) -> dict[str, set[str]]:
    """Map plate -> Genecore applicationnames, read from <FC>_lane*.json."""
    apps: dict[str, set[str]] = {}
    for js in sorted(run_dir.glob("*_lane*.json")):
        if js.name.endswith("_clean.json"):
            continue
        try:
            data = json.loads(js.read_text())
            for run in data.get("data", []):
                for lane in run.get("lanes", []):
                    for lib, meta in (lane.get("samples") or {}).items():
                        m = GENECORE_LIBRARY_RE.match(lib)
                        if not m:
                            continue
                        app = (meta or {}).get("applicationname")
                        if app:
                            apps.setdefault(m.group(1), set()).add(app)
        except (OSError, ValueError, AttributeError):
            continue
    return apps


def _illumina_plates(info: RunInfo) -> dict[str, PlateStats]:
    plates: dict[str, PlateStats] = {}
    if not info.source_path.is_dir():
        return plates
    cells: dict[str, set[tuple[str, str]]] = {}
    for f in sorted(p.name for p in info.source_path.iterdir()):
        if not f.endswith(".txt.gz"):
            continue
        m = GENECORE_FILE_RE.search(f)
        if not m:
            continue
        plate = m.group(2)
        stats = plates.setdefault(plate, PlateStats())
        stats.n_files += 1
        read = f[m.end(5) + 1]  # "1" or "2" from the "_1_" / "_2_" that follows
        stats.paired = stats.paired or read == "2"
        cell = f"{plate}{m.group(3)}{m.group(4)}{m.group(5)}"
        stats.links.append((f, f"{cell}.{read}.fastq.gz"))
        cells.setdefault(plate, set()).add((m.group(4), m.group(5)))
    for plate, stats in plates.items():
        stats.n_libs = len(cells[plate])
    for plate, app in _illumina_applications(info.source_path).items():
        if plate in plates:
            plates[plate].applications |= app
    return plates


def list_plates(info: RunInfo) -> dict[str, PlateStats]:
    if info.platform == AVITI:
        return _aviti_plates(info)
    return _illumina_plates(info)


@dataclass
class RunPlan:
    platform: str
    plates: dict[str, PlateStats]
    kept: list[str]
    excluded: dict[str, str]
    paired_end: bool
    references: dict[str, str] = field(default_factory=dict)  # kept plate -> reference

    def reference_groups(self) -> dict[str, list[str]]:
        """Kept plates grouped by reference, in plate order."""
        return group_by_reference(self.kept, self.references)

    def summary(self) -> str:
        kept = ", ".join(
            f"{p} [{self.references[p]}]" if p in self.references else p for p in self.kept
        ) or "-"
        excl = "; ".join(f"{p}: {r}" for p, r in sorted(self.excluded.items())) or "-"
        return f"kept=[{kept}] excluded=[{excl}]"

    def to_json(self) -> str:
        return json.dumps(
            {
                "kept": self.kept,
                "excluded": self.excluded,
                "paired_end": self.paired_end,
                "references": self.references,
                "libs": {p: s.n_libs for p, s in sorted(self.plates.items())},
            }
        )


def exclusion_reason(plate: str, stats: PlateStats, min_libs: int) -> str | None:
    m = EXCLUDED_PLATE_NAME_RE.search(plate)
    if m:
        return f"non-Strand-seq name ({m.group(0)})"
    bad_apps = sorted(a for a in stats.applications if EXCLUDED_APPLICATION_RE.search(a))
    if bad_apps:
        return f"applicationname {', '.join(bad_apps)}"
    if stats.n_libs < min_libs:
        return f"{stats.n_libs} libraries (< {min_libs})"
    return None


def plate_reference(
    plate: str,
    default_reference: str = DEFAULT_REFERENCE,
    mouse_reference: str = DEFAULT_MOUSE_REFERENCE,
    mouse_pattern: str | None = DEFAULT_MOUSE_PLATE_PATTERN,
) -> str:
    if mouse_pattern and re.search(mouse_pattern, plate):
        return mouse_reference
    return default_reference


def group_by_reference(plates: list[str], references: dict[str, str]) -> dict[str, list[str]]:
    groups: dict[str, list[str]] = {}
    for p in plates:
        groups.setdefault(references[p], []).append(p)
    return groups


def classify_run(
    info: RunInfo,
    min_libs: int = DEFAULT_MIN_LIBS_PER_PLATE,
    default_reference: str = DEFAULT_REFERENCE,
    mouse_reference: str = DEFAULT_MOUSE_REFERENCE,
    mouse_pattern: str | None = DEFAULT_MOUSE_PLATE_PATTERN,
) -> RunPlan:
    plates = list_plates(info)
    kept, excluded = [], {}
    for plate, stats in sorted(plates.items()):
        reason = exclusion_reason(plate, stats, min_libs)
        if reason:
            excluded[plate] = reason
        else:
            kept.append(plate)

    paired_end = all(plates[p].paired for p in kept) if kept else True


    references = {
        p: plate_reference(p, default_reference, mouse_reference, mouse_pattern) for p in kept
    }

    return RunPlan(
        platform=info.platform,
        plates=plates,
        kept=kept,
        excluded=excluded,
        paired_end=paired_end,
        references=references,
    )


def run_overrides(
    plan: RunPlan,
    info: RunInfo,
    plates: list[str] | None = None,
    reference: str | None = None,
) -> dict:
    """Pipeline config overrides for one pipeline invocation of this run.

    plates/reference select one reference group (see run_override_groups);
    by default all kept plates and no reference override.
    """
    overrides = {
        "samples_to_process": list(plan.kept if plates is None else plates),
        "paired_end": plan.paired_end,
    }
    if reference is not None:
        overrides["reference"] = reference
    return overrides


def link_illumina_run(info: RunInfo, plan: RunPlan, dest: Path) -> int:
    """Symlink the FASTQs of the kept Illumina plates into {dest}/{plate}/fastq/.

    Idempotent: existing links are replaced. Returns the number of links.
    """
    n = 0
    for plate in plan.kept:
        fastq_dir = Path(dest) / plate / "fastq"
        fastq_dir.mkdir(parents=True, exist_ok=True)
        for src_name, dst_name in plan.plates[plate].links:
            target = fastq_dir / dst_name
            if target.is_symlink() or target.exists():
                target.unlink()
            target.symlink_to(info.source_path / src_name)
            n += 1
    return n


def run_override_groups(plan: RunPlan, info: RunInfo) -> list[dict]:
    """One overrides dict per reference: human plates and mouse plates of a run
    are processed by separate pipeline invocations on the same data_location."""
    groups = [
        run_overrides(plan, info, plates=plates, reference=ref)
        for ref, plates in plan.reference_groups().items()
    ]
    if len(groups) > 1:
        # the notification e-mail of each part says "part i of n"
        for i, group in enumerate(groups, start=1):
            group["email_run_part"] = f"{i}/{len(groups)}"
    return groups
