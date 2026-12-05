"""Fixtures: fake AVITI / Illumina run folders, watcher config, mocked pipeline."""

import json
import sys
from pathlib import Path

import pytest

WATCHER_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(WATCHER_DIR))

import config as config_module  # noqa: E402
from config import PipelineConfig  # noqa: E402


def make_aviti_run(
    year_dir: Path,
    folder: str,
    plates: dict[str, int],
    paired: bool = True,
    tech: str = "Benito",
    index: str = "PE204",
    extra_dirs: tuple[str, ...] = (),
) -> Path:
    """AVITI layout: <run>/Samples/<tech>/<plate><index><nn>/<cell>_R1.fastq.gz."""
    run = year_dir / folder
    samples = run / "Samples" / tech
    samples.mkdir(parents=True)
    (run / "Samples" / "Genecore_QC").mkdir()
    (run / "Samples" / "Unassigned").mkdir()
    (run / "RunManifest.csv").write_text("x")
    for plate, n in plates.items():
        for i in range(1, n + 1):
            cell = f"{plate}{index}{i:02d}"
            d = samples / cell
            d.mkdir()
            (d / f"{cell}_R1.fastq.gz").write_bytes(b"r1")
            if paired:
                (d / f"{cell}_R2.fastq.gz").write_bytes(b"r2")
            (d / f"{cell}_stats.json").write_text("{}")
    for name in extra_dirs:
        d = samples / name
        d.mkdir()
        (d / f"{name}_R1.fastq.gz").write_bytes(b"r1")
    return run


def make_illumina_run(
    year_dir: Path,
    folder: str,
    plates: dict[str, int],
    application: str | dict[str, str] = "De Novo-Seq",
    paired: bool = True,
    index: str = "PE203",
    bulk_files: tuple[str, ...] = (),
) -> Path:
    """Genecore layout: flat <FC>_..._lane1<plate><index><nn>_{1,2}_sequence.txt.gz + lane1.json."""
    run = year_dir / folder
    run.mkdir(parents=True)
    fc = folder.split("-")[-1]
    prefix = f"{fc}_project_26s000417-1-1_Hasenfeld_lane1"
    samples = {}
    for plate, n in plates.items():
        app = application[plate] if isinstance(application, dict) else application
        for i in range(1, n + 1):
            lib = f"{plate}{index}{i:02d}"
            reads = ("1", "2") if paired else ("1",)
            for r in reads:
                f = run / f"{prefix}{lib}_{r}_sequence.txt.gz"
                f.write_bytes(b"x")
                (run / (f.name + ".md5")).write_text("md5")
            samples[lib] = {"applicationname": app, "barcode": "ACGT"}
    for name in bulk_files:
        (run / f"{prefix}{name}_1_sequence.txt.gz").write_bytes(b"x")
    meta = {"data": [{"flowcell": fc, "lanes": [{"lane": 1, "samples": samples}]}]}
    (run / f"{fc}_lane1.json").write_text(json.dumps(meta))
    (run / f"{fc}_lane1_clean.json").write_text("{}")
    return run


@pytest.fixture
def seq_root(tmp_path):
    root = tmp_path / "sequencing"
    (root / "2025").mkdir(parents=True)
    (root / "2026").mkdir(parents=True)
    return root


@pytest.fixture
def pipeline_dir(tmp_path):
    d = tmp_path / "pipeline"
    (d / "config").mkdir(parents=True)
    (d / "config" / "config.yaml").write_text("default_modulo: 96\n")
    (d / "VERSION").write_text("9.9.9\n")
    # Real reorganise script, as the watcher imports it from pipeline_dir.
    reorg = d / "workflow" / "scripts" / "toolbox" / "reorganise_data"
    reorg.mkdir(parents=True)
    src = WATCHER_DIR.parent / "reorganise_data" / "reoganise_aviti_data.py"
    (reorg / "reoganise_aviti_data.py").write_text(src.read_text())
    return d


@pytest.fixture
def cfg(tmp_path, seq_root, pipeline_dir, monkeypatch):
    monkeypatch.setattr(config_module, "_current_year", lambda: 2026)
    return PipelineConfig(
        watch_dir=seq_root,
        dest_base=tmp_path / "dest",
        pipeline_dir=pipeline_dir,
        state_db=tmp_path / "state" / "watcher.db",
        since_year=2025,
    )


@pytest.fixture
def pipeline_calls(monkeypatch):
    """Replace the Snakemake call; record its arguments."""
    calls = []

    def fake_execute(self, data_location, dry_run=False, nolock=False, run_overrides=None):
        calls.append(
            {
                "data_location": data_location,
                "dry_run": dry_run,
                "nolock": nolock,
                "overrides": dict(run_overrides or {}),
            }
        )
        return True

    monkeypatch.setattr(PipelineConfig, "execute_pipeline", fake_execute)
    return calls
