"""Watcher behaviour: multi-year scan, statuses, dry-run isolation, DB, CLI."""

import sqlite3

import pytest
from typer.testing import CliRunner

import config as config_module
import watcher as watcher_module
from conftest import make_aviti_run, make_illumina_run
from watcher import RunWatcher, StateDB, app, dest_state

runner = CliRunner()


def _final(dest, sample):
    d = dest / sample / "plots" / "final_results"
    d.mkdir(parents=True)
    (d / f"{sample}.txt").write_text("")


def _status(db_path, run_id):
    conn = sqlite3.connect(db_path)
    row = conn.execute("SELECT status FROM runs WHERE run_id = ?", (run_id,)).fetchone()
    conn.close()
    return row[0] if row else None


# --- scan -------------------------------------------------------------------


def test_scan_covers_all_years_since_since_year(cfg, seq_root, monkeypatch):
    make_aviti_run(seq_root / "2025", "2025-04-23_AV233002_Benito_2410470138", {"Ap1": 96})
    make_illumina_run(seq_root / "2026", "2026-04-13-AAJ2CLFM5", {"Bp1": 96})
    (seq_root / "2026" / "notes").mkdir()
    w = RunWatcher(cfg)
    assert [r.run_id for r in w.scan_for_new_runs()] == [
        "2025-04-23_AV233002",
        "2026-04-13-AAJ2CLFM5",
    ]


def test_scan_picks_up_new_year_without_restart(cfg, seq_root, monkeypatch):
    w = RunWatcher(cfg)
    assert w.scan_for_new_runs() == []
    (seq_root / "2027").mkdir()
    make_aviti_run(seq_root / "2027", "2027-01-05_AV233002_Benito_1", {"Ap1": 96})
    assert w.scan_for_new_runs() == []  # still 2026
    monkeypatch.setattr(config_module, "_current_year", lambda: 2027)
    assert [r.run_id for r in w.scan_for_new_runs()] == ["2027-01-05_AV233002"]


def test_scan_skips_missing_year_dir(cfg, seq_root):
    cfg.since_year = 2023
    make_aviti_run(seq_root / "2025", "2025-04-23_AV233002_Benito_2410470138", {"Ap1": 96})
    assert len(RunWatcher(cfg).scan_for_new_runs()) == 1


def test_existing_destinations_are_registered_not_launched(cfg, seq_root):
    make_illumina_run(seq_root / "2025", "2025-01-31-HMVHVAFX7", {"Ap1": 96, "Bp1": 96})
    make_illumina_run(seq_root / "2025", "2025-03-07-HMVCHAFX7", {"Cp1": 96, "Dp1": 96})
    make_aviti_run(seq_root / "2025", "2025-04-23_AV233002_Benito_2410470138", {"Ep1": 96})
    _final(cfg.dest_base / "2025-01-31-HMVHVAFX7", "Ap1")
    _final(cfg.dest_base / "2025-01-31-HMVHVAFX7", "Bp1")
    _final(cfg.dest_base / "2025-03-07-HMVCHAFX7", "Cp1")
    (cfg.dest_base / "2025-03-07-HMVCHAFX7" / "Dp1" / "counts").mkdir(parents=True)

    w = RunWatcher(cfg)
    new = w.scan_for_new_runs()
    assert [r.run_id for r in new] == ["2025-04-23_AV233002"]
    assert _status(cfg.state_db, "2025-01-31-HMVHVAFX7") == "completed"
    assert _status(cfg.state_db, "2025-03-07-HMVCHAFX7") == "preexisting"
    # Not rescanned on the next cycle
    assert [r.run_id for r in w.scan_for_new_runs()] == ["2025-04-23_AV233002"]


def test_dest_state(tmp_path):
    dest = tmp_path / "run"
    assert dest_state(dest) == "absent"
    (dest / "config").mkdir(parents=True)
    assert dest_state(dest) == "absent"
    _final(dest, "Ap1")
    (dest / "Bp1").mkdir()
    assert dest_state(dest) == "partial"  # one finished plate is not enough
    _final(dest, "Bp1")
    assert dest_state(dest) == "complete"
    (dest / "Cp1").mkdir()
    (dest / ".watcher_complete").write_text("")
    assert dest_state(dest) == "complete"


# --- processing -------------------------------------------------------------


def test_aviti_run_processed_with_kept_plates_only(cfg, seq_root, pipeline_calls):
    make_aviti_run(
        seq_root / "2025", "2025-08-01_AV233002_Benito_2450528397",
        {"OrlenaRPE1p1": 96, "Tinyp1": 4},
        extra_dirs=("Treated",),
    )
    w = RunWatcher(cfg)
    w.run(once=True)  # first snapshot
    assert pipeline_calls == []
    w.run(once=True)  # stable -> processed
    assert len(pipeline_calls) == 1
    call = pipeline_calls[0]
    dest = cfg.dest_base / "2025-08-01_AV233002"
    assert call["data_location"] == str(dest)
    assert call["dry_run"] is False
    assert call["overrides"] == {
        "samples_to_process": ["OrlenaRPE1p1"],
        "paired_end": True,
        "reference": "hg38",
    }
    assert sorted(p.name for p in dest.iterdir() if not p.name.startswith(".")) == ["OrlenaRPE1p1"]
    assert len(list((dest / "OrlenaRPE1p1" / "fastq").iterdir())) == 192
    assert (dest / ".watcher_complete").exists()
    assert _status(cfg.state_db, "2025-08-01_AV233002") == "completed"


def test_illumina_run_is_symlinked(cfg, seq_root, pipeline_calls):
    make_illumina_run(seq_root / "2026", "2026-04-13-AAJ2CLFM5", {"AliceHelaSupertMNI": 96})
    w = RunWatcher(cfg)
    w.run(once=True)
    w.run(once=True)
    assert len(pipeline_calls) == 1
    call = pipeline_calls[0]
    dest = cfg.dest_base / "2026-04-13-AAJ2CLFM5"
    assert call["data_location"] == str(dest)
    assert call["overrides"] == {
        "samples_to_process": ["AliceHelaSupertMNI"],
        "paired_end": True,
        "reference": "hg38",
    }
    fq = dest / "AliceHelaSupertMNI" / "fastq"
    assert len(list(fq.iterdir())) == 192
    assert (fq / "AliceHelaSupertMNIPE20301.1.fastq.gz").is_symlink()
    assert sorted(p.name for p in dest.iterdir() if not p.name.startswith(".")) == ["AliceHelaSupertMNI"]


def test_run_without_strandseq_plate_is_skipped(cfg, seq_root, pipeline_calls):
    make_illumina_run(
        seq_root / "2026", "2026-11-18-AAJGMV3M5", {}, bulk_files=("parentA", "parentB"),
    )
    make_aviti_run(
        seq_root / "2025", "2025-06-20_AV233002_Benito_2441625301",
        {"mixMCF10ARPE1p1_SMARTStrandSeq": 96},
    )
    w = RunWatcher(cfg)
    w.run(once=True)
    w.run(once=True)
    assert pipeline_calls == []
    assert _status(cfg.state_db, "2026-11-18-AAJGMV3M5") == "skipped"
    assert _status(cfg.state_db, "2025-06-20_AV233002") == "skipped"
    w.run(once=True)  # not retried
    assert pipeline_calls == []




def test_failed_pipeline_is_retried_up_to_cap(cfg, seq_root, monkeypatch):
    calls = []

    def boom(self, data_location, dry_run=False, nolock=False, run_overrides=None):
        calls.append(1)
        raise RuntimeError("At least one job did not complete successfully.")

    monkeypatch.setattr(config_module.PipelineConfig, "execute_pipeline", boom)
    monkeypatch.setattr(RunWatcher, "RETRY_BACKOFF_SECONDS", 0)
    make_aviti_run(seq_root / "2026", "2026-09-08_AV233002_Hasenfeld_1", {"Ap1": 96})
    w = RunWatcher(cfg)
    for _ in range(6):
        w.run(once=True)
    assert len(calls) == RunWatcher.MAX_RETRIES
    assert _status(cfg.state_db, "2026-09-08_AV233002") == "failed"


def test_failed_pipeline_waits_before_retry(cfg, seq_root, monkeypatch):
    """A run that just failed is not relaunched at the next poll (retry backoff)."""
    calls = []

    def boom(self, data_location, dry_run=False, nolock=False, run_overrides=None):
        calls.append(1)
        raise RuntimeError("At least one job did not complete successfully.")

    monkeypatch.setattr(config_module.PipelineConfig, "execute_pipeline", boom)
    make_aviti_run(seq_root / "2026", "2026-09-09_AV233002_Hasenfeld_1", {"Ap1": 96})
    w = RunWatcher(cfg)
    for _ in range(4):
        w.run(once=True)
    assert len(calls) == 1


def test_mixed_run_one_invocation_per_reference(cfg, seq_root, pipeline_calls):
    make_aviti_run(
        seq_root / "2025", "2025-06-30_AV233002_Hasenfeld_2443539844",
        {"PDACCKPhet265Lplate4": 96, "p53KORPE1MNIplate2": 96, "PDACCKPTomato152plate1": 96},
    )
    w = RunWatcher(cfg)
    w.run(once=True)
    w.run(once=True)
    dest = str(cfg.dest_base / "2025-06-30_AV233002")
    assert [(c["data_location"], c["overrides"]["reference"], c["overrides"]["samples_to_process"])
            for c in pipeline_calls] == [
        (dest, "mm39", ["PDACCKPTomato152plate1", "PDACCKPhet265Lplate4"]),
        (dest, "hg38", ["p53KORPE1MNIplate2"]),
    ]
    assert _status(cfg.state_db, "2025-06-30_AV233002") == "completed"


def test_mouse_pattern_can_be_disabled(cfg, seq_root, pipeline_calls):
    cfg.mouse_plate_pattern = ""
    make_aviti_run(seq_root / "2025", "2025-06-30_AV233002_H_1", {"PDAC652l": 96, "RPE1p1": 96})
    w = RunWatcher(cfg)
    w.run(once=True)
    w.run(once=True)
    assert [c["overrides"]["reference"] for c in pipeline_calls] == ["hg38"]


def test_one_reference_failing_fails_the_run(cfg, seq_root, monkeypatch):
    calls = []

    def fail_mm39(self, data_location, dry_run=False, nolock=False, run_overrides=None):
        calls.append(run_overrides["reference"])
        if run_overrides["reference"] == "mm39":
            raise RuntimeError("boom")

    monkeypatch.setattr(config_module.PipelineConfig, "execute_pipeline", fail_mm39)
    make_aviti_run(seq_root / "2026", "2026-08-25_AV233002_H_1", {"CatherinePDAC286Clone2p2": 96, "NikRPE1p1": 96})
    w = RunWatcher(cfg)
    w.run(once=True)
    w.run(once=True)
    assert calls == ["mm39", "hg38"]  # both attempted
    row = StateDB(cfg.state_db).get("2026-08-25_AV233002")
    assert row["status"] == "failed" and row["error"].startswith("[mm39] boom")
    assert not (cfg.dest_base / "2026-08-25_AV233002" / ".watcher_complete").exists()


# --- dry-run ----------------------------------------------------------------


def test_dry_run_has_no_side_effects(cfg, seq_root, tmp_path, pipeline_calls, capsys):
    # Real state: one known run, a heartbeat, an empty destination root.
    real_db = StateDB(cfg.state_db)
    real_db.conn.execute(
        "INSERT INTO runs (run_id, folder_name, source_path, status, detected_at, retry_count) "
        "VALUES ('2026-02-09_AV233002', '2026-02-09_AV233002_Benito_1', '/nowhere', 'failed', 'x', 3)"
    )
    real_db.conn.commit()
    real_db.conn.close()
    db_bytes = cfg.state_db.read_bytes()
    cfg.dest_base.mkdir(parents=True)

    make_aviti_run(seq_root / "2025", "2025-04-23_AV233002_Benito_2410470138", {"Ap1": 96})
    make_illumina_run(seq_root / "2026", "2026-04-13-AAJ2CLFM5", {"Bp1": 96})
    make_illumina_run(seq_root / "2026", "2026-11-18-AAJGMV3M5", {}, bulk_files=("parentA",))
    make_illumina_run(seq_root / "2025", "2025-01-31-HMVHVAFX7", {"Cp1": 96})
    _final(cfg.dest_base / "2025-01-31-HMVHVAFX7", "Cp1")

    dry_dir = tmp_path / "dry"
    w = RunWatcher(cfg, dry_run=True, dry_run_dir=dry_dir)
    w.run(once=True)  # no stability wait in dry-run

    assert cfg.state_db.read_bytes() == db_bytes
    assert sorted(p.name for p in cfg.dest_base.iterdir()) == ["2025-01-31-HMVHVAFX7"]
    assert not (cfg.state_db.parent / "heartbeat").exists()
    assert (dry_dir / "heartbeat").exists()

    assert [c["dry_run"] for c in pipeline_calls] == [True, True]
    assert {c["data_location"] for c in pipeline_calls} == {
        str(dry_dir / "dest" / "2025-04-23_AV233002"),
        str(dry_dir / "dest" / "2026-04-13-AAJ2CLFM5"),
    }
    assert (dry_dir / "dest" / "2025-04-23_AV233002" / "Ap1" / "fastq").is_dir()

    actions = {r["run_id"]: r["action"] for r in w.summary}
    assert actions == {
        "2025-01-31-HMVHVAFX7": "completed",
        "2025-04-23_AV233002": "process",
        "2026-04-13-AAJ2CLFM5": "process",
        "2026-11-18-AAJGMV3M5": "skipped",
    }
    out = capsys.readouterr().out
    assert "DRY-RUN SUMMARY" in out and "2026-04-13-AAJ2CLFM5" in out
    # The copy keeps the real history
    assert _status(dry_dir / "watcher.db", "2026-02-09_AV233002") == "failed"


def test_dry_run_without_existing_db(cfg, seq_root, tmp_path, pipeline_calls):
    w = RunWatcher(cfg, dry_run=True, dry_run_dir=tmp_path / "dry")
    w.run(once=True)
    assert not cfg.state_db.exists()


# --- DB ---------------------------------------------------------------------


def test_old_schema_is_migrated(tmp_path):
    db = tmp_path / "watcher.db"
    conn = sqlite3.connect(db)
    conn.execute(
        """CREATE TABLE runs (run_id TEXT PRIMARY KEY, folder_name TEXT NOT NULL,
        source_path TEXT NOT NULL, dest_path TEXT, status TEXT NOT NULL DEFAULT 'detected',
        detected_at TEXT NOT NULL, completed_at TEXT, error TEXT, retry_count INTEGER DEFAULT 0,
        snapshot TEXT, mosaicatcher_version TEXT, snakemake_version TEXT)"""
    )
    conn.execute(
        "INSERT INTO runs (run_id, folder_name, source_path, status, detected_at) "
        "VALUES ('2026-01-21_AV233002', 'f', '/s', 'completed', 'x')"
    )
    conn.commit()
    conn.close()
    s = StateDB(db)
    cols = {r["name"] for r in s.conn.execute("PRAGMA table_info(runs)")}
    assert {"platform", "plates", "note"} <= cols
    assert s.get("2026-01-21_AV233002")["status"] == "completed"


def test_heartbeat_thread_touches_file(cfg):
    w = RunWatcher(cfg)
    stop = w._start_heartbeat_thread(interval=0.05)
    try:
        import time

        for _ in range(100):
            if w.heartbeat_path.exists():
                break
            time.sleep(0.01)
    finally:
        stop.set()
    assert w.heartbeat_path.exists()


# --- CLI: mark / rerun / status ---------------------------------------------


def _seed(cfg, run_id, folder, source, status="failed"):
    db = StateDB(cfg.state_db)
    db.conn.execute(
        "INSERT INTO runs (run_id, folder_name, source_path, status, detected_at, retry_count) "
        "VALUES (?, ?, ?, ?, 'x', 3)",
        (run_id, folder, str(source), status),
    )
    db.conn.commit()


def test_mark_completed_writes_marker(cfg):
    _seed(cfg, "2026-02-09_AV233002", "2026-02-09_AV233002_Benito_1", "/s")
    (cfg.dest_base / "2026-02-09_AV233002").mkdir(parents=True)
    res = runner.invoke(
        app,
        ["mark", "2026-02-09_AV233002", "--status", "completed",
         "--state-db", str(cfg.state_db), "--dest-base", str(cfg.dest_base)],
    )
    assert res.exit_code == 0, res.output
    assert _status(cfg.state_db, "2026-02-09_AV233002") == "completed"
    assert (cfg.dest_base / "2026-02-09_AV233002" / ".watcher_complete").exists()


def test_mark_rejects_unknown_run_and_status(cfg):
    _seed(cfg, "2026-05-29_AV233002", "f", "/s")
    res = runner.invoke(app, ["mark", "nope", "--status", "skipped", "--state-db", str(cfg.state_db)])
    assert res.exit_code == 1
    res = runner.invoke(app, ["mark", "2026-05-29_AV233002", "--status", "done", "--state-db", str(cfg.state_db)])
    assert res.exit_code == 1
    res = runner.invoke(
        app,
        ["mark", "2026-05-29_AV233002", "--status", "skipped", "--note", "no Strand-seq plate",
         "--state-db", str(cfg.state_db)],
    )
    assert res.exit_code == 0
    assert StateDB(cfg.state_db).get("2026-05-29_AV233002")["note"] == "no Strand-seq plate"


def _rerun_args(cfg, data_location, *extra):
    return [
        "rerun", str(data_location),
        "--state-db", str(cfg.state_db),
        "--watch-dir", str(cfg.watch_dir),
        "--pipeline-dir", str(cfg.pipeline_dir),
        "--since-year", "2025",
        *extra,
    ]


def test_rerun_single_end_run_sets_paired_end_and_completes(cfg, seq_root, pipeline_calls):
    run = make_aviti_run(
        seq_root / "2026", "2026-07-13_AV233002_Benito_2545418691",
        {"AliceHeLaSuperTMNIp1": 96, "HeLaSuperTBIBR4WMNIp1": 96}, paired=False,
    )
    _seed(cfg, "2026-07-13_AV233002", run.name, run)
    dest = cfg.dest_base / "2026-07-13_AV233002"
    for s in ("AliceHeLaSuperTMNIp1", "HeLaSuperTBIBR4WMNIp1", "config"):
        (dest / s).mkdir(parents=True)

    res = runner.invoke(app, _rerun_args(cfg, dest))
    assert res.exit_code == 0, res.output
    ov = pipeline_calls[0]["overrides"]
    assert ov["paired_end"] is False
    assert ov["samples_to_process"] == ["AliceHeLaSuperTMNIp1", "HeLaSuperTBIBR4WMNIp1"]
    assert ov["reference"] == "hg38"
    assert _status(cfg.state_db, "2026-07-13_AV233002") == "completed"
    assert (dest / ".watcher_complete").exists()


def test_rerun_dry_run_does_not_touch_db(cfg, seq_root, pipeline_calls):
    run = make_aviti_run(seq_root / "2026", "2026-07-13_AV233002_Benito_1", {"Ap1": 96})
    _seed(cfg, "2026-07-13_AV233002", run.name, run)
    dest = cfg.dest_base / "2026-07-13_AV233002"
    (dest / "Ap1").mkdir(parents=True)
    res = runner.invoke(app, _rerun_args(cfg, dest, "--dry-run"))
    assert res.exit_code == 0, res.output
    assert pipeline_calls[0]["dry_run"] is True
    assert _status(cfg.state_db, "2026-07-13_AV233002") == "failed"
    assert not (dest / ".watcher_complete").exists()


def test_rerun_illumina_finds_source(cfg, seq_root, pipeline_calls):
    make_illumina_run(seq_root / "2026", "2026-04-13-AAJ2CLFM5", {"AliceHelaSupertMNI": 96, "Tinyp1": 4})
    dest = cfg.dest_base / "2026-04-13-AAJ2CLFM5"
    (dest / "AliceHelaSupertMNI" / "fastq").mkdir(parents=True)
    res = runner.invoke(app, _rerun_args(cfg, dest, "--config", "MultiQC=True"))
    assert res.exit_code == 0, res.output
    ov = pipeline_calls[0]["overrides"]
    assert "genecore" not in ov
    assert ov["samples_to_process"] == ["AliceHelaSupertMNI"]
    assert ov["reference"] == "hg38" and ov["MultiQC"] is True


def test_rerun_cli_config_wins_and_samples_skip_db_update(cfg, seq_root, pipeline_calls):
    run = make_aviti_run(seq_root / "2026", "2026-08-25_AV233002_Hasenfeld_1", {"Ap1": 96, "Bp1": 96})
    _seed(cfg, "2026-08-25_AV233002", run.name, run)
    dest = cfg.dest_base / "2026-08-25_AV233002"
    for s in ("Ap1", "Bp1"):
        (dest / s).mkdir(parents=True)
    res = runner.invoke(
        app, _rerun_args(cfg, dest, "--samples", "Bp1", "--config", "reference=mm39",
                         "--config", "paired_end=False"),
    )
    assert res.exit_code == 0, res.output
    ov = pipeline_calls[0]["overrides"]
    assert ov["samples_to_process"] == ["Bp1"]
    assert ov["reference"] == "mm39"
    assert ov["paired_end"] is False
    assert _status(cfg.state_db, "2026-08-25_AV233002") == "failed"  # partial rerun


def test_status_command(cfg):
    _seed(cfg, "2026-02-09_AV233002", "f", "/s")
    res = runner.invoke(app, ["status", "--state-db", str(cfg.state_db)])
    assert res.exit_code == 0
    assert "2026-02-09_AV233002" in res.output


def test_rerun_mixed_run_splits_references(cfg, seq_root, pipeline_calls):
    run = make_aviti_run(seq_root / "2026", "2026-08-25_AV233002_H_1", {"CatherinePDAC286Clone2p2": 96, "NikRPE1p1": 96})
    _seed(cfg, "2026-08-25_AV233002", run.name, run)
    dest = cfg.dest_base / "2026-08-25_AV233002"
    for s in ("CatherinePDAC286Clone2p2", "NikRPE1p1"):
        (dest / s).mkdir(parents=True)
    res = runner.invoke(app, _rerun_args(cfg, dest, "--dry-run"))
    assert res.exit_code == 0, res.output
    assert [(c["overrides"]["reference"], c["overrides"]["samples_to_process"]) for c in pipeline_calls] == [
        ("mm39", ["CatherinePDAC286Clone2p2"]),
        ("hg38", ["NikRPE1p1"]),
    ]


def test_rerun_explicit_reference_is_not_split(cfg, seq_root, pipeline_calls):
    run = make_aviti_run(seq_root / "2026", "2026-08-25_AV233002_H_1", {"CatherinePDAC286Clone2p2": 96, "NikRPE1p1": 96})
    _seed(cfg, "2026-08-25_AV233002", run.name, run)
    dest = cfg.dest_base / "2026-08-25_AV233002"
    for s in ("CatherinePDAC286Clone2p2", "NikRPE1p1"):
        (dest / s).mkdir(parents=True)
    res = runner.invoke(app, _rerun_args(cfg, dest, "--config", "reference=hg38", "--dry-run"))
    assert res.exit_code == 0, res.output
    assert len(pipeline_calls) == 1
    assert pipeline_calls[0]["overrides"]["reference"] == "hg38"
