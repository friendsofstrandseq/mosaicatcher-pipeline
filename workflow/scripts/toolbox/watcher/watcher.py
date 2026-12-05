"""Sequencing run watcher for the MosaiCatcher pipeline (AVITI + Illumina).

Monitors {watch_dir}/{year}/ for every year since --since-year, detects run
completion via dual-snapshot stability, keeps only the Strand-seq plates of each
run, and launches MosaiCatcher in-process through Snakemake's command-line front
end (the profile is read exactly as by `snakemake --profile`, see config.py):

* AVITI runs: FASTQs are symlinked into {dest_base}/{run_id}/{plate}/fastq/.
* Illumina (Genecore) runs: FASTQs are symlinked the same way into
  {dest_base}/{run folder}/{plate}/fastq/ (the pipeline's genecore mode is not
  used, see runs.py).

Usage:
    # Continuous watcher (in screen/tmux):
    python watcher.py watch --since-year 2025 --poll-interval 300

    # Side-effect-free check of what would happen (Snakemake dry-run, copy of the DB):
    python watcher.py watch --since-year 2025 --once --dry-run

    # Show status of tracked runs:
    python watcher.py status
"""

import json
import logging
import os
import sqlite3
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from logging.handlers import RotatingFileHandler
from pathlib import Path

# Before anything imports numpy (Snakemake does): OpenBLAS would otherwise start
# one idle thread per core of the login node (~130 per process), against a
# per-user limit of 1000 tasks. Snakemake still sets the thread count per job.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from config import PipelineConfig
from runs import (
    ILLUMINA,
    RunInfo,
    group_by_reference,
    link_illumina_run,
    plate_reference,
    assign_run_ids,
    run_override_groups,
    run_overrides,
)

logger = logging.getLogger("run_watcher")

# Heartbeat file touched on every watcher loop iteration and by a background
# thread. An external monitor (heartbeat_monitor.py) reads its mtime to detect
# a dead watcher.
HEARTBEAT_FILENAME = "heartbeat"
HEARTBEAT_INTERVAL = 300  # seconds

# Statuses:
#   detected -> stable -> reorganized -> running -> completed | failed
#   skipped      no Strand-seq plate in the run (never launched)
#   preexisting  destination already existed, incomplete, not in the DB (never launched)
#   dry_run_ok   only in the DB copy used by --dry-run
STATUSES_FOR_MARK = ("completed", "skipped", "preexisting", "failed")

# Sub-directories of a destination run folder that are not samples.
_NON_SAMPLE_DEST_DIRS = {"log", "config"}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _coerce_config_value(raw: str):
    """Coerce CLI override strings to Python types so `is True`/`is False` checks pass."""
    s = raw.strip()
    low = s.lower()
    if low == "true":
        return True
    if low == "false":
        return False
    if low in ("none", "null"):
        return None
    try:
        return int(s)
    except ValueError:
        pass
    try:
        return float(s)
    except ValueError:
        pass
    return s


# ---------------------------------------------------------------------------
# State database
# ---------------------------------------------------------------------------
class StateDB:
    """SQLite run state. Opening it creates/migrates the schema, nothing else."""

    _EXTRA_COLUMNS = {"platform": "TEXT", "plates": "TEXT", "note": "TEXT", "failed_at": "TEXT"}

    def __init__(self, path: Path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        # Parallel runs update their own rows from worker threads; the lock serialises them.
        self.conn = sqlite3.connect(str(self.path), check_same_thread=False)
        self.conn.row_factory = sqlite3.Row
        self.lock = threading.RLock()
        self.conn.execute(
            """
            CREATE TABLE IF NOT EXISTS runs (
                run_id TEXT PRIMARY KEY,
                folder_name TEXT NOT NULL,
                source_path TEXT NOT NULL,
                dest_path TEXT,
                status TEXT NOT NULL DEFAULT 'detected',
                detected_at TEXT NOT NULL,
                completed_at TEXT,
                error TEXT,
                retry_count INTEGER DEFAULT 0,
                snapshot TEXT,
                mosaicatcher_version TEXT,
                snakemake_version TEXT
            )
            """
        )
        existing = {r["name"] for r in self.conn.execute("PRAGMA table_info(runs)")}
        for col, typ in self._EXTRA_COLUMNS.items():
            if col not in existing:
                self.conn.execute(f"ALTER TABLE runs ADD COLUMN {col} {typ}")
        self.conn.commit()

    @staticmethod
    def copy_readonly(src: Path, dst: Path):
        """Copy a state DB without ever opening the source for writing."""
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.exists():
            dst.unlink()
        if not Path(src).exists():
            return
        src_conn = sqlite3.connect(f"file:{src}?mode=ro", uri=True)
        dst_conn = sqlite3.connect(str(dst))
        try:
            src_conn.backup(dst_conn)
        finally:
            src_conn.close()
            dst_conn.close()

    def query(self, sql: str, params=()):
        with self.lock:
            return self.conn.execute(sql, params).fetchall()

    def get(self, run_id: str):
        with self.lock:
            return self.conn.execute(
                "SELECT * FROM runs WHERE run_id = ?", (run_id,)
            ).fetchone()

    def known_run_ids(self) -> set[str]:
        with self.lock:
            return {r["run_id"] for r in self.conn.execute("SELECT run_id FROM runs")}

    def insert(self, info: RunInfo, status: str, **kwargs):
        cols = {
            "run_id": info.run_id,
            "folder_name": info.folder_name,
            "source_path": str(info.source_path),
            "platform": info.platform,
            "status": status,
            "detected_at": _now(),
            **kwargs,
        }
        names = ", ".join(cols)
        marks = ", ".join("?" for _ in cols)
        with self.lock:
            self.conn.execute(
                f"INSERT OR IGNORE INTO runs ({names}) VALUES ({marks})",
                list(cols.values()),
            )
            self.conn.commit()

    def set_status(self, run_id: str, status: str, **kwargs):
        sets = ", ".join(f"{k} = ?" for k in ["status", *kwargs.keys()])
        vals = [status, *kwargs.values(), run_id]
        with self.lock:
            self.conn.execute(f"UPDATE runs SET {sets} WHERE run_id = ?", vals)
            self.conn.commit()
        logger.info("Run %s -> %s", run_id, status)


def write_complete_marker(dest: Path, run_id: str, completed_at: str):
    (Path(dest) / ".watcher_complete").write_text(
        f"run_id={run_id}\ncompleted_at={completed_at}\n"
    )


def dest_state(dest: Path) -> str:
    """'absent' | 'complete' | 'partial' for a destination run folder.

    complete: .watcher_complete marker, or every sample folder has its
    plots/final_results/{sample}.txt target. A folder without sample
    sub-folders counts as absent (nothing was produced).
    """
    dest = Path(dest)
    if not dest.is_dir():
        return "absent"
    if (dest / ".watcher_complete").exists():
        return "complete"
    samples = [
        d
        for d in dest.iterdir()
        if d.is_dir() and d.name not in _NON_SAMPLE_DEST_DIRS and not d.name.startswith(".")
    ]
    if not samples:
        return "absent"
    if all((d / "plots" / "final_results" / f"{d.name}.txt").exists() for d in samples):
        return "complete"
    return "partial"


def _dest_samples(dest: Path) -> list[str]:
    """Sample folders of a destination run folder."""
    return sorted(
        d.name
        for d in Path(dest).iterdir()
        if d.is_dir() and d.name not in _NON_SAMPLE_DEST_DIRS and not d.name.startswith(".")
    )


def find_run_source(config: PipelineConfig, run_id: str) -> RunInfo | None:
    """Locate the sequencing folder of a run_id under watch_dir/{years}."""
    for year in reversed(config.years_to_scan()):
        year_dir = config.watch_dir / str(year)
        if not year_dir.is_dir():
            continue
        for entry in year_dir.iterdir():
            info = RunInfo.from_path(entry)
            if info is not None and run_id in info.candidate_ids() and entry.is_dir():
                return info
    return None


# ---------------------------------------------------------------------------
# RunWatcher
# ---------------------------------------------------------------------------
class RunWatcher:
    """Watches for new sequencing runs and launches the pipeline.

    With dry_run=True nothing outside dry_run_dir is written: the state DB is a
    read-only copy, reorganised data and pipeline config go to dry_run_dir/dest,
    the stability wait is skipped and Snakemake runs with the dryrun executor.
    Completion checks still read the real dest_base.
    """

    MAX_RETRIES = 3
    # Wait before retrying a failed run: 1 h, then 2 h (MAX_RETRIES = 3 attempts in
    # total). A run that fails for a systematic reason (bad partition, broken
    # environment, ...) used to be relaunched at the next poll; on 2026-11-23 three
    # back-to-back launches of the same run submitted 8,622 jobs that all failed
    # within 85 min.
    RETRY_BACKOFF_SECONDS = 3600

    def __init__(
        self,
        config: PipelineConfig,
        dry_run: bool = False,
        dry_run_dir: Path | None = None,
    ):
        self.config = config
        self.dry_run = dry_run
        self._snapshots: dict[str, tuple[int, int]] = {}  # folder -> (count, bytes)
        self.summary: list[dict] = []
        self._active: set[str] = set()  # runs being processed (parallel mode)
        self._active_lock = threading.Lock()
        self._children: set[subprocess.Popen] = set()  # pipeline subprocesses (parallel mode)
        self._pool: ThreadPoolExecutor | None = None

        if dry_run:
            if dry_run_dir is None:
                raise ValueError("dry_run requires dry_run_dir")
            self.state_dir = Path(dry_run_dir)
            db_path = self.state_dir / "watcher.db"
            StateDB.copy_readonly(config.state_db, db_path)
            self.output_base = self.state_dir / "dest"
        else:
            self.state_dir = config.state_db.parent
            db_path = config.state_db
            self.output_base = config.dest_base

        self.db = StateDB(db_path)
        self._recover_stale_runs()

    # --- Database -----------------------------------------------------------

    @property
    def _conn(self):
        return self.db.conn

    def _recover_stale_runs(self):
        """Reset runs stuck in transient states (running/stable/reorganized) from a previous crash."""
        stale = self._conn.execute(
            "SELECT run_id, status FROM runs WHERE status IN ('running', 'stable', 'reorganized')"
        ).fetchall()
        for row in stale:
            run_id, status = row["run_id"], row["status"]
            if self._dest_already_complete(run_id):
                logger.info(
                    "Recovering %s: was '%s' but completed on disk — marking completed",
                    run_id, status,
                )
                self._conn.execute(
                    "UPDATE runs SET status = 'completed', completed_at = ? WHERE run_id = ?",
                    (_now(), run_id),
                )
            else:
                logger.info(
                    "Recovering %s: was '%s' — resetting to 'detected' for retry",
                    run_id, status,
                )
                self._conn.execute(
                    "UPDATE runs SET status = 'detected' WHERE run_id = ?", (run_id,)
                )
        if stale:
            self._conn.commit()

    def _set_status(self, run_id: str, status: str, **kwargs):
        self.db.set_status(run_id, status, **kwargs)

    def _get_status(self, run_id: str) -> str | None:
        row = self.db.get(run_id)
        return row["status"] if row else None

    def _known_run_ids(self) -> set[str]:
        return self.db.known_run_ids()

    def _record(self, info: RunInfo, action: str, plan=None, detail: str = ""):
        self.summary.append(
            {
                "run_id": info.run_id,
                "platform": info.platform,
                "action": action,
                "kept": list(plan.kept) if plan else [],
                "references": dict(plan.references) if plan else {},
                "excluded": dict(plan.excluded) if plan else {},
                "paired_end": plan.paired_end if plan and plan.kept else None,
                "detail": detail,
            }
        )

    # --- Heartbeat ----------------------------------------------------------

    @property
    def heartbeat_path(self) -> Path:
        return self.state_dir / HEARTBEAT_FILENAME

    def _touch_heartbeat(self):
        """Update mtime of the heartbeat file. Read by the external monitor."""
        hb = self.heartbeat_path
        hb.parent.mkdir(parents=True, exist_ok=True)
        hb.touch(exist_ok=True)
        os.utime(hb, None)

    def _start_heartbeat_thread(self, interval: int = HEARTBEAT_INTERVAL):
        """Keep the heartbeat fresh while a pipeline run blocks the main loop.

        A run can take days; without this the monitor would report a dead watcher.
        """
        stop = threading.Event()

        def beat():
            while not stop.wait(interval):
                try:
                    self._touch_heartbeat()
                except Exception:
                    logger.exception("Failed to write heartbeat")

        threading.Thread(target=beat, name="heartbeat", daemon=True).start()
        return stop

    # --- Snapshot helpers ---------------------------------------------------

    @staticmethod
    def _snapshot(path: Path) -> tuple[int, int]:
        """Return (file_count, total_bytes) for a directory tree."""
        count = 0
        total = 0
        for root, _, files in os.walk(path):
            for f in files:
                fp = os.path.join(root, f)
                try:
                    total += os.path.getsize(fp)
                    count += 1
                except OSError:
                    pass
        return count, total

    # --- DB-loss resilience -------------------------------------------------

    def _dest_already_complete(self, run_id: str) -> bool:
        return dest_state(self.config.dest_base / run_id) == "complete"

    # --- Scan ---------------------------------------------------------------

    def scan_for_new_runs(self) -> list[RunInfo]:
        """Scan {watch_dir}/{year}/ for every year since since_year.

        Runs not in the DB whose destination already exists are registered
        without being launched: 'completed' if complete on disk, 'preexisting'
        otherwise (processed by hand earlier; rerun explicitly if needed).
        """
        known = self._known_run_ids()
        new_runs = []

        infos = []
        for year in self.config.years_to_scan():
            year_dir = self.config.watch_dir / str(year)
            if not year_dir.is_dir():
                logger.debug("Year directory does not exist: %s", year_dir)
                continue
            for entry in sorted(year_dir.iterdir()):
                info = RunInfo.from_path(entry) if entry.is_dir() else None
                if info is not None:
                    infos.append(info)
        # Two folders of the same day and instrument (both sides of an AVITI flow cell) share a run_id.
        registered = {
            r["run_id"]: r["source_path"] for r in self.db.query("SELECT run_id, source_path FROM runs")
        }
        assign_run_ids(infos, registered)

        for info in infos:
            if info.run_id in known:
                continue

            dest = self.config.dest_base / info.run_id
            state = dest_state(dest)
            if state == "complete":
                logger.info("Run %s already complete on disk — registering as completed", info.run_id)
                now = _now()
                self.db.insert(
                    info, "completed", dest_path=str(dest), completed_at=now,
                    note="found complete on disk",
                )
                self._record(info, "completed", detail="found complete on disk")
            elif state == "partial":
                logger.info(
                    "Run %s has an incomplete destination not created by the watcher — "
                    "registering as preexisting (not launched)", info.run_id,
                )
                self.db.insert(
                    info, "preexisting", dest_path=str(dest),
                    note="destination existed, incomplete; not launched",
                )
                self._record(info, "preexisting", detail="incomplete destination, not launched")
            else:
                new_runs.append(info)
            known.add(info.run_id)

        return new_runs

    def check_stability(self, runs: list[RunInfo]) -> list[RunInfo]:
        """Dual-snapshot stability check. Returns runs that are stable."""
        if self.dry_run:
            if runs:
                logger.info("Dry-run: stability check skipped for %d run(s)", len(runs))
            return list(runs)

        stable = []
        for info in runs:
            current = self._snapshot(info.source_path)
            prev = self._snapshots.get(info.folder_name)

            if prev is None:
                self._snapshots[info.folder_name] = current
                logger.info(
                    "Run %s: first snapshot (files=%d, bytes=%d)",
                    info.run_id, current[0], current[1],
                )
                continue

            if current == prev and current[0] > 0:
                logger.info("Run %s: stable (files=%d, bytes=%d)", info.run_id, *current)
                stable.append(info)
            else:
                self._snapshots[info.folder_name] = current
                logger.info(
                    "Run %s: changed (files=%d->%d, bytes=%d->%d)",
                    info.run_id, prev[0], current[0], prev[1], current[1],
                )

        return stable

    # --- Reorganise ---------------------------------------------------------

    def reorganise_run(self, info: RunInfo, plan) -> Path:
        """Symlink the FASTQs of the kept plates into {output_base}/{run_id}/{plate}/fastq/."""
        dest = self.output_base / info.run_id
        if info.platform == ILLUMINA:
            n = link_illumina_run(info, plan, dest)
            logger.info("Linked %d Illumina FASTQs of %s -> %s", n, info.run_id, dest)
            return dest

        sys.path.insert(
            0,
            str(self.config.pipeline_dir / "workflow" / "scripts" / "toolbox" / "reorganise_data"),
        )
        from reoganise_aviti_data import main as reorganise_main

        cell_entries = [c for p in plan.kept for c in plan.plates[p].cell_entries]
        logger.info(
            "Reorganising %s -> %s (source: %s, %d cells)",
            info.run_id, dest, info.samples_dir, len(cell_entries),
        )
        reorganise_main(
            source_base=str(info.samples_dir),
            dest_base=str(dest),
            force=True,
            only_samples=cell_entries,
        )
        logger.info("Reorganisation complete for %s", info.run_id)
        return dest

    # --- Pipeline launch ----------------------------------------------------

    @staticmethod
    def _group_complete(dest: Path, overrides: dict) -> bool:
        """True when every plate of a reference group already has its final_results."""
        plates = overrides.get("samples_to_process") or []
        return bool(plates) and all(
            (Path(dest) / p / "plots" / "final_results" / f"{p}.txt").exists() for p in plates
        )

    def _execute_group(self, run_id: str, dest: Path, overrides: dict):
        """Run one pipeline invocation: in this process, or in a subprocess when parallel."""
        if self.config.parallel_runs <= 1:
            self.config.execute_pipeline(
                data_location=str(dest), dry_run=self.dry_run, run_overrides=overrides,
            )
            return
        self._execute_group_subprocess(run_id, dest, overrides)

    def _execute_group_subprocess(self, run_id: str, dest: Path, overrides: dict):
        """Snakemake keeps global state (logger, working directory, signal handlers):
        concurrent runs each get their own process. Output goes to a per-run log."""
        ref = overrides.get("reference", "default")
        exec_dir = self.state_dir / "exec"
        log_dir = self.state_dir / "pipeline_logs"
        exec_dir.mkdir(parents=True, exist_ok=True)
        log_dir.mkdir(parents=True, exist_ok=True)
        cfg_file = exec_dir / f"{run_id}.{ref}.config.json"
        ovr_file = exec_dir / f"{run_id}.{ref}.overrides.json"
        cfg_file.write_text(self.config.to_json())
        ovr_file.write_text(json.dumps(overrides))
        log_file = log_dir / f"{run_id}.{ref}.log"
        cmd = [
            sys.executable, str(Path(__file__).resolve()), "exec-group", str(dest),
            "--config-json", str(cfg_file), "--overrides-json", str(ovr_file),
        ]
        if self.dry_run:
            cmd.append("--dry-run")
        logger.info("Run %s [%s]: pipeline subprocess, log %s", run_id, ref, log_file)
        with open(log_file, "ab") as out:
            out.write(f"\n=== {_now()} {' '.join(cmd)}\n".encode())
            out.flush()
            proc = subprocess.Popen(cmd, stdout=out, stderr=subprocess.STDOUT)
            with self._active_lock:
                self._children.add(proc)
            try:
                rc = proc.wait()
            finally:
                with self._active_lock:
                    self._children.discard(proc)
        if rc != 0:
            tail = " ".join(
                ln.strip() for ln in log_file.read_text(errors="replace").splitlines()[-4:] if ln.strip()
            )
            raise RuntimeError(f"pipeline subprocess exited with {rc} (log {log_file}): {tail[-300:]}")
        for f in (cfg_file, ovr_file):
            f.unlink(missing_ok=True)

    def _stop_children(self):
        with self._active_lock:
            children = list(self._children)
        for proc in children:
            if proc.poll() is None:
                logger.info("Stopping pipeline subprocess %d", proc.pid)
                proc.terminate()

    def launch_pipeline(
        self, info: RunInfo, dest: Path, override_groups: list[dict] | None = None
    ) -> bool:
        """Launch MosaiCatcher via Snakemake Python API.

        One invocation per overrides dict (one per reference: human and mouse
        plates of a run share the data_location but not the reference). All
        groups are attempted; the run fails if any of them fails.
        """
        override_groups = override_groups or [{}]
        mc_version = "unknown"
        smk_version = "unknown"
        try:
            mc_version = (self.config.pipeline_dir / "VERSION").read_text().strip()
        except OSError:
            pass
        try:
            import snakemake

            smk_version = snakemake.__version__
        except (ImportError, AttributeError):
            pass

        self._set_status(
            info.run_id, "running",
            mosaicatcher_version=mc_version, snakemake_version=smk_version,
        )
        errors = []
        for overrides in override_groups:
            ref = overrides.get("reference", "default")
            logger.info(
                "Pipeline launch: run=%s, platform=%s, reference=%s, mosaicatcher=%s, "
                "snakemake=%s, overrides=%s",
                info.run_id, info.platform, ref, mc_version, smk_version, overrides,
            )
            if not self.dry_run and self._group_complete(dest, overrides):
                # A restart reprocesses 'running' runs; a finished group must not launch
                # Snakemake again (its onsuccess hook would send a second e-mail).
                logger.info("Run %s [%s]: all plates already have final_results, group skipped", info.run_id, ref)
                continue
            try:
                self._execute_group(info.run_id, dest, overrides)
            except Exception as e:
                logger.exception("Pipeline failed for %s (reference %s)", info.run_id, ref)
                errors.append(f"[{ref}] {e}" if len(override_groups) > 1 else str(e))

        if errors:
            self._mark_failed(info.run_id, " | ".join(errors))
            return False

        completed_at = _now()
        if self.dry_run:
            self._set_status(info.run_id, "dry_run_ok", error=None)
            return True
        self._set_status(info.run_id, "completed", completed_at=completed_at, error=None)
        # Marker so DB-loss resilience can detect this run
        write_complete_marker(dest, info.run_id, completed_at)
        return True

    # --- Main loop ----------------------------------------------------------

    def process_run(self, info: RunInfo):
        """Process a single stable run: insert -> classify -> reorganise -> launch."""
        snap = self._snapshots.pop(info.folder_name, None)
        snap_json = json.dumps({"file_count": snap[0], "total_bytes": snap[1]}) if snap else None
        self.db.insert(info, "detected", snapshot=snap_json)
        self._set_status(info.run_id, "stable")

        plan = self.config.classify(info)
        logger.info("Run %s (%s): %s", info.run_id, info.platform, plan.summary())

        if not plan.kept:
            note = "no Strand-seq plate: " + (plan.summary() if plan.plates else "no indexed library")
            self._set_status(info.run_id, "skipped", plates=plan.to_json(), note=note)
            self._record(info, "skipped", plan, note)
            return

        self._set_status(info.run_id, "stable", plates=plan.to_json())

        # Always reorganise — symlink creation is idempotent (force=True).
        try:
            dest = self.reorganise_run(info, plan)
        except Exception as e:
            logger.exception("Reorganisation failed for %s", info.run_id)
            self._mark_failed(info.run_id, f"reorganise: {e}")
            self._record(info, "failed", plan, f"reorganise: {e}")
            return

        self._set_status(info.run_id, "reorganized", dest_path=str(dest))

        ok = self.launch_pipeline(info, dest, override_groups=run_override_groups(plan, info))
        row = self.db.get(info.run_id)
        self._record(
            info, "process", plan,
            ("snakemake dry-run OK" if self.dry_run else "completed")
            if ok else f"FAILED: {(row['error'] or '')[:200]}",
        )

    def _mark_failed(self, run_id: str, error: str):
        """Record a failure with its retry count and time (drives the retry backoff)."""
        row = self.db.get(run_id)
        retry_count = (row["retry_count"] if row else 0) + 1
        self._set_status(
            run_id,
            "failed",
            error=error,
            retry_count=retry_count,
            failed_at=datetime.now(timezone.utc).isoformat(),
        )

    def _retry_due(self, row) -> bool:
        """True when a failed run has waited long enough to be retried."""
        if row["status"] != "failed" or not row["failed_at"]:
            return True
        wait = self.RETRY_BACKOFF_SECONDS * 2 ** max(row["retry_count"] - 1, 0)
        failed_at = datetime.fromisoformat(row["failed_at"])
        elapsed = (datetime.now(timezone.utc) - failed_at).total_seconds()
        if elapsed < wait:
            logger.info(
                "Run %s failed %d min ago: next retry in %d min (retry_count=%d)",
                row["run_id"], elapsed // 60, (wait - elapsed) // 60, row["retry_count"],
            )
            return False
        return True

    def _is_active(self, run_id: str) -> bool:
        with self._active_lock:
            return run_id in self._active

    def _dispatch(self, info: RunInfo):
        """Process a run now (one at a time), or hand it to the pool (parallel mode)."""
        if self._pool is None:
            self.process_run(info)
            return
        with self._active_lock:
            if info.run_id in self._active:
                return
            self._active.add(info.run_id)
        logger.info("Run %s queued for processing (up to %d in parallel)", info.run_id, self.config.parallel_runs)
        self._pool.submit(self._process_in_pool, info)

    def _process_in_pool(self, info: RunInfo):
        try:
            self.process_run(info)
        except Exception:
            logger.exception("Error processing run %s", info.run_id)
        finally:
            with self._active_lock:
                self._active.discard(info.run_id)

    def run(self, once: bool = False):
        """Main watcher loop."""
        logger.info(
            "Watcher started: watch_dir=%s, since_year=%d, poll=%ds, dry_run=%s, state=%s",
            self.config.watch_dir, self.config.since_year,
            self.config.poll_interval, self.dry_run, self.state_dir,
        )
        stop_heartbeat = self._start_heartbeat_thread()
        if self.config.parallel_runs > 1:
            logger.info(
                "Parallel mode: up to %d runs at once, %d SLURM run slots",
                self.config.parallel_runs, self.config.max_concurrent_runs,
            )
            self._pool = ThreadPoolExecutor(
                max_workers=self.config.parallel_runs, thread_name_prefix="run"
            )

        try:
            while True:
                try:
                    # Re-process runs that need retry: crashes (reset to 'detected' by
                    # _recover_stale_runs) and failed runs still under the retry cap.
                    recovered = self.db.query(
                        "SELECT run_id, folder_name, source_path, status, retry_count, failed_at FROM runs "
                        "WHERE status = 'detected' "
                        "   OR (status = 'failed' AND retry_count < ?)",
                        (self.MAX_RETRIES,),
                    )
                    recovered = [
                        row for row in recovered
                        if not self._is_active(row["run_id"]) and self._retry_due(row)
                    ]
                    for row in recovered:
                        info = RunInfo(
                            folder_name=row["folder_name"],
                            source_path=Path(row["source_path"]),
                            run_id_override=row["run_id"],
                        )
                        logger.info(
                            "Processing %s run: %s (retry_count=%d)",
                            row["status"], info.run_id, row["retry_count"],
                        )
                        self._dispatch(info)

                    new_runs = self.scan_for_new_runs()
                    stable_runs = self.check_stability(new_runs)

                    for info in stable_runs:
                        logger.info("Processing stable run: %s", info.run_id)
                        self._dispatch(info)

                    if not recovered and not new_runs and not stable_runs:
                        logger.info("No new or retryable runs found. Waiting.")

                    self._touch_heartbeat()

                except Exception:
                    logger.exception("Error in watcher loop")
                    # Heartbeat anyway: the loop is alive, just hit a transient error.
                    try:
                        self._touch_heartbeat()
                    except Exception:
                        logger.exception("Failed to write heartbeat")

                if once:
                    break

                logger.info("Sleeping %d seconds...", self.config.poll_interval)
                time.sleep(self.config.poll_interval)
        finally:
            stop_heartbeat.set()
            if self._pool is not None:
                # --once waits for the runs; an interrupted watcher stops its pipelines.
                if not once:
                    self._stop_children()
                self._pool.shutdown(wait=once, cancel_futures=not once)

        if self.dry_run:
            print(self.format_summary())

    def format_summary(self) -> str:
        lines = [
            "",
            f"DRY-RUN SUMMARY (state copy and outputs in {self.state_dir})",
            "=" * 100,
        ]
        if not self.summary:
            lines.append("No new or retryable runs.")
        for r in self.summary:
            pe = "" if r["paired_end"] is None else ("  paired-end" if r["paired_end"] else "  SINGLE-END")
            lines.append(f"{r['run_id']:<28} {r['platform']:<9} {r['action'].upper():<12}{pe}  {r['detail']}")
            for p in r["kept"]:
                ref = r["references"].get(p)
                lines.append(f"    + {p}" + (f"  [{ref}]" if ref else ""))
            for p, reason in sorted(r["excluded"].items()):
                lines.append(f"    - {p}  ({reason})")
        return "\n".join(lines)

    def show_status(self):
        show_status(self.db)


# Backward-compatible name
AvitiWatcher = RunWatcher


def show_status(db: StateDB):
    rows = db.conn.execute("SELECT * FROM runs ORDER BY run_id").fetchall()
    if not rows:
        print("No runs tracked yet.")
        return
    fmt = "{:<25} {:<9} {:<12} {:<22} {:<8} {}"
    print(fmt.format("RUN_ID", "PLATFORM", "STATUS", "COMPLETED", "RETRIES", "NOTE / ERROR"))
    print("-" * 120)
    for r in rows:
        print(
            fmt.format(
                r["run_id"],
                r["platform"] or "",
                r["status"],
                (r["completed_at"] or "")[:19],
                str(r["retry_count"] or 0),
                (r["error"] or r["note"] or "")[:60],
            )
        )


# ---------------------------------------------------------------------------
# Logging setup
# ---------------------------------------------------------------------------
def setup_logging(log_dir: Path, verbose: bool = False):
    """Configure rotating file + console logging."""
    log_dir.mkdir(parents=True, exist_ok=True)
    log_file = log_dir / "watcher.log"

    root = logging.getLogger()
    root.handlers.clear()
    root.setLevel(logging.DEBUG if verbose else logging.INFO)

    # Rotating file handler (10 MB, keep 5 backups)
    fh = RotatingFileHandler(log_file, maxBytes=10_000_000, backupCount=5)
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(name)s: %(message)s"))
    root.addHandler(fh)

    ch = logging.StreamHandler()
    ch.setLevel(logging.DEBUG if verbose else logging.INFO)
    ch.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
    root.addHandler(ch)


# ---------------------------------------------------------------------------
# CLI (typer)
# ---------------------------------------------------------------------------
import typer
from typing import Optional, Annotated

app = typer.Typer(help="Sequencing run watcher (AVITI + Illumina) for the MosaiCatcher pipeline.")

_defaults = PipelineConfig()


def _parse_config_items(items: Optional[list[str]]) -> dict:
    out = {}
    for item in items or []:
        key, sep, value = item.partition("=")
        if not sep or not key:
            typer.echo(f"Invalid --config format: {item!r} (expected KEY=VALUE)", err=True)
            raise typer.Exit(1)
        out[key] = _coerce_config_value(value)
    return out


@app.command()
def watch(
    dry_run: Annotated[bool, typer.Option(help="No side effects: DB copy, outputs in --dry-run-dir, no stability wait, Snakemake dry-run.")] = False,
    dry_run_dir: Annotated[Optional[Path], typer.Option(help="Where --dry-run writes (default: a new temp dir).")] = None,
    once: Annotated[bool, typer.Option(help="Single scan cycle then exit.")] = False,
    verbose: Annotated[bool, typer.Option("-v", "--verbose", help="Debug logging.")] = False,
    pipeline_dir: Annotated[Path, typer.Option(help="Pipeline repo directory.")] = _defaults.pipeline_dir,
    profile: Annotated[str, typer.Option(help="Snakemake profile YAML, relative to pipeline-dir.")] = _defaults.profile,
    configfile: Annotated[str, typer.Option(help="Pipeline config, relative to pipeline-dir.")] = _defaults.configfile,
    watch_dir: Annotated[Path, typer.Option(help="Sequencing directory to monitor.")] = _defaults.watch_dir,
    dest_base: Annotated[Path, typer.Option(help="Destination base for pipeline outputs.")] = _defaults.dest_base,
    since_year: Annotated[int, typer.Option(help="First year folder to scan (all years up to the current one are scanned).")] = _defaults.since_year,
    min_libs_per_plate: Annotated[int, typer.Option(help="Plates with fewer libraries are not processed.")] = _defaults.min_libs_per_plate,
    mouse_plate_pattern: Annotated[str, typer.Option(help="Regex of mouse plate names, run with --mouse-reference ('' to disable).")] = _defaults.mouse_plate_pattern,
    mouse_reference: Annotated[str, typer.Option(help="Reference for mouse plates.")] = _defaults.mouse_reference,
    poll_interval: Annotated[int, typer.Option(help="Seconds between scan cycles.")] = _defaults.poll_interval,
    state_db: Annotated[Path, typer.Option(help="SQLite state database path.")] = _defaults.state_db,
    config: Annotated[Optional[list[str]], typer.Option(help="Pipeline config override KEY=VALUE (repeatable).")] = None,
    max_concurrent_runs: Annotated[int, typer.Option(help="Pipelines allowed to submit to SLURM at once, over all watch/rerun processes of this user (0: no limit).")] = _defaults.max_concurrent_runs,
    parallel_runs: Annotated[int, typer.Option(help="Runs processed at the same time (1: one after the other). Each pipeline runs in its own subprocess; keep --max-concurrent-runs >= this value.")] = _defaults.parallel_runs,
):
    """Monitor for new sequencing runs and launch the pipeline on their Strand-seq plates."""
    if parallel_runs < 1:
        typer.echo("--parallel-runs must be at least 1.", err=True)
        raise typer.Exit(1)
    if parallel_runs > 1 and 0 < max_concurrent_runs < parallel_runs:
        typer.echo(
            f"Warning: --parallel-runs {parallel_runs} but only {max_concurrent_runs} run slots "
            "(--max-concurrent-runs): the extra runs will wait for a slot.", err=True,
        )
    pipeline_config = PipelineConfig(
        pipeline_dir=pipeline_dir,
        profile=profile,
        configfile=configfile,
        watch_dir=watch_dir,
        dest_base=dest_base,
        since_year=since_year,
        min_libs_per_plate=min_libs_per_plate,
        mouse_plate_pattern=mouse_plate_pattern,
        mouse_reference=mouse_reference,
        poll_interval=poll_interval,
        state_db=state_db,
        max_concurrent_runs=max_concurrent_runs,
        parallel_runs=parallel_runs,
    )
    pipeline_config.config_overrides.update(_parse_config_items(config))

    if dry_run:
        if dry_run_dir is None:
            stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
            dry_run_dir = Path(tempfile.gettempdir()) / f"mosaicatcher-watcher-dryrun-{stamp}"
        setup_logging(dry_run_dir, verbose=verbose)
    else:
        setup_logging(pipeline_config.state_db.parent, verbose=verbose)

    watcher = RunWatcher(pipeline_config, dry_run=dry_run, dry_run_dir=dry_run_dir)
    watcher.run(once=once)


@app.command()
def rerun(
    data_location: Annotated[Path, typer.Argument(help="Path to data_location ({dest_base}/{run_id}).")],
    dry_run: Annotated[bool, typer.Option(help="Run Snakemake in dry-run mode.")] = False,
    verbose: Annotated[bool, typer.Option("-v", "--verbose", help="Debug logging.")] = False,
    pipeline_dir: Annotated[Path, typer.Option(help="Pipeline repo directory.")] = _defaults.pipeline_dir,
    profile: Annotated[str, typer.Option(help="Snakemake profile YAML, relative to pipeline-dir.")] = _defaults.profile,
    configfile: Annotated[str, typer.Option(help="Pipeline config, relative to pipeline-dir.")] = _defaults.configfile,
    watch_dir: Annotated[Path, typer.Option(help="Sequencing directory (to find the run's source).")] = _defaults.watch_dir,
    since_year: Annotated[int, typer.Option(help="First year folder searched for the run's source.")] = _defaults.since_year,
    min_libs_per_plate: Annotated[int, typer.Option(help="Plates with fewer libraries are not processed.")] = _defaults.min_libs_per_plate,
    mouse_plate_pattern: Annotated[str, typer.Option(help="Regex of mouse plate names, run with --mouse-reference ('' to disable).")] = _defaults.mouse_plate_pattern,
    mouse_reference: Annotated[str, typer.Option(help="Reference for mouse plates.")] = _defaults.mouse_reference,
    state_db: Annotated[Path, typer.Option(help="SQLite state database path.")] = _defaults.state_db,
    samples: Annotated[Optional[list[str]], typer.Option(help="Samples to process (repeatable).")] = None,
    exclude_samples: Annotated[Optional[list[str]], typer.Option(help="Samples to exclude (repeatable).")] = None,
    config: Annotated[Optional[list[str]], typer.Option(help="Pipeline config override KEY=VALUE (repeatable).")] = None,
    auto: Annotated[bool, typer.Option("--auto/--no-auto", help="Derive paired_end/plate/reference overrides from the run's source folder.")] = True,
    nolock: Annotated[bool, typer.Option("--nolock", help="Do not lock the working directory (resume after a killed run left a stale lock). Make sure no other Snakemake run writes the same files.")] = False,
    max_concurrent_runs: Annotated[int, typer.Option(help="Pipelines allowed to submit to SLURM at once, over all watch/rerun processes of this user (0: no limit).")] = _defaults.max_concurrent_runs,
):
    """Re-run the pipeline for a specific data_location.

    The run's source folder is looked up (DB, then watch_dir) to set the same
    overrides as the watcher: paired_end=False for single-end runs, non-Strand-seq plates left out, mouse plates run with
    --mouse-reference in a separate invocation. --config wins over them; an
    explicit --config reference=... runs all selected samples with it.
    On success of a full rerun (no --samples/--exclude-samples) of a run known
    to the DB, the run is marked completed and .watcher_complete is written.

    Examples:

        # Single sample, mouse reference:
        python watcher.py rerun /g/.../2026-03-07_AV233002
            --samples PDAC652l --config reference=mm39

        # Illumina run:
        python watcher.py rerun /g/.../2026-04-13-AAJ2CLFM5 --dry-run

        # Resume after a killed run left a stale lock:
        python watcher.py rerun /g/.../2026-02-09_AV233002 --nolock
    """
    pipeline_config = PipelineConfig(
        pipeline_dir=pipeline_dir,
        profile=profile,
        configfile=configfile,
        watch_dir=watch_dir,
        since_year=since_year,
        min_libs_per_plate=min_libs_per_plate,
        mouse_plate_pattern=mouse_plate_pattern,
        mouse_reference=mouse_reference,
        state_db=state_db,
        max_concurrent_runs=max_concurrent_runs,
    )

    if samples and exclude_samples:
        typer.echo("Cannot use --samples and --exclude-samples together.", err=True)
        raise typer.Exit(1)

    setup_logging(pipeline_config.state_db.parent, verbose=verbose)

    data_path = Path(data_location)
    run_id = data_path.name
    if not data_path.exists():
        typer.echo(f"data_location does not exist: {data_path}", err=True)
        raise typer.Exit(1)

    db = StateDB(pipeline_config.state_db)
    row = db.get(run_id)

    base: dict = {}
    selected: list[str] | None = None  # None: no sample restriction
    if auto:
        info = None
        if row is not None and Path(row["source_path"]).is_dir():
            info = RunInfo.from_path(Path(row["source_path"]))
        if info is None:
            info = find_run_source(pipeline_config, run_id)
        if info is None:
            logger.warning("Source folder of %s not found — no automatic overrides", run_id)
        else:
            plan = pipeline_config.classify(info)
            logger.info("Run %s (%s, %s): %s", run_id, info.platform, info.source_path, plan.summary())
            base = run_overrides(plan, info)
            del base["samples_to_process"]
            # Destinations may hold hand-renamed sample folders: select from what is
            # on disk, leaving out the plates classified as non-Strand-seq.
            selected = [s for s in _dest_samples(data_path) if s not in plan.excluded]

    cli = _parse_config_items(config)

    if samples:
        selected = list(samples)
    if exclude_samples:
        all_samples = _dest_samples(data_path)
        selected = [s for s in all_samples if s not in set(exclude_samples)]
        if not selected:
            typer.echo("No samples left after exclusion.", err=True)
            raise typer.Exit(1)
        logger.info("Excluding %s — processing %d/%d samples", exclude_samples, len(selected), len(all_samples))

    # One pipeline invocation per reference (human / mouse plates), unless the
    # reference is given explicitly with --config reference=...
    if "reference" in cli or not selected:
        groups = [{**base, "samples_to_process": selected or [], **cli}]
    else:
        refs = {
            s: plate_reference(
                s,
                default_reference=pipeline_config.config_overrides.get("reference", "hg38"),
                mouse_reference=pipeline_config.mouse_reference,
                mouse_pattern=pipeline_config.mouse_plate_pattern or None,
            )
            for s in selected
        }
        groups = [
            {**base, "reference": ref, "samples_to_process": plates, **cli}
            for ref, plates in group_by_reference(selected, refs).items()
        ]

    errors = []
    for overrides in groups:
        logger.info("Rerun triggered: run_id=%s, data_location=%s, overrides=%s", run_id, data_path, overrides)
        try:
            pipeline_config.execute_pipeline(
                data_location=str(data_path), dry_run=dry_run, nolock=nolock, run_overrides=overrides,
            )
        except Exception as e:
            logger.exception("Rerun failed for %s (%s)", run_id, overrides.get("reference", "default"))
            errors.append(f"[{overrides.get('reference', 'default')}] {e}")
    if errors:
        typer.echo(f"Failed: {run_id} — {' | '.join(errors)}", err=True)
        raise typer.Exit(1)

    if not dry_run and row is not None and not samples and not exclude_samples:
        completed_at = _now()
        db.set_status(run_id, "completed", completed_at=completed_at, error=None, note="rerun")
        if data_path.is_dir():
            write_complete_marker(data_path, run_id, completed_at)
    typer.echo(f"Completed: {run_id}")


@app.command("exec-group", hidden=True)
def exec_group(
    data_location: Annotated[Path, typer.Argument(help="Path to data_location ({dest_base}/{run_id}).")],
    config_json: Annotated[Path, typer.Option(help="PipelineConfig as JSON (PipelineConfig.to_json).")],
    overrides_json: Annotated[Path, typer.Option(help="Run overrides of this reference group, as JSON.")],
    dry_run: Annotated[bool, typer.Option(help="Snakemake dry-run.")] = False,
):
    """Run one pipeline invocation (used by `watch --parallel-runs`; exit code 1 on failure)."""
    logging.basicConfig(
        level=logging.INFO, stream=sys.stdout,
        format="%(asctime)s [%(levelname)s] %(message)s",
    )
    pipeline_config = PipelineConfig.from_json(config_json.read_text())
    pipeline_config.execute_pipeline(
        data_location=str(data_location),
        dry_run=dry_run,
        run_overrides=json.loads(overrides_json.read_text()),
    )


@app.command()
def mark(
    run_id: Annotated[str, typer.Argument(help="Run id as shown by `status`.")],
    status: Annotated[str, typer.Option(help=f"New status: {', '.join(STATUSES_FOR_MARK)}.")],
    note: Annotated[str, typer.Option(help="Free-text reason, stored in the DB.")] = "",
    state_db: Annotated[Path, typer.Option(help="SQLite state database path.")] = _defaults.state_db,
    dest_base: Annotated[Path, typer.Option(help="Destination base (for the completion marker).")] = _defaults.dest_base,
):
    """Set a run's status by hand, e.g. to align the DB with what is on disk.

    `completed` also writes the .watcher_complete marker in the destination.
    """
    if status not in STATUSES_FOR_MARK:
        typer.echo(f"Invalid status {status!r}; choose from {', '.join(STATUSES_FOR_MARK)}", err=True)
        raise typer.Exit(1)
    db = StateDB(state_db)
    row = db.get(run_id)
    if row is None:
        typer.echo(f"Unknown run_id: {run_id}", err=True)
        raise typer.Exit(1)

    fields = {"note": note or f"marked {status} by hand"}
    if status == "completed":
        fields.update(completed_at=_now(), error=None)
    elif status in ("skipped", "preexisting"):
        fields.update(error=None)
    db.set_status(run_id, status, **fields)

    if status == "completed":
        dest = Path(row["dest_path"]) if row["dest_path"] else dest_base / run_id
        if dest.is_dir():
            write_complete_marker(dest, run_id, fields["completed_at"])
    typer.echo(f"{run_id} -> {status}")


@app.command()
def status(
    state_db: Annotated[Path, typer.Option(help="SQLite state database path.")] = _defaults.state_db,
):
    """Show status of all tracked runs."""
    show_status(StateDB(state_db))


if __name__ == "__main__":
    app()
