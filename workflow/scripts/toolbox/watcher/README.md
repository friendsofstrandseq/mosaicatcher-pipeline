# Sequencing Run Watcher (AVITI + Illumina)

Monitors `/g/korbel/STOCKS/Data/Assay/sequencing/{year}/` for every year since `--since-year`, keeps the Strand-seq plates of each new run and launches MosaiCatcher in-process through Snakemake's command-line front end (see [Profile and Snakemake settings](#profile-and-snakemake-settings)).

| Platform | Run folder | How the pipeline gets the FASTQs | Output |
|----------|------------|----------------------------------|--------|
| AVITI | `2026-03-07_AV233002_Hasenfeld_2441597930` | symlinked by the watcher into `{plate}/fastq/` | `{dest-base}/2026-03-07_AV233002` |
| Illumina (Genecore) | `2026-04-13-AAJ2CLFM5` | symlinked by the watcher into `{plate}/fastq/{plate}PE20{idx}{nn}.{1,2}.fastq.gz` (same cell names as the pipeline's genecore mode) | `{dest-base}/2026-04-13-AAJ2CLFM5` |

The pipeline's `genecore` mode is not used. With ashleys enabled (v2.5.1), it appends the run folder to `data_location` twice: once in `common.smk` and once in `ashleys/common.smk`. Outputs then end up in `{dest-base}/{run}/{run}/`.

## Quick Start

```bash
# Check first, without side effects:
python watcher.py watch --since-year 2025 --once --dry-run

# Run in tmux/screen:
python watcher.py watch --since-year 2025
```

## Strand-seq filter

A plate is the part of a library name before its index (`PE20…`, `iTRU…`). A plate is left out when:

- its name matches `smart`, `scil3`, `ampli`, `rna-seq`/`rnaseq` (any case) or `PTA`. A bare `rna` is not used, because Strand-seq plates of gRNA-transfected cells are named `…gRNA…`;
- (Illumina) its Genecore `applicationname` (`<FC>_lane1.json`) matches `ampli|rna|smart|pta|scil`. "De Novo-Seq" and "Strand-Seq" pass;
- it has fewer than `--min-libs-per-plate` libraries (default 16).

Library folders without an index (bulk libraries, `Treated`/`Untreated`…) are not plates. A run with no plate left is recorded as `skipped` and never launched. The kept plates go to the pipeline as `samples_to_process`. A run without any `_R2` read gets `paired_end=False`.

## Mouse plates

The pipeline takes one reference per invocation. Plates whose name matches `--mouse-plate-pattern` (default `(?i:pdac|ckp|mouse|murine|organoid|652l)|KPC`: KPC/CKP PDAC models, organoids, the PDAC652L line) run with `--mouse-reference` (default `mm39`). The other plates use the `reference` of the config (default `hg38`).

A run with both kinds of plates gets two pipeline invocations on the same `data_location`, one per reference, each with its own `samples_to_process`. The run is `completed` only if both succeed. The dry-run summary shows the reference of each plate. `--mouse-plate-pattern ''` turns this off.

With pipeline v2.5.1, mm39 uses the mm10 bin BED. Counts, normalisation, segmentation and SV calls are not affected, but the QC count plots show empty bins at the ends of the chromosomes. This is fixed after v2.5.1 (`bin_bed_file: "auto"`).

## Commands

### `watch` — Monitor and process runs

```bash
python watcher.py watch [OPTIONS]
```

| Option | Default | Description |
|--------|---------|-------------|
| `--pipeline-dir` | (DEV checkout) | Pipeline repository directory |
| `--profile` | `workflow/snakemake_profiles/.../slurm_EMBL_apptainer/config.v9+.yaml` | Snakemake profile, relative to pipeline-dir |
| `--configfile` | `config/config.yaml` | Pipeline config, relative to pipeline-dir |
| `--watch-dir` | `/g/korbel/STOCKS/Data/Assay/sequencing` | Sequencing directory to monitor |
| `--dest-base` | `/g/korbel/STOCKS_WF/mosaicatcher-pipeline` | Destination for pipeline outputs |
| `--since-year` | `2025` | First year folder scanned; all years up to the current one are scanned (re-read on every cycle) |
| `--min-libs-per-plate` | `16` | Smaller plates are not processed |
| `--mouse-plate-pattern` | see [Mouse plates](#mouse-plates) | Regex of mouse plate names (`''` to disable) |
| `--mouse-reference` | `mm39` | Reference for mouse plates |
| `--poll-interval` | `300` | Seconds between scan cycles |
| `--state-db` | `~/.mosaicatcher-watcher/watcher.db` | SQLite state database |
| `--config KEY=VALUE` | — | Override pipeline config (repeatable) |
| `--dry-run` | `False` | No side effects, see below |
| `--dry-run-dir` | new temp dir | Where `--dry-run` writes |
| `--once` | `False` | Single scan cycle then exit |
| `--max-concurrent-runs` | `2` | Pipelines submitting to SLURM at once, over all `watch`/`rerun` processes of the user (`0`: no limit) |
| `--parallel-runs` | `1` | Runs processed at the same time (see [Parallel runs](#parallel-runs)) |
| `-v` / `--verbose` | `False` | Debug logging |

**`--dry-run`** writes nothing outside `--dry-run-dir`:

- the state DB is copied read-only into it, and logs and heartbeat go there too;
- completion checks read the real `--dest-base`, but the reorganised FASTQs and the pipeline's `config_df.tsv` go to `{dry-run-dir}/dest`;
- the stability wait is skipped, so `--once` is enough, and Snakemake runs with the dry-run executor.

It ends with a summary: the action for each run, plus the plates kept or left out with the reason.

### `rerun` — Re-run pipeline for a specific data_location

```bash
python watcher.py rerun DATA_LOCATION [OPTIONS]
```

The run's source folder is found from the DB, or else by searching `--watch-dir`. From it, `rerun` sets the same overrides as the watcher: `paired_end=False` for single-end runs, non-Strand-seq plates left out, and mouse plates run with `--mouse-reference` in a separate invocation. `--config` takes precedence over them, and an explicit `--config reference=…` runs all selected samples with that reference. `--no-auto` turns them off. When a full rerun (no `--samples`/`--exclude-samples`) of a run known to the DB succeeds, the run is marked `completed` and `.watcher_complete` is written.

| Option | Default | Description |
|--------|---------|-------------|
| `DATA_LOCATION` | (required) | `{dest-base}/{run_id}` |
| `--pipeline-dir` / `--profile` / `--configfile` | (same as watch) | Pipeline location |
| `--watch-dir` / `--since-year` | (same as watch) | Where to find the run's source |
| `--samples` / `--exclude-samples` | — | Restrict to / drop plates (repeatable) |
| `--config KEY=VALUE` | — | Override pipeline config (repeatable) |
| `--auto/--no-auto` | `--auto` | Derive overrides from the source folder |
| `--mouse-plate-pattern` / `--mouse-reference` | (same as watch) | Mouse plate handling |
| `--nolock` | `False` | Skip the Snakemake working-directory lock |
| `--dry-run` | `False` | Run Snakemake in dry-run mode (DB untouched) |
| `--max-concurrent-runs` | `2` | Same limit as for `watch` (shared slots) |
| `-v` / `--verbose` | `False` | Debug logging |

### `mark` — Set a run's status by hand

```bash
python watcher.py mark RUN_ID --status completed|skipped|preexisting|failed [--note TEXT]
```

Aligns the DB with what is on disk. `completed` also writes `.watcher_complete` in the destination.

### `status` — Show tracked runs

```bash
python watcher.py status [--state-db PATH]
```

## Examples

```bash
# Continuous watcher:
python watcher.py watch --since-year 2025 --poll-interval 300 \
    --pipeline-dir /g/korbel2/weber/workspace/StrandSeq_workspace/STABLE/mosaicatcher-pipeline-v2.5.1

# Re-run a specific run with different reference:
python watcher.py rerun /g/korbel/STOCKS_WF/mosaicatcher-pipeline/2026-02-09_AV233002 \
    --config reference=hg19

# Re-run an Illumina run:
python watcher.py rerun /g/korbel/STOCKS_WF/mosaicatcher-pipeline/2026-04-13-AAJ2CLFM5 --dry-run

# A run completed by hand, or one that is not Strand-seq:
python watcher.py mark 2026-11-19_AV233002 --status completed --note "rerun by hand 2026-11-26"
python watcher.py mark 2026-05-29_AV233002 --status skipped --note "no Strand-seq plate"
```

## How It Works

1. Scans `{watch-dir}/{year}/` for every year from `--since-year` to the current year: AVITI `YYYY-MM-DD_AV*` and Illumina `YYYY-MM-DD-<flowcell>` folders.
2. A run not in the DB whose destination already exists is only registered: `completed` if every plate has its `final_results` (or the `.watcher_complete` marker is present), `preexisting` otherwise. It is never launched; use `rerun` for that.
3. Dual-snapshot stability check (one poll interval apart) detects the end of the transfer.
4. Strand-seq filter (see above). If no plate is left, the run is `skipped`.
5. The FASTQs of the kept plates (AVITI and Illumina) are symlinked into `{dest-base}/{run_id}/{plate}/fastq/`.
6. Launches the pipeline through Snakemake's command-line front end, once per reference (human / mouse plates), which blocks until the SLURM jobs finish. Runs are processed one at a time (or `--parallel-runs` at a time); failed runs are retried up to 3 times. A reference group whose plates all have their `final_results` is skipped, so a restart never relaunches a finished group (and never sends its e-mail twice).
7. A launch counts as successful only if every requested plate has its `plots/final_results/{plate}.txt`. Snakemake can end successfully although restarted jobs were never resubmitted ([#172](https://github.com/friendsofstrandseq/mosaicatcher-pipeline/issues/172)): the run is then `failed` and retried like any failure, and the pipeline's e-mail reports `ERROR` ("Incomplete run") instead of `SUCCESS`. Not checked with `ashleys_pipeline_only`, `breakpointR_only` or `whatshap_only`.

## Rerun triggers

By default Snakemake also reruns a finished job when the rule code, its parameters or
its software environment changed. Moving the watcher to a new pipeline version (or
restarting it on a half-finished run) would then recompute work that is already done.
The watcher therefore only reruns a job when its inputs are newer or changed
(`mtime`, `input`). Set `rerun-triggers` in the Snakemake profile to change this, e.g.
`rerun-triggers: [mtime, input, params, software-env, code]` for Snakemake's own default.

## Parallel runs

```bash
python watcher.py watch --since-year 2025 --parallel-runs 4 --max-concurrent-runs 4
```

With `--parallel-runs N` (N > 1) the watcher works on up to N runs at once. Each pipeline invocation runs in its own subprocess (`watcher.py exec-group`, hidden command), because Snakemake keeps global state (logger, working directory, signal handlers) and two controllers cannot share a process. The two reference groups of one run still run one after the other. The output of each invocation goes to `~/.mosaicatcher-watcher/pipeline_logs/{run_id}.{reference}.log`.

`--max-concurrent-runs` stays the cap on controllers submitting to SLURM, over all `watch`/`rerun` processes: set it to at least N, or the extra runs wait for a slot. Each controller polls `sacct` and starts local rules on the login node, so raise N step by step and watch the load. Stopping the watcher (Ctrl-C, `kill`) stops its pipeline subprocesses.

## Profile and Snakemake settings

The watcher passes the profile to Snakemake's argument parser
(`snakemake.cli.parse_args` + `args_to_api`, i.e. what `snakemake --profile`
runs), so every profile key has the same effect as on the command line, in
every Snakemake version: `rerun-triggers`, `set-resources` expressions and
units (`runtime: "3*attempt"`, `runtime: "2h"`, `mem: "4GB"`),
`local-storage-prefix`, `groups`, executor plugin settings (`slurm-*`), ...
The watcher only adds the [rerun triggers](#rerun-triggers) when the profile
does not set them, and the pipeline config: the profile's `config` block, then
the built-in overrides, the run's overrides and `--config`, then
`data_location` (later ones win; on the command line `--config` would replace
the profile's block instead). List and dict values are passed in
`{data_location}/config/watcher_overrides_{reference}.yaml`, because they break
the quoting of `sbatch --wrap`.
Each launch logs the equivalent command line (`Launching Snakemake: ...
command line: snakemake ...`).

`tests/` checks that the settings are identical to those of that command line
(run it with the Snakemake environment in use):

```bash
cd workflow/scripts/toolbox/watcher && python -m unittest discover -s tests -p test_config.py -v
```

## SLURM load safety

- Submission rate, status-check cadence, `jobs` and `local-cores` come from the
  profile (`max-jobs-per-timespan`, `slurm-init-seconds-before-status-checks`,
  ...). Without `executor` in the profile, jobs go to SLURM (not to Snakemake's
  default, the local machine); write `executor: local` to run them locally.
  Other missing keys fall back to safe values (the command-line submission limit
  100 jobs/1 s, which never throttles in practice, 150 jobs, 16 local cores,
  4 retries, `--keep-going`, `--rerun-incomplete`).
- Run slots: at most `--max-concurrent-runs` pipelines (default 2) submit to
  SLURM at the same time, counted over every `watch` and `rerun` process of the
  user (flock()ed files in `~/.mosaicatcher-watcher/run_slots/`, released by the
  kernel even if a process is killed). A further `rerun` waits for a free slot.
  Dry runs do not take a slot.
- A failed run is retried twice, after 1 h then 2 h (`MAX_RETRIES = 3`
  attempts in total), not at the next poll. A failed reorganisation counts too.

## State

- DB: `~/.mosaicatcher-watcher/watcher.db` (older schemas are migrated on open: `platform`, `plates`, `note` columns)
- Logs: `~/.mosaicatcher-watcher/watcher.log` (rotating, 10MB x 5)
- Heartbeat: `~/.mosaicatcher-watcher/heartbeat` (updated every poll cycle, and every 5 min by a background thread while a run is in progress)
- Run statuses: `detected` → `stable` → `reorganized` → `running` → `completed` | `failed`, plus `skipped` (no Strand-seq plate) and `preexisting` (destination existed, incomplete)
- Crash recovery: stale `running` runs are retried on restart

## Tests

```bash
uv run --no-project --with pytest --with typer --with pyyaml \
    python -m pytest workflow/scripts/toolbox/watcher/tests -q
```

No Snakemake needed: the pipeline call is mocked.

## Heartbeat Alerts

`heartbeat_monitor.py` is a standalone script (stdlib-only) that emails `thomas.weber@embl.de` with `[MosaiCatcher Watcher]` in the subject if the watcher's heartbeat file is older than 3h. A single state file (`~/.mosaicatcher-watcher/last_alert_date`) caps it to one email per day.

**Cron entry** (run every 15 min):

```cron
*/15 * * * * /usr/bin/python3 /g/korbel2/weber/workspace/StrandSeq_workspace/DEV/mosaicatcher-pipeline-friendsofstrandseq/workflow/scripts/toolbox/watcher/heartbeat_monitor.py >> $HOME/.mosaicatcher-watcher/heartbeat_monitor.cron.log 2>&1
```

**Test without sending mail** (forces the stale path):

```bash
python heartbeat_monitor.py --dry-run --threshold-hours 0
# Check ~/.mosaicatcher-watcher/heartbeat_monitor.log for the "DRY-RUN would_send" line
```

**Options:** `--state-dir`, `--threshold-hours`, `--recipient`, `--dry-run`. Email is sent via the system `mail` command — same mechanism used by the pipeline's `onsuccess`/`onerror` hooks.
