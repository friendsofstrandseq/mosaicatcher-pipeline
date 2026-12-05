# SLURM execution strategies: chains, packs and arrays

How the EMBL v9 profiles reduce the number of SLURM jobs, what was measured, and
what still depends on changes in Snakemake or its SLURM plugins.

## Terms

| Term | What it is | Snakemake mechanism | SLURM objects |
|---|---|---|---|
| chain | different rules for the same cell (or chromosome) in one job | `group:` in the rule or `groups:` in the profile | 1 `sbatch`, 1 job |
| pack | the same rule for several cells in one job | `group-components: <group>: N` | 1 `sbatch`, 1 job |
| array | N jobs of one rule submitted by one `sbatch` | `slurm-array-jobs: <rule>` (plugin >= 2.6) | 1 `sbatch`, N array tasks |

A chain removes queue waits along a dependency path. A pack and an array both
reduce `sbatch` calls; only a pack also reduces the number of jobs the
scheduler has to place, and only an array keeps the cells running in parallel.

## Measured (40 cells, FASTQ -> counts, `htc-el8/el10`, Nov 2026)

Idle cluster (queue wait < 1 min); the time saved per avoided queue hop is
larger under load (median wait ~6 min in production).

| Scenario | Snakemake / plugin | sbatch | SLURM jobs + array tasks | FASTQ -> mosaic_count |
|---|---|---|---|---|
| per-cell chains (#154) | 9.27.2 / 2.8.0 | 82 | 82 | 24.2 min |
| chains + packs of 5, members one after another | 9.27.2 / 2.8.0 | 44 | 44 | 49.5 min (packs became 25 + 15 cells) |
| chains + packs of 10, 5 members in parallel | patched | 46 | 46 | 23.6 min |
| chains + bwa as arrays | patched | 46 | 6 + 40 tasks | 18.6 min |
| chains + bwa and chains as arrays | patched | 33 | 23 + 59 tasks | 19.4 min |

Read counts (`txt.raw.gz` decompressed) and `info_raw` were identical in all
runs. "patched" = Snakemake 9.27.2 and plugin 2.8.0 with the upstream changes
listed below.

## What the profiles use

- Per-cell chains (`postalign_per_cell`, `haplotag_per_cell`,
  `segment_per_cell`) declared in the rules.
- Chain `strandphaser_vcf_per_chrom`: bgzip + tabix of each chromosome's
  StrandPhaseR VCF (23 jobs per plate instead of 46).
- Local rules: `symlink_selected_bam`, `ashleys_symlink_bam_ashleys` (two
  symlinks per cell; 85-96 one-minute jobs per plate before).

## Not used yet, and why

| Idea | Blocked by | Upstream change (prototype) |
|---|---|---|
| packs of micro-jobs (`group-components`) | Snakemake re-merges packs at every DAG update: packs of 5 grew to 25 cells | snakemake: keep `--group-components` packs at the requested size |
| packs sized for sequential execution | plugin runs members one after another, Snakemake sizes the pack as if parallel (sum of cores/memory, max runtime). Workaround: a local `serial` resource (`resources: [serial=1]`, `set-resource-scopes: {serial: local}`, `serial: 1` per rule) | snakemake: `--group-max-parallel GROUP=N`; plugin: pass group args again (`--cores`) so packs run in parallel |
| arrays (`slurm-array-jobs`) | plugin 2.8.0: (1) every task of an array takes the status of the task holding the array's id: running bwa tasks were reported done and the next step read a truncated BAM; one OOM task failed the whole array; (2) jobs not submitted are dropped when fewer than all ready jobs are passed (stalls with the submission rate limit, issue #473); (3) every task checks the outputs of the array's first job, so the other tasks fail (#488); (4) every task gets the resources of the first job (a positive control's 20 h bwa runtime for all, or 30 min for the control) | plugin: key array task status by `<id>_<task>`, never drop jobs, #489, one array per resource set, arrays of job groups, `--slurm-array-throttle` |
| account auto-detection | plugin passes `| tail -1` to `sacct` ("sacct: invalid option -- '1'") | plugin: parse the last line in Python |

The production watcher now forwards `groups`, `group-components`, `resources`
and `set-resource-scopes` from the profile, so these settings behave the same
from the command line and from the watcher. `set-resources` values must be
integers there (expressions such as `3*attempt` are rejected by the API).

Failure handling, measured with one cell running out of memory among 6
(`mem_mb = 1000 * attempt`, `retries: 2`):

| Mode | First attempt | Retry |
|---|---|---|
| array, plugin 2.8.0 | all 6 tasks reported failed | 6 single jobs with 2 GB |
| array, patched plugin | only the OOM task failed | that cell alone as a single job with 2 GB, submitted within a minute |
| pack of 6 (serial) | the whole pack failed | the whole pack again with 2 GB for all, all 6 cells re-run |

Once arrays are usable: one array per resource set, so a positive control
(whole plate in one well) runs as its own job. Memory and runtime functions
should round up (1 GB / 5 min steps) so that normal cells share one array.

Rule-level option, not done here: `plot_SV_calls` (48 jobs per sample, ~1 min,
each re-reading the counts) could loop over chromosomes in one job per
(sample, method) instead of being packed.
