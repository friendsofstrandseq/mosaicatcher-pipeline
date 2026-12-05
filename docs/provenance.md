# Run provenance

Every output folder records what was run on it, invocation after invocation, in
`<data_location>/<sample>/config/provenance/`:

| file | content |
|---|---|
| `invocations.jsonl` | one JSON line per Snakemake invocation, append only |
| `manifest.json` | current state of the folder: `run_id`, last invocation, last successful invocation, software, reference, key outputs |
| `config/<sha12>.yaml` | effective configuration, content-addressed: one file per distinct configuration |
| `envs/<hash>.txt` | packages of a host conda environment (`name-version-build`), read once from `conda-meta/` |
| `.running/<invocation_id>.json` | invocation in progress (removed at its end) |

It complements `config/pipeline_version` (version stamp, one version per folder)
with the full history. The data stays with the results, never in the pipeline
code directory.

The config snapshots that rules write once, `config/config.yaml` and the
configuration section of `config/run_summary.txt`, are refreshed by the same
handlers (at `onstart`, at the end, and on "Nothing to be done") when the
configuration changed, so that they always show the configuration of the last
invocation (#143). Their content is the one their rule writes, after a header
with the `config_sha256` and the archived copy. Only existing files are
rewritten. Their only consumer, `final_results`, takes them as `ancient()`, so
no job is rerun. (`config/config_ashleys.yaml` is not refreshed: it is also an
input of the ashleys publishdir copy.)

Disable with `--config provenance=False`.

## When it is written

| situation | record |
|---|---|
| run that executes jobs | `.running/<id>.json` at `onstart`, then one line in `invocations.jsonl` at `onsuccess` / `onerror` |
| "Nothing to be done" | one line, `status: nothing_to_be_done` (no handler runs: a log handler catches the message) |
| process killed (SIGKILL, node failure, out of memory) | the next invocation that can prove the process is gone turns the left `.running/<id>.json` into a line with `status: interrupted`, `end: null`, `recovered_by`. Proof: on the same host, no process with its pid; on another host, `sacct` reports the end of the SLURM job that ran it on that node. Without proof (e.g. a controller on another login node) the file stays |
| dry-run, `--lint`, `list_commands`, SLURM job processes | nothing |
| error before the first job (DAG, missing input, version stamp check) | nothing: no job ran on the folder |

Statuses: `success`, `incomplete` (Snakemake reported success but final outputs
are missing, the check of the notification e-mail (#172); they are listed in
`missing_outputs`), `error` (at least one job failed), `interrupted` (Ctrl-C,
SIGTERM/`scancel` of the Snakemake process, or killed), `nothing_to_be_done`.

A provenance problem never stops a run: it is logged as a warning
(`provenance: ... failed (the run is not affected)`).

## Cost

Everything is collected once per invocation in the main Snakemake process and
written to each sample folder:

- 3-5 short `git` calls on the pipeline checkout (`--no-optional-locks`: no
  write in the repository);
- with apptainer, one `apptainer inspect --json` on the cached image (~0.1 s,
  reads the SIF descriptors only, no container started);
- with the SLURM executor, one grouped `sacct --name=<SLURM run id>` at the end
  (never one call per job);
- `stat` of the key outputs and a sha256 of the small tables only (SV calls,
  stats, labels, config; files above 20 MB, BAM, FASTQ, PDF and images are never
  hashed);
- the jobs per rule come from Snakemake's in-memory DAG and scheduler.

The cost of each invocation is in its record (`cost_s`).

## `invocations.jsonl`

One line per invocation (`schema_version` 0.1.0). Main fields:

| field | content |
|---|---|
| `run_id` | UUID of the folder, created at its first invocation, then stable |
| `invocation_id` | UUID of this Snakemake invocation; the same in every sample folder it processed |
| `previous_invocation_id` | previous line of this folder |
| `status`, `start`, `jobs_start`, `end`, `duration_s` | `start`: Snakefile parsing; `jobs_start`: `onstart` |
| `sample`, `samples`, `data_location` | this folder, all samples of the invocation |
| `agent` | user, host, pid; `slurm_job_id` when Snakemake itself runs in a SLURM job |
| `pipeline` | `version` (VERSION file), `commit`, `describe`, `tag`, `dirty`, `modified_files`, `dirty_ignored_files`, `branch`, `remote` (without the credentials of its URL), `path` |
| `engine` | Snakemake, Python and Snakemake plugin versions |
| `launcher` | `type` (`snakemake-cli` or `watcher`), `argv`, `cwd`, `profile` |
| `settings` | effective settings as Snakemake resolved them (CLI, profile or Python API): `configfiles`, `config_overrides` (`--config`), `software_deployment`, `conda_prefix`, `apptainer_prefix`, `apptainer_args`, `executor`, `targets`, `forcerun`, `rerun_triggers`, `keep_going`, `retries`, `cores`, `jobs`, `default_resources` |
| `config_sha256`, `config_file` | hash of the effective configuration and its archived copy |
| `config_changes` | `{key: [previous, new]}` against the previous invocation of the folder |
| `container` | with apptainer: `uri`, `image_path`, `digest` (registry digest recorded by apptainer at pull), `revision` (git commit of the image build), `version`, `created`, `conda_env_hash` |
| `conda_envs` | per env: `file`, `hash`, `address`, `in_container`, and for host envs `packages_file` (inside the image, packages are in `config/conda_export/`) |
| `reference` | `assembly`, `fasta`, `bsgenome`, `fai` (`path`, `md5`, `size`) |
| `cell_selection` | the config keys that decide which cells are analysed |
| `version_stamp` | content of `config/pipeline_version` |
| `jobs` | `planned`, `finished`, `failed`, `retries`, and `per_rule` |
| `slurm` | per rule: SLURM jobs, states, elapsed seconds, core-hours, max RSS (one `sacct`) |
| `slurm_efficiency_report` | path of the SLURM plugin's efficiency report, when enabled |
| `cost_s` | time spent by provenance in this invocation |

`pipeline.dirty` is true when a tracked file of the pipeline is modified.
`modified_files` lists every modified tracked file; those outside the pipeline
(`.claude/`, `.vscode/`, `.idea/`: editor and assistant settings) are also
listed in `dirty_ignored_files` and do not make the checkout dirty. Untracked
files and submodules (`workflow/data`, `.tests`) are not considered.

## `manifest.json`

Rewritten at the end of every invocation:

- `schema_version`, `run_id`, `sample`, `data_location`, `updated`;
- `pipeline_version` (content of `config/pipeline_version`) and its path;
- `last_invocation`, `last_successful_invocation` (id, status, times, version,
  commit, config);
- `software` (pipeline, Snakemake, container, conda envs), `reference`,
  `cell_selection`, `effective_config`;
- `outputs`: key outputs with `role`, relative `path`, `size`, `mtime`, and a
  `sha256` for small tables; directories with many files (BAM, SV-call plots)
  as one entry with `files` and total `size`.

It is the per-sample base of the data contract of #144 (`manifest.json`,
`samples.tsv`, `cells.tsv` per run).

## Mapping to Workflow Run RO-Crate

The records are plain JSON so that a converter (or the official
`snakemake-report-plugin-rocrate` once fixed) can build a
[Workflow Run RO-Crate](https://w3id.org/ro/wfrun) later, regenerated from the
raw records when the profiles change (current: WRROC 0.6 on RO-Crate 1.3). One
crate per folder: root `Dataset` = the folder; one `CreateAction` per
invocation; the outputs of `manifest.json` as `File` entities.

| record field | WRROC entity / property |
|---|---|
| `run_id` | root `Dataset` `identifier` (`urn:uuid:<run_id>`) |
| `invocation_id` | `@id` of the workflow `CreateAction` (`#<invocation_id>`); `OrganizeAction` of the engine with `result` → that action (Provenance Run Crate) |
| `start` / `end` | `CreateAction` `startTime` / `endTime` |
| `status` | `actionStatus`: `success`, `nothing_to_be_done` → `http://schema.org/CompletedActionStatus`; `error`, `interrupted`, `incomplete` → `FailedActionStatus` (+ `error`) |
| `agent.user` | `agent` → `Person` (`#user-<name>`, ORCID when known) |
| `agent.host`, `slurm_job_id` | `PropertyValue` in `CreateAction` `environment` |
| `engine.snakemake` | `OrganizeAction` `instrument` → `SoftwareApplication` `#snakemake`, `version` |
| `engine.plugins`, `engine.python` | `softwareRequirements` → `SoftwareApplication` of the engine |
| `pipeline.version`, `tag` | `ComputationalWorkflow` (`workflow/Snakefile`) `version` |
| `pipeline.commit`, `remote` | `ComputationalWorkflow` `codeRepository`, `url` = commit permalink |
| `pipeline.dirty` | no term: `version` suffix `+dirty` and a `PropertyValue` |
| `launcher.argv`, `settings` | `OrganizeAction` `description` (command) and `object` → `PropertyValue` per option |
| `launcher.profile` | `File` (YAML) in `OrganizeAction` `object` |
| `settings.configfiles` | `File` in `CreateAction` `object`, `exampleOfWork` → `FormalParameter` |
| `config_file`, `config_sha256` | `File` (`encodingFormat` `application/yaml`, `sha256`) in `object` |
| `config_changes` | not modelled: derived from successive `object` configs |
| `container` | `CreateAction` `containerImage` → `ContainerImage` (`additionalType` `SIFImage`/`DockerImage`, `registry` `ghcr.io`, `name`, `tag`, `sha256` = `digest`) |
| `conda_envs` | `SoftwareApplication` per package (`packages_file`), env YAML as `buildInstructions` |
| `settings.conda_prefix`, `apptainer_prefix` | `PropertyValue` in `OrganizeAction` `object` |
| `reference` | `File` (FASTA, `.fai` with md5 as `PropertyValue`) in `object`, `exampleOfWork` → `FormalParameter` `reference`; `assembly` as `PropertyValue` |
| `cell_selection` | `PropertyValue` per key, `exampleOfWork` → `FormalParameter` |
| `jobs`, `slurm` | aggregate: this record attached as a `File` (`about` → the action); per-job `CreateAction` need `.snakemake/metadata` (Provenance Run Crate) |
| `manifest.outputs` | `File` (`@id` = relative path, `contentSize`, `dateModified`, `sha256`), listed in `result`; `role` → `exampleOfWork` → `FormalParameter` |
