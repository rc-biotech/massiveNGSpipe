# Agent curation in massiveNGSpipe: setup

An agent (Claude Code, Codex CLI or Gemini CLI, called as a command) can check the sample labels of new studies
against the source descriptions and propose corrections. It is off until you create an agent config file. The agent
never changes a sheet: it produces a fixes table you review and apply.

## 1. Create agent.yml

Copy the example and edit it:

```r
dir.create(file.path(config$project, "agent"))
file.copy(system.file("agent", "agent.example.yml", package = "massiveNGSpipe"),
          file.path(config$project, "agent", "agent.yml"))
```

Where massiveNGSpipe looks, first hit wins:

1. `pipeline_config(agent_config = "<file>")`
2. environment variable `MNGSP_AGENT_CONFIG`
3. `<project>/agent/agent.yml` (or `agent.json`): one project
4. `~/.config/massiveNGSpipe/agent.yml`: all your projects

## 2. Settings

| Key | Meaning | Default |
|---|---|---|
| `enabled` | master switch | `false` when the key is missing; the example file sets `true` |
| `backend` | `claude` (`claude -p`), `codex` (`codex exec`), `gemini` (`gemini -p`), `mock` (tests) | `claude` |
| `model` | model name of the backend; `default` = what the CLI is configured to use | `sonnet` |
| `effort` | reasoning effort (codex) | `low` |
| `tools` | `none` (the only mode): the agent gets one text and returns JSON, it cannot read, write or fetch | `none` |
| `timeout_sec` | time limit of one call | 600 |
| `limits.max_runs_per_call` | larger studies are split | 60 |
| `limits.max_packet_chars` | size cap of the text of one study | 60000 |
| `limits.max_cost_usd_per_study`, `max_cost_usd_per_session` | cost caps (claude reports cost; codex and gemini do not, there only `timeout_sec` and `max_studies_per_session` limit a session) | 0.5, 10 |
| `limits.max_studies_per_session`, `max_parallel` | session size | 50, 2 |
| `cache.dir` | study cache; `pipeline_config(study_store =)` wins for online projects | `<project>/agent/study_cache` |
| `cache.helper` | external fetch command called as `<helper> get <kind> <id>`, printing a file path; without it a built-in fetcher is used (3 NCBI requests per second; set the environment variables `ENTREZ_EMAIL` (contact for NCBI) and `ENTREZ_KEY` or `NCBI_API_KEY` (10 per second) if you have them) | none |
| `cache.max_age_days`, `max_mb_per_study` | refetch age of GEO records, size cap | 90, 20 |
| `skills` | `package:metadata-curation` or a folder with `SKILL.md` | packaged skill |
| `extensions` | folders with your own rules, see 4 | none |
| `output_dir` | where fixes tables go | `<project>/agent/curation` |
| `private.allow_local_mode` | allow `mode = "local"` projects (unpublished data) to be sent to the agent's provider | `false` |
| `private.allow_network_fetch` | allow GEO / SRA / Europe PMC lookups of the accessions | `true` |

Unknown keys are an error. The file holds no keys or passwords: log in to the backend CLI itself
(`claude`, `codex login`, `gemini`).

Backends:

- **claude** (Claude Code, `claude -p`): tested. Log in with `claude` once, or set `ANTHROPIC_API_KEY`.
- **codex** (OpenAI Codex CLI, `codex exec`): tested. `codex login`, or `OPENAI_API_KEY`.
- **gemini** (Gemini CLI, `gemini -p ... --output-format json`): written from the public Gemini CLI documentation
  and tested only on recorded example output, **untested against a live account**. Headless use takes the cached
  sign-in, or `GEMINI_API_KEY`, or Vertex AI (`GOOGLE_API_KEY` or `GOOGLE_APPLICATION_CREDENTIALS`, plus
  `GOOGLE_CLOUD_PROJECT` and `GOOGLE_CLOUD_LOCATION`); the CLI also reads `.gemini/.env`. The CLI has no answer
  schema option, so the answer is checked on our side only.

Models: claude `sonnet` is a good default (about USD 0.05 per study of 10 runs); `haiku` is cheaper, `opus` for hard
studies. For codex and gemini give a model name of your account or `default`.

## 3. Pre-test (calls no agent)

```r
config <- pipeline_config(...)
agent_is_found_and_useable(config)
#   ok    agent config file found: <project>/agent/agent.yml
#   ok    backend command 'claude' executable: /usr/bin/claude
#   ...
```

It returns `TRUE` or `FALSE` (attribute `report` has the table). It checks the file, the backend command, skills,
prompt templates, the answer schema, extension folders, that the study cache and output folder are writable, the
limits and the private-data switches. It does not test that you are logged in to the backend.

## 4. Your own rules (extensions)

Do not edit the packaged skill. Put local conventions in a folder and list it under `extensions:`:

```
<ext>/skills/metadata-curation/EXTENSION.md   your rules; they win over the packaged rules
<ext>/decisions/<BioProject>.md               notes on one study, shown to the agent for that study only
```

## 5. Use

```r
curate_metadata(accessions, config, agent = TRUE)        # new studies: draft -> agent check -> validation loop
```

After the accessions are added, the agent writes `<output_dir>/<session>/fixes.csv` (`Run, column, old, new, reason,
source, confidence, status`), `review.csv` (its questions) and `report.md`. Status `proposed` passed all checks;
`review`, `needs_data_verification` (a cell line would change identity: check with data, never from names) and
`needs_read_comparison` (possible duplicate upload) need a person; `rejected_*` rows are not applied. Then:

```r
fixes <- data.table::fread("<output_dir>/<session>/fixes.csv")[status == "proposed"]
sheet_apply_fixes(fixes, project = basename(config$project), dry_run = TRUE)    # look, then dry_run = FALSE
```

## 6. Private data

A project with `mode = "local"` is refused unless `private.allow_local_mode: true`, and its study cache must lie
inside the project folder. With a cloud backend the study text leaves your machine: for unpublished data decide
this deliberately, and set `private.allow_network_fetch: false` so its accessions are not looked up.

## 7. Shared study store

`pipeline_config(study_store = "<folder>")` (or `options(massiveNGSpipe.study_store =)`) makes online projects of
all modalities share one folder per study: the SRA run table (looked up there before downloading) and the agent's
study cache. Local projects never use it.
