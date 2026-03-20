# giab-variant-curator-agent

> Exploratory work: this repository is in active development and is not ready for general use yet. If you are interested in contributing, please contact me or create an issue.

`giab-variant-curator-agent` is a CLI-first structural variant discrepancy review workflow. The current implementation lives in the `sv_curation_cli` Python package and imports a sampled discrepancy TSV plus IGV desktop sessions, renders per-view evidence images, runs model-backed curation or OpenAI Batch preparation, and writes evaluation/report/export outputs into a per-run workspace.

## Current Implementation

Implemented today:
- structural-variant workflow only
- one render profile: `pacbio-core`
- required rendered evidence: `ref_pacbio` plus any available `mat_pacbio` / `pat_pacbio` panels with coordinates in the input TSV
- optional rendered evidence: `ref/mat/pat_element_long`
- curation backends: OpenAI Responses API via the official Python SDK, OpenAI Batch, Codex CLI, and `--dry-run`
- post-processing commands: `ingest-batch-results`, `evaluate`, `dashboard`, `report`, `export`, and `audit`

Not implemented yet:
- small-variant workflows
- additional render profiles beyond `pacbio-core`
- general manifest-driven session derivation outside the current GRCh38 structural-variant pilot
- production-trustworthy model decisions

## Install

```bash
pip install -e .
```

Run tests:

```bash
python3 -m unittest discover -s tests -p 'test_*.py' -v
```

Show CLI help:

```bash
python3 curate_sv.py --help
```

After editable install, the same CLI is also available as `curate-sv`.

## Progress Logging

- Commands now emit timestamped progress messages to `stderr` by default and keep their final machine-readable JSON on `stdout`.
- Use `--quiet` to suppress progress output entirely when another tool is parsing the CLI output.
- Use `--verbose` to include extra detail for skipped cases, fallbacks, and auxiliary file writes.

Examples:

```bash
# Default: JSON on stdout, progress on stderr
python3 curate_sv.py render --run-id demo_run --profile pacbio-core

# Silence progress logs for machine-only use
python3 curate_sv.py --quiet report --run-id demo_run

# Show extra detail while debugging a run
python3 curate_sv.py --verbose curate --run-id demo_run --model gpt-4.1 --dry-run
```

## Workflow

```bash
# 1) Import run inputs
python3 curate_sv.py import \
  --run-id demo_run \
  --sampled-tsv /path/sampled_variant_tbl.tsv \
  --ref-session /path/ref.xml \
  --mat-session /path/mat.xml \
  --pat-session /path/pat.xml \
  --session-manifest /path/hg002_q100_sources.draft.yaml \
  --comparison-vcf /path/comparison.vcf.gz \
  --comparison-vcf-index /path/comparison.vcf.gz.tbi

# 2) Render evidence snapshots
python3 curate_sv.py render --run-id demo_run --profile pacbio-core --workers 4

# Increase IGV Java heap for heavy remote sessions
python3 curate_sv.py render --run-id demo_run --profile pacbio-core \
  --workers 1 --igv-heap-gb 16

# Minimal alignment-only render for heavy remote sessions
python3 curate_sv.py render --run-id demo_run --profile pacbio-core \
  --workers 1 --igv-heap-gb 16 --tech-evidence-only

# Optional Element Long snapshots
python3 curate_sv.py render --run-id demo_run --profile pacbio-core \
  --include-element-long --workers 4

# Reuse the manifest copied at import time, or override it here
python3 curate_sv.py render --run-id demo_run --profile pacbio-core \
  --session-manifest /path/hg002_q100_sources.draft.yaml

# 3) Curate with OpenAI Responses API
OPENAI_API_KEY=... python3 curate_sv.py curate --run-id demo_run --model gpt-4.1

# 3b) For slower long-running reasoning models, use background mode and polling
OPENAI_API_KEY=... python3 curate_sv.py curate \
  --run-id demo_run \
  --model gpt-5.4 \
  --background \
  --poll-interval-sec 2

# Local dry-run without API calls
python3 curate_sv.py curate --run-id demo_run --model gpt-4.1 --dry-run

# Local Codex CLI pilot with per-case checkpointing
python3 curate_sv.py curate --run-id demo_run \
  --model gpt-5-codex --backend codex-cli --max-cases 5

# 4) Prepare batch requests for larger runs
python3 curate_sv.py curate-batch --run-id demo_run --model gpt-4.1

# 5) Submit the prepared batch to OpenAI
OPENAI_API_KEY=... python3 curate_sv.py curate-batch \
  --run-id demo_run --model gpt-4.1 --submit

# 6) Ingest batch output from the API
OPENAI_API_KEY=... python3 curate_sv.py ingest-batch-results --run-id demo_run

# 7) Ingest batch output from a local JSONL file
python3 curate_sv.py ingest-batch-results --run-id demo_run \
  --results-jsonl /path/output.jsonl

# 8) Evaluate against adjudicated labels
python3 curate_sv.py evaluate --run-id demo_run --labels /path/adjudicated_labels.jsonl

# 9) Export results
python3 curate_sv.py export --run-id demo_run --outdir /tmp/sv_exports --formats tsv,jsonl

# 10) Audit completeness
python3 curate_sv.py audit --run-id demo_run

# 11) Print a compact run report
python3 curate_sv.py report --run-id demo_run

# 12) Generate a static HTML dashboard for evaluate results
python3 curate_sv.py dashboard --run-id demo_run

# Rebuild the dashboard with an explicit labels file and custom output path
python3 curate_sv.py dashboard --run-id demo_run \
  --labels /path/adjudicated_labels.jsonl \
  --out /tmp/demo_run_dashboard.html
```

## Run Workspace

By default each run lives under `./sv_curation_runs/<run-id>/`.

Important subdirectories:
- `inputs/`: copied TSV, sessions, optional manifest, optional comparison VCF
- `state/cases.jsonl`: per-case state machine and curation results
- `derived_sessions/`: filtered IGV session XML files used for rendering
- `artifacts/snapshots/`: rendered PNG evidence images
- `artifacts/fallback/`: optional `samtools tview` text fallbacks
- `artifacts/dashboard/`: generated static HTML evaluation dashboards
- `artifacts/batch_scripts/`: generated IGV batch scripts
- `batch/requests/`: prepared OpenAI Batch JSONL requests
- `batch/results/`: downloaded batch result and error files

## Operational Notes

- Required TSV columns are validated during `import`.
- `ref` should use a GRCh38 session. If `mat` or `pat` loci use `*_MATERNAL` or `*_PATERNAL` contigs, those views must use an assembly-space session. A shared combined maternal/paternal assembly session is accepted.
- `import` rejects BAM/CRAM resources that are neither streamable URLs nor existing local files unless `--allow-unresolved-resource-paths` is set.
- `render` auto-detects the IGV launcher from `CURATE_SV_IGV`, then `igv.sh`, then `igv`.
- `render` uses the genome declared by each source session; it does not force all views to `hg38`.
- In `mat` and `pat` assembly-space panels, clean read alignments support the assembly haplotype itself. Use the labeled variant/context tracks, or their absence in a clean panel, to judge whether that haplotype differs from reference or looks reference-like at the locus.
- The default render track mode is named `full`, but it is still a filtered session. Without a supported manifest, the derived session keeps the requested technology's alignment/coverage tracks, reference sequence, variant tracks, and obvious benchmark tracks only.
- Richer benchmark/context preservation currently requires a supported YAML session manifest, and that wiring is limited to the GRCh38 structural-variant pilot blueprints used by `pacbio-core`.
- `render --tech-evidence-only` strips the derived session down to one technology-specific coverage/alignment pair plus reference sequence.
- Missing `mat` or `pat` coordinates in the TSV do not make the case fail. The renderer generates all available panels, and curation records the missing haplotype panel as unavailable evidence instead of negative evidence.
- Missing required render artifacts for the reference panel, or for any haplotype panel that does have coordinates, produce `render_status=failed`; later `curate` and `curate-batch` treat those cases as `curation_status=skipped`.
- Progress logging is intentionally sent to `stderr` so shell pipelines or wrappers can keep consuming the final JSON object from `stdout`.
- `curate --backend=openai` now uses the official `openai` Python SDK plus the Responses API instead of a raw `/v1/chat/completions` request.
- `curate --background` submits each case with OpenAI background mode, polls until the response reaches a terminal state, and stores the response id in `state/cases.jsonl` so interrupted runs can resume polling instead of re-submitting the case.
- Direct curation and batch curation now request structured per-panel outputs: `ref_panel_assessment`, `mat_panel_assessment`, and `pat_panel_assessment`, plus the higher-level `rationale_text` and `evidence_summary`.
- `curate` checkpoints `state/cases.jsonl` and `run.json` after each terminal case outcome. Reruns skip already-complete cases unless `--force`, failed cases are retried by default, and in-flight background responses are resumed when a stored response id is present.
- `curate-batch` skips cases missing required available artifacts and stores request JSONL files under `batch/requests/`.
- `ingest-batch-results` accepts a local JSONL file or downloads from the OpenAI Batch API. After ingest, `report` and `evaluate` retain the batch backend/model/prompt metadata.
- `curate-batch` supports `--image-mode data-url` and `--image-mode url` with `--image-url-prefix`.
- `evaluate` accepts JSONL, JSON, TSV, or CSV labels files with `case_id` plus `expected_decision` (or `expected_label` / `label` / `decision`).
- `dashboard` builds a static HTML file for browsing labeled cases, predicted vs expected classification, correctness, per-panel assessments, `rationale_text`, and per-case metadata. The table is meant for qualitative prompt review after `evaluate`, especially when you need to slice failures by classification or metadata fields such as `SVTYPE`.
- `dashboard --labels` lets you point at a labels file directly. If `--labels` is omitted, it reuses `labels_path` from the latest `evaluate` state.
- `dashboard --out` writes the HTML wherever you want; otherwise it defaults to `artifacts/dashboard/<run-id>_evaluate_dashboard.html`.
- `OPENAI_API_KEY` is required for real `curate`, `curate-batch --submit`, and API-backed batch-result download. It is not required for `--dry-run` or `--backend codex-cli`.

## Recommended Eval Loop

Recommended approach for prompt optimization and context engineering:
- Keep a small adjudicated gold subset outside of production runs. Start with enough cases to cover `DEL` and `INS`, both discrepancy directions, and repeat-heavy or ambiguous loci.
- Use direct `curate` runs, not Batch, for prompt iteration. Background mode is the preferred non-batch path for slower models because each case stays individually inspectable and resumable.
- Treat the built-in `evaluate` command as the repo-local regression gate. Compare prompt versions on the same labeled subset before running larger experiments.
- Track agreement overall, by `SVTYPE`, and by difficult-region bucket. The current `evaluate` command already reports those slices; use them to decide whether a prompt change actually helped.
- Use the static `dashboard` output as the qualitative companion to `evaluate`. Review mismatches by predicted label, expected label, and metadata so prompt changes are tied back to concrete `rationale_text` failure modes rather than just aggregate metrics.
- Use the structured panel fields in qualitative review and graders. `ref_panel_assessment`, `mat_panel_assessment`, and `pat_panel_assessment` are intended to expose the exact panel-level interpretation that led to the final decision.
- Version more than the prompt text. Keep model name, prompt version, track mode, and any evidence-packaging change together so later comparisons stay interpretable.
- Use OpenAI Datasets/Evals/Graders once the local loop is stable. A good first setup is exact-match grading for `decision` plus a second grader that checks rationale hygiene: mention `ref`, `mat`, and `pat`, name the decisive panel when there is one, and avoid claims that are not grounded in visible evidence.
- Use Prompt Optimizer only after the graders reflect the failure modes you actually care about. Optimizing against a weak grader will move the system in the wrong direction.
- Do not start with Agents SDK or agent evals for this workflow. The current task is still a mostly single-call multimodal classifier; classic dataset-plus-eval loops are the better fit. Revisit agent-style evals only if curation becomes a true multi-step tool-using workflow.

## Status

- The code path with the strongest test coverage is the structural-variant `pacbio-core` workflow exercised by `tests/test_cli.py`.
- Prompting has already been upgraded to the current assembly-aware haplotype-guidance variants, including explicit `ref` / `mat` / `pat` evidence labels, structured per-panel assessment fields, and guidance that assembly-space `mat` / `pat` panels support the assembly haplotype sequence rather than acting like generic reference-space views.
- The included docs under `docs/` remain forward-looking drafts in places. Only the `stvar_pacbio_grch38` and `stvar_element_long_grch38` manifest blueprints are consumed by the current render pipeline.
- Model output should still be treated as experimental. Use `evaluate`, `audit`, and `report` to measure runs; do not treat current model decisions as trusted curation without external validation.

See `NEXT_STEPS.md` for the remaining implementation and evaluation gaps.
