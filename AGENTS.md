# AGENTS.md

Guidance for coding agents working in this repository.

## Project Summary

`giab-variant-curator-agent` is a CLI-first structural variant curation workflow. The current Python package name remains `sv_curation_cli`.

Current scope:
- import discrepancy TSVs and IGV desktop session XML files
- render required `ref` PacBio snapshots plus any available `mat` and `pat` PacBio snapshots
- optionally render `ref`, `mat`, and `pat` Element Long snapshots
- run curation via OpenAI, OpenAI Batch, Codex CLI, or `--dry-run`
- ingest batch results, evaluate runs, generate static HTML dashboards, export TSV/JSONL outputs, audit completeness, and print compact run reports

Primary implementation is in `sv_curation_cli/cli.py`.

## Core Commands

Install in editable mode:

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

## Runtime Requirements

- `igv` or `igv.sh` must be on `PATH` for real rendering.
- `samtools` is optional and only used for the fallback text view.
- `OPENAI_API_KEY` is required for real OpenAI-backed `curate`, `curate-batch --submit`, or API-backed `ingest-batch-results`.
- Large remote IGV sessions are more stable with:

```bash
python3 curate_sv.py render --igv-heap-gb 16 --workers 1
```

## Repo Conventions

- `sv_curation_runs/` is runtime state, not source.
- Older notes may still mention `_runs/`; the current default workspace root is `sv_curation_runs/`.
- `_smoke_runs/`, build outputs, caches, and local test data should not be committed.
- Keep input data paths configurable through CLI args; do not hardcode local dataset paths in source.
- Missing `mat` or `pat` coordinates do not make a case fail. Render and curation should use every available coordinate system, and missing haplotype panels should be treated as unavailable evidence rather than negative evidence.
- Missing required available render artifacts still leave `render_status=failed`; downstream `curate` and `curate-batch` convert those cases to `curation_status=skipped`.
- CLI progress logging belongs on `stderr`, not `stdout`. Final command JSON remains on `stdout` for automation, and the global `--quiet` / `--verbose` flags are the intended knobs for suppressing or expanding progress detail.
- When prompt or evidence changes affect qualitative review, keep `dashboard` output in mind alongside `evaluate`. The dashboard is the built-in way to inspect `rationale_text` by predicted class, expected class, and metadata without re-querying run state manually.

## Current Known Status

- Only the structural-variant `pacbio-core` render profile is implemented.
- Manifest-based track preservation is a narrow pilot. The current render path only consumes the `stvar_pacbio_grch38` and `stvar_element_long_grch38` blueprints for GRCh38 sessions.
- Prompting has already been upgraded to the current assembly-aware haplotype-guidance variants. In `mat` / `pat` assembly-space panels, clean read alignments support the assembly haplotype, labeled variant/context tracks or their absence indicate whether that haplotype is non-reference or reference-like, and the structured output now includes explicit `ref_panel_assessment`, `mat_panel_assessment`, and `pat_panel_assessment` fields.
- Rendering, direct curation, batch orchestration, evaluation, dashboard generation, reporting, and export all have unit-test coverage.
- Current model decision quality is still not good enough for trusted curation output.

See `README.md` for the operational workflow and `NEXT_STEPS.md` for the remaining gaps.
