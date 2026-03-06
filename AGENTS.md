# AGENTS.md

Guidance for coding agents working in this repository.

## Project Summary

`sv_curation_cli` is a CLI-first structural variant curation workflow.

Current scope:
- import discrepancy TSVs and IGV desktop session XML files
- render IGV evidence snapshots for `ref`, `mat`, and `pat`
- prepare or submit OpenAI Batch requests for curation
- ingest batch results and export TSV/JSONL outputs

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
- `OPENAI_API_KEY` is required for real `curate` or `curate-batch --submit` flows.
- Large remote IGV sessions are more stable with:

```bash
python3 curate_sv.py render --igv-heap-gb 16 --workers 1
```

## Repo Conventions

- `_runs/` is runtime state, not source.
- `_smoke_runs/`, build outputs, caches, and local test data should not be committed.
- Keep input data paths configurable through CLI args; do not hardcode local dataset paths in source.
- Treat missing required loci or missing required rendered artifacts as `curation_status=skipped`, not `failed`, unless behavior is explicitly changed.

## Current Known Status

- The GRCh38 example session has been tested against the Manta sampled TSV.
- Rendering works for the current PacBio path.
- Batch orchestration works.
- Current model decision quality is not good enough for trusted curation output.
- The next iteration should focus on prompt quality and evidence packaging, especially making the model use `mat` and `pat` evidence explicitly.

See `README.md` for the operational workflow and `NEXT_STEPS.md` for the follow-up plan.
