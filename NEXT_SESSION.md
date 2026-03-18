# Next Session Pickup

## Current code state

- `curate` now checkpoints after every terminal case outcome and supports `--max-cases`.
- The full test suite passed before wrap-up:

```bash
python3 -m unittest discover -s tests -p 'test_*.py' -v
```

- `ref` should use GRCh38. `mat` and `pat` can share the combined HG002 assembly session when the loci are on `*_MATERNAL` / `*_PATERNAL` contigs.
- `render --tech-evidence-only` exists for heavy remote sessions and was required for the UCLA Manta trial.

## Current UCLA trial state

- Valid run directory:

```text
sv_curation_runs/ucla_manta_codex_cli_20260318
```

- Current run status from `run.json`:
  - `40` total imported cases
  - `37` render-complete
  - `3` render-failed due missing paternal locus / `pat_pacbio`
  - render mode: `tech_evidence_only`
- The three render-failed cases are:
  - `case_00010_30ee6098`
  - `case_00021_a05e6c04`
  - `case_00031_f93ec522`

## First command to run next

Start with a small local Codex pilot now that `curate` can checkpoint:

```bash
python3 curate_sv.py curate \
  --run-id ucla_manta_codex_cli_20260318 \
  --model gpt-5-codex \
  --backend codex-cli \
  --max-cases 5
```

## Things to watch

- If `codex` still errors because of local `model_reasoning_effort = xhigh`, fix `~/.codex/config.toml` or use a wrapper that forces `high`.
- After the 5-case pilot, inspect `sv_curation_runs/ucla_manta_codex_cli_20260318/state/cases.jsonl` and `run.json` before scaling up.
- If the decisions still look weak, the next engineering work is better textual evidence packaging and/or a non-IGV alignment-summary tool.
