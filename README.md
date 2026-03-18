# SV Curation CLI

CLI-first structural variant curation workflow using:
- sampled discrepancy TSV from existing GIAB pipelines
- IGV Desktop session XML inputs for `ref`, `mat`, `pat`
- IGV batch snapshot rendering (PacBio-first, optional Element Long Insert)
- OpenAI model curation decisions (or `--dry-run` for local testing)

## Commands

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

# Increase IGV Java heap (helps with large remote sessions)
python3 curate_sv.py render --run-id demo_run --profile pacbio-core --workers 1 --igv-heap-gb 16

# Minimal alignment-only render for heavy remote sessions
python3 curate_sv.py render --run-id demo_run --profile pacbio-core \
  --workers 1 --igv-heap-gb 16 --tech-evidence-only

# Optional element long insert snapshots
python3 curate_sv.py render --run-id demo_run --profile pacbio-core --include-element-long --workers 4

# Existing runs can opt into manifest-based derived sessions at render time
python3 curate_sv.py render --run-id demo_run --profile pacbio-core \
  --session-manifest /path/hg002_q100_sources.draft.yaml

# 3) Curate with AI
OPENAI_API_KEY=... python3 curate_sv.py curate --run-id demo_run --model gpt-4.1

# Local dry-run (no API)
python3 curate_sv.py curate --run-id demo_run --model gpt-4.1 --dry-run

# Local Codex CLI pilot with per-case checkpointing
python3 curate_sv.py curate --run-id demo_run \
  --model gpt-5-codex --backend codex-cli --max-cases 5

# 3b) Prepare batch requests for large runs
python3 curate_sv.py curate-batch --run-id demo_run --model gpt-4.1

# 3c) Submit prepared batch to OpenAI
OPENAI_API_KEY=... python3 curate_sv.py curate-batch \
  --run-id demo_run --model gpt-4.1 --submit

# 3d) Ingest batch output (download via API)
OPENAI_API_KEY=... python3 curate_sv.py ingest-batch-results --run-id demo_run

# 3e) Ingest batch output from local JSONL file
python3 curate_sv.py ingest-batch-results --run-id demo_run --results-jsonl /path/output.jsonl

# 4) Export results
python3 curate_sv.py export --run-id demo_run --outdir /tmp/sv_exports --formats tsv,jsonl

# 5) Audit completeness
python3 curate_sv.py audit --run-id demo_run
```

## Notes

- Required input columns are validated at `import` time.
- `ref` should use a GRCh38 session. When `mat` and `pat` loci are on `*_MATERNAL` / `*_PATERNAL` contigs, those views should use an assembly-space session. That can be a shared combined maternal/paternal assembly session as long as its reference FASTA contains both haplotypes.
- Required evidence for successful case rendering: `ref_pacbio`, `mat_pacbio`, `pat_pacbio`.
- Cases missing required loci or rendered artifacts are marked `curation_status=skipped` and excluded from batch requests.
- Optional `element_long` outputs are generated only when matching tracks are present.
- If IGV rendering fails, optional `samtools tview` fallback text artifacts are attempted when configured.
- `render` auto-detects IGV launcher from `CURATE_SV_IGV`, then `igv.sh`, then `igv` on `PATH`.
- Import rejects obviously mismatched GRCh38 `mat`/`pat` sessions for assembly-space loci.
- `render` now uses the genome declared by each session instead of forcing `hg38` for all views, so assembly-space `mat` and `pat` sessions keep their own reference genomes in the generated IGV batch scripts.
- `render --tech-evidence-only` strips derived sessions down to a single technology-specific coverage/alignment pair plus reference sequence. This is useful when remote benchmark/context tracks make IGV batch rendering too heavy.
- Import fails fast when BAM/CRAM resource paths are neither streamable URLs nor existing local files.
- Optional comparison callset files can be copied into run inputs via `--comparison-vcf` and `--comparison-vcf-index`.
- Optional session manifests can be copied into run inputs via `--session-manifest`; current manifest wiring is a narrow pilot for the `pacbio-core` structural-variant flow and uses the `stvar_*_grch38` blueprints to preserve benchmark/context tracks in GRCh38-derived sessions. Assembly-space `mat`/`pat` sessions currently fall back to technology-based filtering until assembly-specific blueprints are added.
- Batch request files are stored under `batch/requests/`, and ingested outputs under `batch/results/`.
- `curate-batch` supports `--image-mode data-url` (default) and `--image-mode url` with `--image-url-prefix`.
- `curate` supports `--max-cases` and checkpoints `cases.jsonl` plus `run.json` after each terminal case outcome, so long Codex/OpenAI runs can be resumed safely.

## Current Status

- As of March 6, 2026, the GRCh38 example session was tested against `ucla-manta_sampled_variant_tbl.tsv`.
- The canonical run is `ucla_manta_20260305` under `_runs/`.
- Rendering is operational for the current PacBio workflow.
- `37` cases rendered successfully with `ref`, `mat`, and `pat` PacBio snapshots.
- `3` cases were skipped because paternal coordinates were missing in the sampled TSV (`pat_chr/pat_start/pat_end = NA`).
- Batch request generation is operational for the renderable subset.
- `latest_requests.jsonl` contains `37` requests for the current run.
- Current AI curation quality is not yet acceptable.
- The batch execution path works, but the resulting decisions are not reliable enough for use as curation output.
- The most likely gap is evidence packaging and prompting, especially making the model use `mat` and `pat` alignments explicitly rather than treating the evidence as mostly reference-only context.

## Next Steps

- See `NEXT_STEPS.md` for the follow-on implementation plan before relying on model decisions from this workflow.

## Tests

```bash
python3 -m unittest discover -s tests -p 'test_*.py' -v
```
