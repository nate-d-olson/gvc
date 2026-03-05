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
  --comparison-vcf /path/comparison.vcf.gz \
  --comparison-vcf-index /path/comparison.vcf.gz.tbi

# 2) Render evidence snapshots
python3 curate_sv.py render --run-id demo_run --profile pacbio-core --workers 4

# Increase IGV Java heap (helps with large remote sessions)
python3 curate_sv.py render --run-id demo_run --profile pacbio-core --workers 1 --igv-heap-gb 16

# Optional element long insert snapshots
python3 curate_sv.py render --run-id demo_run --profile pacbio-core --include-element-long --workers 4

# 3) Curate with AI
OPENAI_API_KEY=... python3 curate_sv.py curate --run-id demo_run --model gpt-4.1

# Local dry-run (no API)
python3 curate_sv.py curate --run-id demo_run --model gpt-4.1 --dry-run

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
- Required evidence for successful case rendering: `ref_pacbio`, `mat_pacbio`, `pat_pacbio`.
- Optional `element_long` outputs are generated only when matching tracks are present.
- If IGV rendering fails, optional `samtools tview` fallback text artifacts are attempted when configured.
- `render` auto-detects IGV launcher from `CURATE_SV_IGV`, then `igv.sh`, then `igv` on `PATH`.
- Import fails fast when BAM/CRAM resource paths are neither streamable URLs nor existing local files.
- Optional comparison callset files can be copied into run inputs via `--comparison-vcf` and `--comparison-vcf-index`.
- Batch request files are stored under `batch/requests/`, and ingested outputs under `batch/results/`.
- `curate-batch` supports `--image-mode data-url` (default) and `--image-mode url` with `--image-url-prefix`.

## Tests

```bash
python3 -m unittest discover -s tests -p 'test_*.py' -v
```
