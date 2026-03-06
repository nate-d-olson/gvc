# Next Steps

## Summary

The rendering and batch-orchestration parts of the CLI are working for the current GRCh38 plus Manta test set. The main problem is decision quality: the model is not yet making correct SV curation calls consistently, even though `ref`, `mat`, and `pat` images are available.

## Immediate Work

- Improve prompt structure so each evidence image is explicitly labeled as `ref`, `mat`, or `pat`, and tied to the corresponding locus.
- Make the prompt tell the model how haplotype evidence should affect the decision, not just that images are present.
- Include clearer instructions for reconciling benchmark and comparison evidence against haplotype-resolved alignments.
- Version the prompt so test runs can be compared across prompt revisions.

## Evidence Packaging

- Change batch payload construction so the user message does not send unlabeled image blocks only.
- Precede each image with a short text item describing the genome view (`ref`, `mat`, `pat`).
- Precede each image with a short text item describing the technology (`PacBio`).
- Precede each image with a short text item describing the locus string used for the snapshot.
- Preserve image ordering, but stop relying on ordering alone to carry meaning.
- Consider adding optional Element Long Insert evidence only after PacBio-only prompting is producing stable results.

## Evaluation Plan

- Create a small adjudicated validation subset from the current Manta list with expected `benchmark_correct`, `comparison_correct`, or `unsure` labels.
- Re-run the same subset across prompt versions and compare agreement against the expected labels.
- Track overall agreement.
- Track agreement by SV type.
- Track agreement in tandem repeat or difficult regions.
- Track frequency of `unsure`.
- Do not treat full-batch outputs as production-ready until the validation subset shows acceptable agreement.

## Workflow Follow-Ups

- Add a batch status helper so submission, polling, ingest, and export can be run with less manual bookkeeping.
- Add a compact per-run report summarizing rendered cases, skipped cases, prompt version, model, and batch outcome.
- Keep missing-locus rows as explicit skips in exports and reports so they do not look like model failures.
