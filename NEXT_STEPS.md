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

## Curation Notes

- Capture known systematic sequencing errors and technology-specific biases in the prompt and evaluation notes, so the model can distinguish likely biology from likely assay or alignment artifacts.
- Add explicit guidance for repeat-heavy loci, especially when indels or breakpoint placement can move within tandem repeat structure without changing the underlying event interpretation.
- Test larger snapshot windows for difficult loci, because narrow windows can hide repeat context, neighboring misalignments, and breakpoint ambiguity that become visible when more flanking sequence is shown.
- Use the BED and track context already present in the IGV session to explain the genomic setting of each call, including repeat annotations, segmental duplications, odd regions, benchmark regions, and any other stratification tracks that help explain why a locus is difficult.
- Pass genomic-context summaries to the model as text instead of expecting it to infer everything from the image alone.
- Consider adding both a local evidence view and a wider context view for the same locus when generating future snapshots.
- Bring in other non-image evidence where useful, including benchmark and comparison VCF fields, SV type and size, tandem repeat annotations from the discrepancy TSV, nearby variant structure, and any assembly- or haplotype-derived context that clarifies whether the benchmark or comparison callset is more plausible.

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
