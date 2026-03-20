# Next Steps

## Summary

The current codebase now covers the full structural-variant `pacbio-core` loop: import, render, direct curation, batch preparation/submission/ingest, evaluation, export, audit, and reporting. The main remaining problem is still decision quality, not orchestration.

## Highest Priority

- Build and maintain a small adjudicated validation set that is fast to rerun for prompt and evidence changes.
- Treat `evaluate` output as the main gate for prompt revisions rather than relying on anecdotal single-run inspection.
- Use the static evaluation dashboard as the default qualitative review surface so prompt iterations can be traced back to concrete `rationale_text` patterns by decision class and metadata bucket.
- Keep improving the prompt and evidence bundle so the model distinguishes benchmark-only vs comparison-only explanations more reliably in difficult loci.

## Evidence And Prompting

- Keep iterating on the current assembly-aware haplotype-guidance prompt instead of reverting to unlabeled image bundles.
- Preserve the current panel semantics in future prompt edits: `mat` and `pat` clean reads support the assembly haplotype, and missing haplotype coordinates mean unavailable evidence rather than negative evidence.
- Use the new structured panel assessment fields as part of prompt review and grading, not just the final decision and free-text rationale.
- Add more non-image context to the case payload when it materially helps, especially repeat structure, low-complexity context, nearby-complexity summaries, and selective INFO-field interpretation.
- Test dual-scale evidence bundles for hard loci so the model can see both breakpoint-local structure and wider repeat/context structure.
- Decide whether optional Element Long evidence should remain secondary or become part of the default evaluation bundle for some locus classes.

## Rendering And Session Manifests

- Extend manifest-based filtering beyond the current GRCh38 structural-variant pilot.
- Add assembly-space manifest blueprints for `mat` and `pat` sessions so assembly-space rendering does not have to fall back to technology-name filtering.
- Decide whether the current filtered `full` mode should stay minimal or whether more context tracks should be preserved by default without requiring a manifest.

## Workflow Polish

- Add a lightweight batch status/poll helper so submit, poll, ingest, and report require less manual bookkeeping.
- Keep export/report output centered on explicit skips vs failures so missing loci do not look like model mistakes.
- Expand tests around mixed workflows, especially batch ingest plus evaluation/reporting, whenever run-state fields change.
- Consider dashboard diff or comparison views once prompt iteration starts producing multiple labeled runs that need side-by-side inspection.
