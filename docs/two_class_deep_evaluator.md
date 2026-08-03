# Offline two-class deep evaluator

`two_class_deep_evaluator.py` reads observational ledgers with schema
`two_class_candidate_ledger_v1` and writes the separate schema
`two_class_candidate_enriched_ledger_v1`. It calls the existing deterministic
CYP/MEP evaluator without an energy filter, so both closure values, both seam
bond and seam angle values, and all whole-system energy terms are evaluated.
It does not run a conformational search or alter production behavior.

Successful deep evaluations request complete periodic seam geometry by
default. The peptide omega quartet is `CA'(i)-C'(i)-N''(i)-CA(i+1)`; the
distinct `C'(i)-N''(i)-CA(i+1)-C(i+1)` quartet is reported separately as
periodic phi. Enriched ranking fields include maximum and mean omega
trans-deviation, CYP and MEP maxima, and counts within 5, 10, 20, and 30
degrees of trans. These fields are observational and are not added to the
unchanged six-objective Pareto definition or production replay acceptance.

Successful new deep evaluations also request
`endpoint_orientation_geometry_v1` by default. The complete block is stored in
`deep_evaluation`; stable class-level closure, tangent, N-H, plane-normal,
frame-rotation, and periodic-omega-deviation scalars are copied into `ranking`
for observational sorting and CSV analysis. These fields are not added to the
six-objective Pareto calculation, replay acceptance, or any weighted score.

The source record is copied verbatim into `source_record`. The
`source_outcome` view retains its original first-failure stage, acceptance,
duplicate status, metric availability, values, margins, and ratios. Results
computed later are stored only in `deep_evaluation`; its `replay_*` fields show
what the unchanged production threshold order would decide from that complete
metric set. Thus a later metric is never represented as production-time data.

Deep evaluation discovers a sibling `run_manifest.json` unless `--manifest` is
given. A manifest can provide a `deep_evaluator_model` object containing
repository-relative backbone/base paths and their topology metadata, runtime
parameters, and helical parameters. The committed ALA two-class demo predates
that manifest field, so its exact model is resolved by the tool's narrow
`canonical_committed_ala_two_class_model` compatibility rule. Every resolved
molecular input is hashed and recorded.

```bash
python two_class_deep_evaluator.py --deep-evaluate \
  --ledger run-a/candidates.jsonl --ledger run-b/candidates.jsonl \
  --output-dir deep-report --selection rejected --workers 2
```

Selections can additionally use repeated `--failure-stage`, repeated
`--record-id`, `--near-miss-max-ratio`, or `--top-n` with `--sort-field`.
There is no implicit cap. Output ordering is independent of worker completion
order.

Enriched files from WSL and Windows Server can be merged without loading the
compiled pNAB extension:

```bash
python two_class_deep_evaluator.py --report-only \
  --enriched-ledger wsl/enriched_candidates.jsonl \
  --enriched-ledger windows/enriched_candidates.jsonl \
  --output-dir merged-deep-report
```

Merge/report mode validates the enriched schema, preserves source and evaluator
provenance, deduplicates exact repeated enriched IDs, and deterministically
regenerates JSONL, CSV, ranking/Pareto JSON, clusters at 2°, 5°, and 10°, and
Markdown. Pareto analysis minimizes the six specified normalized objectives
without a weighted score. Wrapped-angle clusters are proximity groups, not
physical basins.
