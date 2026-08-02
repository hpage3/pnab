# Observational two-class candidate ledger

Schema version: `two_class_candidate_ledger_v1`.

The ledger is an opt-in observation of the existing two-class Monte Carlo path. It records the initial seed, when eligible, and every proposal that passes both CYP and MEP closure gates and reaches energy evaluation. It does not record closure-failing or distance-transition-rejected proposals, and it does not change proposal generation, random-number use, molecular evaluations, threshold checks, first-failure order, or acceptance.

Each JSON Lines record contains portable run and host provenance, repository and binary identities, model inputs, requested and measured CYP/MEP vectors, closure and energy metrics, threshold margins and ratios, metric availability, and the production outcome. Every metric has the stable shape:

```json
{"evaluated": true, "value": 0.5, "threshold": 1.0, "margin": 0.5, "ratio": 0.5}
```

An evaluated calculation that returns a non-finite value retains `"evaluated": true` and uses `null` for value, margin, and ratio. A calculation skipped by existing short-circuit behavior uses `"evaluated": false` and the same explicit nulls. No later metric is synthesized after an early return. Maximum-class metrics are available only when both constituent class metrics were evaluated and finite.

The retained production threshold order is:

1. `CYP_bond`
2. `MEP_bond`
3. `CYP_angle`
4. `MEP_angle`
5. `torsion`
6. `VDW`
7. `total`
8. `none` (accepted)

The reusable reporting module is independent of the compiled binding:

```bash
python two_class_candidate_ledger.py \
  --ledger run-a/candidates.jsonl \
  --ledger run-b/candidates.jsonl \
  --output-dir merged-report \
  --near-miss-tiers 1.02,1.05,1.10
```

Python callers opt in with `LedgerOptions(enabled=True, output_path=..., run_id=..., source_platform=...)` and `run_two_class_monte_carlo`. Disabled calls delegate to the unchanged binding call and do not create files. The JSONL writer batches complete records in append mode. Merging validates required fields and schema versions, rejects content collisions, removes exact repeated records by stable record ID, preserves per-record host metadata, and sorts independently of input order.

Reports keep accepted and rejected ranking groups separate. Pareto analysis uses only candidates with all six required normalized objectives. Requested-angle clusters use wrapped component distances and deterministic connected components at 2°, 5°, and 10°; they are proximity families, not physical basins.
