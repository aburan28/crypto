# EXP-AMO run records — native root-crate implementation (PR #8311)

Status: **template, pending execution**. Fill every bracketed field from the
committed records; no number here is a result until the run lands.

Each executed experiment appends a `## Run record` section to its protocol
file (dossier recording rule, EXPERIMENTS.md §8). This directory holds the
raw JSON records and this summary; the protocol files carry the canonical
append.

## Layout

```
runs/
  L2/   l2_full_*.json, l2_cost_*.json, l2_per_part_*.json, cross_check.json
  L4/   toy_parity_*.json, ladder_*.json, ladder_*.evaluator.json,
        rho_*.json, cross_check.json
  SUMMARY.md  this file, final
```

## Record schema (shared contract, EXPERIMENTS.md §0)

Every case record carries: schema, experiment_id, arm, fixture_id, seed_id,
derived_seed, source_commit, source_sha256, protocol_sha256,
seed_manifest_sha256, status (complete|partial|timeout|capped|error), inputs,
counts (the complete Ledger), memory, timing (null unless measured under the
timing protocol), outcome, failures. Unmeasured fields are null, never
inferred.

## Commands (exact)

```
# unit tests (stream pins, cross-implementation regression, parity)
exp build -- cargo test --release --lib aps_pair_root_join
exp build -- cargo test --release --lib aps_rr_divisor

# toy parity panel (L4 join vs oracle vs Split4/Expanded4; L2 whole-V; L2 per-part)
cargo run --release --example aps_pair_root_join_check -- toy-parity \
  --out research/prime_field_amadori_leads_20261214/runs \
  --degree 24 --budget-ms 60000

# ladder (T16/T20/P24a x seeds 0,1,2 x balanced/unequal + matched rho)
cargo run --release --example aps_pair_root_join_check -- ladder \
  --out research/prime_field_amadori_leads_20261214/runs
```

## Host and isolation

Host: local bare metal (AMD Threadripper PRO 9975WX), shared with concurrent
session builds. **No wall-time claim**: operation counts are the metric
(contention-independent); `wall_ns` in records is a diagnostic only. No
A/A, no EKS, no benchmark record (the dossier authorizes none of these for
this stage).

## Cross-implementation check vs #8319

Same frozen seeds and fixtures. Required agreements:

1. Base draws: all 9 toy cells reproduce #8319's committed base points,
   draw counts and rejection counts (regression test
   `base_draw_matches_amadori_exp_8319_record`).
2. Toy relation sets: join-verified sets equal #8319's oracle/relations per
   cell.
3. Ladder: recovered evaluator scalars equal #8319's `evaluator_targets`
   (same target-selection derivation, pinned for T16 rep0: d=14029).
4. Cost ledgers are two independent accountings; component counts may differ
   by convention (e.g. scalar-mul charging), total parity is not required —
   report component ratios separately per the protocol.

## Frozen predictions carried into the run (dossier, unadjusted)

- L2: exact parity (zero omitted/extra roots) on all P_toy cells; charged
  cost ≤1.05x min(C_Split4, C_Expanded4) at every cell, <0.90x at one;
  ≥1.10x on three consecutive cells is a clean negative for the formulation.
- L4: complete root/informative sets equal Split4 and the oracle; cold cost
  slope in p ≥0.50 within uncertainty; not below matched rho on any rung;
  both profiles expected to lose. Kill: any root mismatch or missing
  F_{p²}/sign case; charged ratio <1.0x on three consecutive sizes without
  independent replay.

## Results

[PENDING — fill per cell: verdict, parity, cost table, slope, ratios,
cross-check status, decision under the frozen rules.]
