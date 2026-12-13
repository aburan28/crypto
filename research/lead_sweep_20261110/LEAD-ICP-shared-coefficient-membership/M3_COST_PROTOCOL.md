# Matched native m=3 decomposition cost-control protocol

Status: **frozen before cost implementation and outcomes**, 2026-12-11T07:25:53Z.
Admission: the native correspondence/yield census passed every gate and is
preserved in `CENSUS_REPORT.md` and `evidence/`. This is a separate component-cost
experiment, not a continuation of the parent CDCL(T) slope screen.

## 1. Question and evidence boundary

On the established arity-three F17 predicate, does implicit shared-divisor-
coefficient membership require strictly less complete counted work than explicit
factor-point membership on identical targets, with all setup, query, recovery,
and verification charged?

The implicit arm enumerates monic quadratic `A` and nonzero constant `C`, imposes
the target chart and norm division, extracts split roots, and recovers points.
The explicit arm materializes the same factor points, enumerates signed triples,
checks their exact group sum against the target, and reconstructs the same
coefficient projection by interpolation and root products. Both arms implement

```
A(r_x) - r_y*C = 0,
A(X)^2 - f(X)*C^2 = (X-r_x)*U(X),
```

with `deg(A)=2`, `deg(U)=3`, and the same terminal membership rule
`x^(2^depth)=terminal_c`.

This is a deterministic toy component-cost control. It is not a solver tournament,
wall-clock benchmark, parent `e<0.5`/`a<1.5` screen, end-to-end relation-collection
experiment, matched-rho comparison, asymptotic claim, or PCC claim. Any strict
advantage found here remains scoped to this counted model and panel.

## 2. Frozen deterministic panel

- Curve: `E/F17: y^2 = x^3 + 2*x + 2`.
- Arity: `m=3`; depth: 3; terminal constant: 1.
- Targets: every affine point on `E`, in increasing `(x,y)` order. There are 18.
- Projection: `[a0,a1,c0,u0,u1,u2]`, with `A=[a0,a1,1]` and
  `U=[u0,u1,u2,1]`.
- Historical correctness controls: exactly 6 SAT targets, 12 UNSAT targets, 6
  projected models in each arm, and 18 exact model-set matches.
- Random streams: none. This is a complete deterministic panel, not a sampled
  experiment. `m3-cost-manifest.json` is the complete input/seed manifest.
- Scientific retries: zero. No target, coefficient, or model is selected after
  seeing cost output.

The source semantics are derived from the already reviewed native E0 paths in
`research/prime_shared_coefficient_sat_20261031/native/src/lib.rs`; the new counter
instrumentation must preserve their exact model sets.

## 3. Charged phases

Each arm has an independent ledger. No shared work is free.

1. **Curve setup (once per arm):** enumerate all `17^2` `(x,y)` candidates and
   test curve membership to construct the ordered target list.
2. **Target setup (per target):** validate the target. The explicit arm also
   enumerates every `(x,y)` and materializes the factor points satisfying curve
   membership, terminal membership, and target-x exclusion. The implicit arm does
   not materialize that base; its target-dependent chart work is charged below.
3. **Query (per target):**
   - implicit: every `(a0,a1,c0)` candidate, target chart, norm construction,
     norm division, and root scan;
   - explicit: every signed factor-point triple, distinct-x filters, two group
     additions, and target comparison.
4. **Recovery (per target):**
   - implicit: `y=-A(x)/C`, on-curve checks, and projected-model insertion;
   - explicit: unique linear interpolation, root-polynomial products, and
     projected-model insertion.
5. **Verification (per model, both arms):** independently check the target chart,
   exact norm factorization, nonzero `C`, monic cubic `U`, every root's terminal
   membership and target-x exclusion, distinct x coordinates, recovered curve
   points, and exact signed group sum. Every returned model must verify.
6. **Comparison (per target):** compare complete projected model sets and charge
   the set comparison. Any mismatch kills the run.

The cold total is curve setup plus every target setup/query/recovery/verification/
comparison phase. A/A and mutation controls are reported separately and are not
hidden in or added to the primary cold total.

## 4. Primitive counters and frozen pricing

`Work` contains `fadd`, `fmul`, and `native_steps`, plus informational event
counters used to audit the ledger. Informational counters are not charged twice.

- `fadd`: every modular addition or subtraction.
- `fmul`: every modular multiplication or squaring, including all multiplications
  inside exponentiation/inversion and group law.
- `native_steps`: the sum of these exactly defined algorithmic events:
  - one `curve_candidate` per `(x,y)` considered in curve or factor-base setup;
  - one `candidate_iteration` per entered implicit `(a0,a1,c0)` loop body and per
    entered explicit first/second/third loop body, including later rejects;
  - one `root_scan` per field element examined in a root scan;
  - one `high_level_call` per inversion, on-curve test, point addition,
    polynomial evaluation/multiplication/subtraction/division, interpolation,
    model verification, model insertion, and complete model-set comparison;
  - one `target_validation` per target and one `comparison` per complete model-set
    comparison (also one high-level call, intentionally accounting for the two
    distinct algorithmic events).

The informational fields identify inversions, point additions, polynomial calls,
root scans, candidate iterations, model insertions, and curve candidates. Their
field arithmetic remains inside `fadd`/`fmul`; their listed native events remain
inside `native_steps`. Loop control, allocation, serialization, process launch,
and memory bytes are not represented as CPU instructions; this is the declared
algorithmic cost model, not a complete hardware timing model. Every algebraic
setup/recovery/verification phase is nevertheless present in the ledger.

For each phase and cold total, report

```
cost(w) = fmul + w * (fadd + native_steps),  w in {0, 0.1, 1}.
```

The same weights apply to both arms. `ratio(w) = explicit_cost(w)/implicit_cost(w)`.
A strict full-band advantage requires `implicit_cost(w) < explicit_cost(w)` at all
three weights. A win at only a subset is not a full-band advantage.

## 5. Controls and acceptance

The cost lead **does not advance** unless every condition holds:

- all 18 targets complete once in each arm and all 18 projected model sets match;
- historical totals are exactly 6 SAT targets, 12 UNSAT targets, and 6 models per
  arm; every returned model passes independent verification;
- implicit and explicit phase/cold ledgers reconcile exactly with their emitted
  primitive counters;
- A/A repeats the implicit path on the identical panel and obtains identical
  model sets and identical counters. This is deterministic counter A/A, not a
  timing noise estimate;
- the negative control changes `a0` to `a0+1 mod 17` in the first recovered model
  and independent verification rejects it;
- primary and replay JSONL are byte-equal, summaries are semantically equal, and
  each contains 18 target rows per arm;
- `implicit_cost(w) < explicit_cost(w)` at every `w in {0,0.1,1}`.

Any model/verification/history/replay mismatch kills execution. Failure of the
last condition is `no_advantage_full_band` and kills the cost lead even when all
correctness controls pass. No threshold, weight, target, or counter definition
may be changed after output. A full-band advantage would justify only a separate
prospective parent-protocol design, never a solver-advantage statement from this
identity or panel.

## 6. Execution and artifacts

Implement in the existing standalone native Rust crate for PR #7797, with unit
tests for the historical panel, exact model projection, degenerate/repeated-root
rejection, counter reconciliation, and the mutation control. Run locally and
single-threaded as deterministic counted evidence; do not collect or compare wall
time. Emit one JSONL row per target per arm with every phase and counter, a compact
summary, A/A and negative-control receipts, and a native replay comparison.

Freeze source/binary hashes before the run and push a clyde-frog resume checkpoint.
Upload policy-selected raw evidence with `AWS_PROFILE=isogeny` and
`ARTIFACTS_REMOTE=s3://clyde-frog/store`, verify remote bytes, and provide a
source-linked SVG/PDF report containing the per-arm phase table and full-band
ratios. No benchmark record, leaderboard row, PCC identifier, or performance
promotion is created.

## 7. Sources checked

- `research/prime_shared_coefficient_sat_20261031/native/src/lib.rs`, especially
  `candidate_m3_models`, `oracle_m3_models`, and `e0_f17_panel`: exact matched
  predicate, historical panel, and two algorithmically separate paths.
- `research/prime_shared_coefficient_sat_20261031/PROTOCOL.md` and `README.md`:
  this representation must preserve complete projected models and cannot claim
  parent E3 admission or any ECDLP conclusion from representation correctness.
- cryptanalysis `experiments/prime-field-m3-cdclt-20261031/PROTOCOL.md` (merged
  PR #1347 source): fixed arity, signed replay, exact enumeration reference, and
  complete cold/setup/online/certificate accounting. This smaller control does not
  implement or replace that proof-eligible solver screen.
- KB revision `d47bbc4827ae4884b5df841f6110b2f2` (stale for December; current
  files read directly): `source:140d2c650058929f0717fa60d152b806`,
  `source:1179ebbf7d9023e23a85a9a6867e6696`, and
  `source:6ddb0ee99b6da329cd3d3d1f68f69720` preserve the complete-cost and
  fixed-`m=3` interpretation limits.
