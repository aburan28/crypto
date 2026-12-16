# EXP-AMO-L6 — Explicit-index Boolean tensor network for APS

## Lead record

- **Lead:** L6, explicit-index Boolean tensor network (BTN) encoding for an
  explicit known-labeled APS factor base.
- **Family:** adjacent BTN representation / reopen test.
- **Status:** `frozen_design_unrun`; no experiment, implementation or
  measurement in this PR. All locally added statements are
  `[pcc:unverified]`.
- **Shared contract:** [EXPERIMENTS.md](../EXPERIMENTS.md) §0; seeds in
  [SEED_MANIFEST.json](../SEED_MANIFEST.json); machine card in
  [EXPERIMENTS.json](../EXPERIMENTS.json).

## Objective and mechanism

Test whether replacing hashed factor-base membership in the Bochum/Akshima
BTN encoding (`ePrint 2026/3187`;
`research/hashed_ecdl_tensor_audit_20261107/README.md`) with an explicit
known-labeled APS factor base gives a smaller admissible Boolean tensor
network. An explicit factor base `V_i={v_{i,1},…,v_{i,s}}` is selected by
binary index bits (and sign bits for signed relations) through deterministic
multiplexer/table-lookup tree circuits; a constant-degree Boolean arithmetic
circuit checks the selected points sum to `O`. The known labels
`(u_i,v_i)` give `A,B` and scalar recovery from an accepted relation.

This is a new representation regime under the reopen condition of
`LEAD-EXO-hashed-factor-base-tensor-ecdl`, not a re-run of the exhausted
hashed-base panel. No discount for lookup/mux vertices is assumed: every
gate, selector bit, wire and degree counts. No contraction is run unless the
constructed graph is unexpectedly compact.

## Frozen fixtures and graph construction

### Correctness truth-table panel

Use `P_toy` `T101` (`r=107`) and `T211` (`r=227`) with known-answer public
`(E,G,Q)`. For each fixture build small explicit bases:

- `m=3`, `s=4` per part (or a single explicit base list of size 4 with
  relation tuple selecting one entry per index; 3 parts);
- `m=4`, `s=3` per part.

For every index tuple and sign pattern (all `s^m · 2^{m-1}` inputs), compare
the Boolean circuit's relation indicator (and `(A,B)` output on accepted
tuples) with exhaustive affine group arithmetic and the known labels. Any
mismatch is a circuit-encoding defect, not a BTN result. Record the full
truth table hash and counts.

### Size/admission panel

Use `P_ladder` plus `P32a`:

| ID | registry slug | `p` | `a` | `b` | `r` | `G=(x,y)` |
|:--|:--|--:|--:|--:|--:|:--|
| `T16` | `icv1-fp16-t351-d433f24e` | 65353 | 1 | 16 | 65003 | `(1,15165)` |
| `P24a` | `icv1-fp24-tm5099-a6f137c6` | 16777199 | `-3` | 31 | 16782299 | `(2,5412647)` |
| `P32a` | `icv1-fp32-t7319-90da43e9` | 4294967291 | `-3` | 31 | 4294959973 | `(2,2120051858)` |

For each fixture and arity `m∈{3,4}`, freeze explicit factor-base size
`s=ceil(p^{1/m})` and index width `ceil(log2 s)`. Construct the exact
Boolean circuit graph in Rust:

1. one index/sign input block per selected point;
2. canonical binary multiplexer tree for each coordinate bit selecting from
   the explicit constant point table (charge every mux gate and table
   constant, including unused leaves where the size is not a power of two);
3. Boolean finite-field addition/multiplication/inversion and curve-point
   addition gadgets matching the existing `crates/hashed-ecdl-tensor`
   encoding contract (use the same gadget library/count definitions, not a
   new free primitive);
4. final equality-to-`O` output bit and optional label output bits.

Emit deterministic graph incidence manifests (sorted vertex/edge lists) and
record: input bits, selector/mux vertices and edges, arithmetic-circuit
vertices and edges, total vertices/edges, max vertex degree, degree
histogram, connected-component count, a treewidth/tree-decomposition upper
bound proxy (min-fill / elimination width with fixed order), and graph
hash. Compute the D.1/admission parameters from
`research/hashed_ecdl_tensor_audit_20261107/README.md` (its `s`, `λ`,
degree threshold and recursion activation). If the graph is not admitted,
compute the direct-summation cost `2^{edges}` symbolically as a big integer
and report it; do not launch a contraction.

Compare against the hashed-base encoding using the pinned
`crates/hashed-ecdl-tensor` encoding/admission code and the exact formula or
emitted graph at matched `(m,b)` (and, where the hashed encoding takes a
slot count, matched slot count); record the same graph statistics and
clearly label any factor-base-size difference. Do not treat hash lookups or
mux tables as free.

## Frozen prediction and decision rules

- **Prediction:** before the arithmetic circuit, explicit index/mux
  selection already has `Ω(m s log s)` vertices/edges with `s=ceil(p^{1/m})`;
  total explicit graph edges exceed the matched hashed-base encoding, and
  the network has no D.1 admission below astronomical `b` for `m≥3`. Forced
  tiny parity is exact but direct contraction costs more than direct
  join/enumeration.
- **Expected negative:** no D.1 admission, edge count above matched hashed
  encoding, or tiny forced-contraction cost above direct join/enumeration.
  Stop after the desk graph-size/admission result; do not spend on a large
  contraction run.
- **Positive gate:** a compact charged selector/membership circuit whose
  exact graph edge count is below the matched hashed encoding on all tested
  `(m,b)` with an independent graph audit and no hidden table lookup; then a
  separate tiny forced contraction parity control is frozen and run. A
  smaller constant only, or an uncharged lookup, is not positive.
- **Kill/invalid:** hidden free table lookup, mismatched gadget source,
  wrong truth table, or no D.1 admission (expected). A tiny parity mismatch
  invalidates the encoding. No contraction result is reported unless its
  full admission and graph are committed first.
- **Claim limit:** graph-size/cost-model comparison only. It does not reopen
  the external D.1 theorem, audit Appendix D, or claim subexponential ECDLP.
  No security/exponent/benchmark claim.

## Charged ledger

Record per case: table constants, index/sign bits, mux gates/edges,
arithmetic gadget counts by gate type, graph vertex/edge/degree statistics,
treewidth proxy, D.1/admission booleans and parameters, direct-summation
cost integer, hashed-encoding comparison counts, source/commit/protocol/seed
hashes, and truth-table checksum. If a forced tiny parity control is ever
run, charge every gate and contraction step and keep it separate from graph
building. No timing claim is authorized here.

## Implementation target and checks

Rust-first: graph builder/tests in a small Rust crate beside this study or
an existing root-crate example, reusing the encoding/gadget definitions from
`crates/hashed-ecdl-tensor` (pin its commit/hash). `#[cfg(test)]` covers mux
selection on a tiny table, truth-table parity against affine arithmetic,
canonical graph serialization, and degree/edge counting. Commit
source/protocol/manifest hashes before dispatch; no benchmark/leaderboard/
PCC update is authorized here.

## Source notes and claim limits

Pins: `research/hashed_ecdl_tensor_audit_20261107/README.md` (Bochum pin
`1ee44e56`, OpenAI pin `7ef5c0cc`), `crates/hashed-ecdl-tensor/`, and the
atlas row `LEAD-EXO-hashed-factor-base-tensor-ecdl`. The explicit-index
selection/mux graph is the new representation regime; its expected outcome
is negative. All predictions and thresholds are `[pcc:unverified]`.
