# Frozen experiment designs for the six prime-field ECDLP leads

**Date:** 2026-12-14
**Base:** crypto `4cab50fa7cd` (upstream `main`, 2026-12-14)
**Tracking:** crypto PR #8298
**Status:** designs only, frozen before execution. **No experiment was run, no implementation was added, and no measurement, threshold or literary claim here is an observed result.** Every locally added statement is `[pcc:unverified]`.

These designs expand the lead cards in [REPORT.md](REPORT.md) into
dispatch-ready Rust-first protocols. Each experiment has a separate protocol
file under `experiments/` and a machine-readable card in
[EXPERIMENTS.json](EXPERIMENTS.json). The random streams are frozen in
[SEED_MANIFEST.json](SEED_MANIFEST.json) (hash in
[SEED_MANIFEST.sha256](SEED_MANIFEST.sha256)). This dossier does not reopen
any existing APS extension, line-divisor study, Split4/Expanded4 correctness
study, hashed-BTN panel, or complete-cost protocol listed in REPORT.md §2.

## 0. Shared experiment contract

1. **Public, synthetic fixtures only.** No deployed key, wallet, production
   endpoint or private challenge is touched.
2. **Rust-first.** Proposed implementations reuse the native curve,
   summation-polynomial, finite-field and replay code already in this
   repository (`src/cryptanalysis/aps_single_relation.rs`,
   `examples/aps_single_relation_check.rs`, `prime_fast`, `f4_fp`,
   `aps_single_relation::replay`) or add a small Rust crate under this study
   directory. No new Python research entry point is a deliverable.
3. **Freeze before outcome.** Commit the protocol, source pin, fixture data
   and seed manifest before running. Do not reroll seeds or adjust a
   threshold after seeing a result. Every failed attempt, timeout, refusal,
   cap and excluded case stays in the record.
4. **Complete charging.** Charge setup, base construction, labels, every
   relation/failed attempt, solver work, retries, rank, witness recovery and
   final `[d]G = Q` checking. Keep field additions, multiplications,
   squarings, inversions, group additions, hash probes, solver counters,
   memory and wall/CPU time distinct; do not convert one into another without
   a pinned conversion. A stage count is not an end-to-end ratio.
5. **Controls.** Every exactness arm has an independent exhaustive affine
   oracle (group arithmetic only, outside the algebraic solver), a
   label/sign control, a planted positive or negative control where a metric
   is a ratio, and an independent replay of every accepted witness.
   Timing/measurement work additionally follows the repository's same-host
   resource isolation, A/A, interleaving and EKS Spot default rules; this
   design does not authorize a timing claim.
6. **Target custody.** For the 16/20/24-bit ladder, the target scalar is kept
   in evaluator custody and only the public target coordinates `(x(Q),y(Q))`
   are passed to a solver. The seed-derived target scalar is recorded in a
   separate evaluator manifest and released with the result record.
7. **Reproducibility.** Deterministic mathematical outputs (fixtures, base
   points, labels, root sets, witness tuples, recovered scalar) are compared
   bitwise/canonically; timing is not required to match bitwise.
   `SEED_MANIFEST.json` fixes the only PRNG contract: SHA-256 domain-separated
   child streams feeding SplitMix64 with explicit rejection sampling.
8. **No promotion by this PR.** No `PCC-*` claim, canonical graph,
   leaderboard, `VALIDATION.json`, benchmark row or security statement is
   produced here. A later positive result still needs its own claim,
   independent replay and fresh held-out evidence.

### Shared fixtures

**Toy exactness panel `P_toy`** (existing public known-answer APS fixtures):

| ID | `p` | `a` | `b` | `r = #E(F_p)` | `G = (x,y)` | public `Q = (x,y)` | note |
|:--|--:|--:|--:|--:|:--|:--|:--|
| `T101` | 101 | 59 | 6 | 107 | `(78,4)` | `(28,28)` | existing `toy101`, public log `37` |
| `T211` | 211 | 166 | 158 | 227 | `(155,121)` | `(79,79)` | existing `toy211`, public log `73` |
| `T1009` | 1009 | 1 | 14 | 1013 | `(0,425)` | `(779,357)` | existing public `E/F_1009` fixture |

All three have prime subgroup order and cofactor one. The fixture bytes,
generator and target are checked by the harness before any experiment call;
`T101` and `T211` coordinates come from
`research/aps_replay_20261029/fixtures/` and `T1009` from
`research/prime_field_100_ideas_20261123/EC_GRAPH_CYCLE_PROTOCOL.md` and its
neighbors.

**Ladder panel `P_ladder`** (frozen registry curves, cofactor one):

| ID | registry slug | `p` | `a` | `b` | `r` | `G = (x,y)` |
|:--|:--|--:|--:|--:|--:|:--|
| `T16` | `icv1-fp16-t351-d433f24e` | 65353 | 1 | 16 | 65003 | `(1,15165)` |
| `T20` | `icv1-fp20-t157-e39da206` (phased panel P1-P20-GENERIC) | 550813 | 310059 | 228047 | 550657 | `(470175,462863)` |
| `P24a` | `icv1-fp24-tm5099-a6f137c6` | 16777199 | `-3` | 31 | 16782299 | `(2,5412647)` |

The harness checks primality, group order, generator order and curve equation
from coordinates before use. `P24a` is the standard-panel alias of
`docs/ic/STANDARD_PANEL.md`.

**Toy-only exactness does not use a timing ladder.** Experiments L2/L3/L1
begin on `P_toy`; L4 and the charged L1 stage use `P_ladder`; L5 and L6 have
their own panels defined below.

### Shared cost ledger and result record

Each run writes one JSON record per case with at least:

```
schema, experiment_id, arm, fixture_id, seed_id, derived_seed,
source_commit, source_sha256, protocol_sha256, seed_manifest_sha256,
status (complete|partial|timeout|capped|error),
inputs {curve, G, Q_or_target, base_points_and_labels, partitions},
counts {
  setup_field_add, setup_field_mul, setup_field_sq, setup_field_inv,
  setup_group_add, setup_group_double,
  base_field_ops, base_group_ops, base_hash_probes,
  solver_field_add, solver_field_mul, solver_field_sq, solver_field_inv,
  solver_group_ops, solver_rank_ops, solver_other,
  attempts_informative, attempts_noninvertible_B, attempts_invalid,
  roots_expected, roots_observed, tuples_checked,
  relations_accepted, relations_informative, relations_alias,
  independent_rank, retries, witness_checks, final_checks
},
memory {table_entries, peak_bytes_if_measured},
timing {wall_ns, cpu_ns, threads, host_class, isolation_level} // if measured
outcome {recovered_scalar, verified_group_identity, replay_status},
failures
```

Unmeasured fields are `null`, never inferred. Every accepted tuple retains
its signs, coordinate indices/values, labels `(u,v)`, `(A,B)`, and affine
group-sum check. Every rejected or capped case stays in the record.

## 1. Experiment overview

| Exp ID | Lead | Protocol | Primary observable | Predeclared decision |
|:--|:--|:--|:--|:--|
| `EXP-AMO-L2` | Riemann–Roch `L(mO)` divisor APS | [EXP-AMO-L2-PROTOCOL.md](experiments/EXP-AMO-L2-PROTOCOL.md) | Complete root-set parity against exhaustive affine oracle and Split4/Expanded4; charged field/group work per cell | Exact parity required; cost ratio `>1.10x` on three consecutive cells is a negative for the formulation |
| `EXP-AMO-L4` | APS `m=4` split-`S_3` pair-root hash join | [EXP-AMO-L4-PROTOCOL.md](experiments/EXP-AMO-L4-PROTOCOL.md) | Complete set equality, pair-table size, charged cold cost slope in `p` against matched negation rho | Predicted slope `>=0.50` and no ratio below matched rho; root mismatch is a defect/negative |
| `EXP-AMO-L3` | Additive-closure labeled factor base with alias quotient | [EXP-AMO-L3-PROTOCOL.md](experiments/EXP-AMO-L3-PROTOCOL.md) | Non-alias informative relation yield per charged work versus 30 size-matched random labeled bases | Expected alias-only; positive requires excess with lower CI `>1` on three sizes and a fresh holdout |
| `EXP-AMO-L1` | Anchored-target APS | [EXP-AMO-L1-PROTOCOL.md](experiments/EXP-AMO-L1-PROTOCOL.md) | Complete root parity and charged cold ratio against standard APS `m=3` and matched negation rho | Predicted `m=3` cost `>=1.0x` rho on all three ladder rungs; missing `B+1=0` row is a defect |
| `EXP-AMO-L5` | Deterministic affine-interval coverage audit | [EXP-AMO-L5-PROTOCOL.md](experiments/EXP-AMO-L5-PROTOCOL.md) | Exact 2m-fold sumset coverage, multiplicity, interval/base construction work versus equal-size random sets | Source extraction gate first; no charged coverage advantage below 32 bits expected |
| `EXP-AMO-L6` | Explicit-index Boolean tensor network for APS | [EXP-AMO-L6-PROTOCOL.md](experiments/EXP-AMO-L6-PROTOCOL.md) | Vertex/edge/degree counts, mux vs hashed encoding size, D.1 admission parameters, tiny forced parity control | Expected graph-size/admission negative; compact circuit below hashed encoding would reopen |

### Dispatch order and effort

1. **L2 stage 1 (toy exactness):** implement `m=4` divisor builder/remainder,
   explicit chart and boundary tests, exact root parity against the affine
   oracle and existing Split4/Expanded4 on `P_toy`, then cost ratio. Small
   Rust test and minutes-scale toy work after implementation.
2. **L4 stage 1 (toy parity) then stage 2 (ladder):** pair-root join in
   Rust over `F_p`/`F_{p^2}`, exact `S_4=Res_Y(S_3,S_3)` identity test,
   balanced and unequal profiles on `P_ladder` with matched negation rho.
   The most executable baseline and a reusable exact relation finder.
3. **L3 (alias quotient):** exact closure, construction-identity matrix,
   quotient and 30 random labeled bases at each `P_toy` cell; controls first.
4. **L1 stage 1 (toy exactness) and stage 2 (ladder):** anchored `m=3`
   extension of the native APS builder; degenerate `B+1=0` branch retained.
5. **L5 (source extraction, then coverage):** reconcile the audited copy and
   2026/3145 full text, port the Stage-I deterministic affine-interval
   definition to Rust, then exact cyclic/curve sumset coverage at 12/16/20
   bits; no BTN contraction needed.
6. **L6 (desk graph derivation, then tiny parity):** construct explicit
   index/mux plus Boolean addition graph sizes, compare with the hashed-base
   encoding pins; run only a tiny forced truth-table parity check, no
   contraction claim.

## 2. L2 — Riemann–Roch divisor APS

- **Family:** Amadori-esque algebraic. **Status:** frozen design, unrun.
- **Fixtures:** `P_toy` (`T101`, `T211`, `T1009`), three stream replicates
  `0,1,2`.
- **Arms:** divisor-parabola chart `f=y-q(x)` with `q=αx²+sx+t`, `α≠0`
  (all `L(4O)` projective charts plus explicit boundary cases); comparison
  arms existing `Expanded4`, existing `Split4`, and exhaustive affine oracle.
- **Exactness gate:** for each cell and seed, build a labeled base `V` as a
  disjoint union of four equal parts; compare the complete L2 coordinate
  solution set over all of `V` with exhaustive affine enumeration of all
  four-element subsets; separately compare the one-root-per-part subset with
  `Expanded4` and `Split4`. Enumerate `B=0`, degree-drop `α=0`, repeated-root
  and ordinate-zero boundary cases explicitly and classify them; never discard
  an omitted candidate silently.
- **Prediction:** complete coordinate and informative-recovery sets match the
  affine oracle with zero missing/extra roots; complete charged cost is
  `<=1.05x` the better of existing Split4/Expanded4 at every cell and
  `<0.90x` at at least one cell. If remainder solving raises degree/width so
  cost is `>=1.10x` on three consecutive cells, the formulation is negative.
- **Cheapest discriminating test:** exact toy root parity plus charged field
  and group operation ledger; independent `aps_replay_20261029`-style replay.
- **Claim limits:** no exponent or sub-rho claim; yield conservation still
  applies. The protocol is in
  [experiments/EXP-AMO-L2-PROTOCOL.md](experiments/EXP-AMO-L2-PROTOCOL.md).

## 3. L4 — APS `m=4` split-`S_3` pair-root hash join

- **Family:** Amadori-esque solver/baseline. **Status:** frozen design, unrun.
- **Fixtures:** `P_toy` for exact parity; `P_ladder` for the complete cold
  cost panel and matched negation-folded rho.
- **Mechanism:** use one frozen `S_3` formula,
  `S_3(x1,x2,Y)= (x1-x2)^2 Y^2 - 2[(x1+x2)(x1*x2+a)+2b]Y + (x1*x2-a)^2 - 4b(x1+x2)`
  (existing native source formula to be checked against it before the call),
  solve its two roots over `F_p` or `F_{p^2}` with a fixed quadratic
  non-residue representation, hash canonical root keys for `V1×V2` and
  `V3×V4`, join collisions, and verify every sign combination and single
  relation. Root tables are bounded; no F4/resultant expansion of `S_4`.
- **Base size:** frozen balanced total `s = ceil((3r)^{1/4})` rounded up to a
  multiple of four, split equally; unequal profile weights `4:2:1:1`.
  Exact relation yield and all base retries are charged.
- **Prediction:** all root/informative sets equal Split4 and affine oracle;
  complete charged cold cost slope in `p` is at least `0.50` within its
  reported uncertainty, and complete cost is not below matched negation rho
  on any of the three ladder rungs. The unequal profile is expected to miss
  the `1.0x` rho ratio as well.
- **Kill/stop:** any root mismatch or omitted sign/`F_{p^2}` root is an
  implementation/negative finding; a charged ratio `<1.0x` without
  independent replay/fresh size is not accepted; memory overrun is an
  implementation defect. No sub-rho or exponent claim follows.
- **Protocol:** [experiments/EXP-AMO-L4-PROTOCOL.md](experiments/EXP-AMO-L4-PROTOCOL.md).

## 4. L3 — Additive-closure labeled factor base with alias quotient

- **Family:** Amadori-esque relation source. **Status:** frozen design, unrun.
- **Fixtures:** `P_toy`, `m=3`, exact signed triples. Seed-base sizes
  `a ∈ {3,4,6}` on `T101`, `T211`, `T1009`, closure
  `F = A ∪ (A+A) ∪ (A+A+A)` with deduplication; exact closure size `s` is
  recorded and the random labeled null is size-matched to `s` (30 null
  bases per cell using logical indices `0..29`).
- **Alias quotient:** build the exact row space `W` over `Z/rZ` generated by
  the chosen construction trees (`X + Y - Z` identities and seed-cancellation
  rows); for each signed triple that passes the affine group check record its point-incidence vector
  `v ∈ Z_r^s` and label sum `(A,B)`; count only rows with `B != 0 mod r`,
  `(A,B) != (0,0)`, `v` not in `span(W)`, distinct point indices/x and
  independent quotient rank. Planted alias and planted non-alias controls
  must pass first.
- **Prediction:** raw zero-sum counts rise with closure depth, but after
  exact quotienting the non-alias informative yield per charged work is at
  most `1.05x` the size-matched random labeled base at all three cells and
  has no larger slope; a ratio below `0.95` with construction overhead is
  also a negative/obstructed outcome, not a success.
- **Kill/positive:** negative if the upper confidence bound of the yield
  ratio is `<=1.05` on all three cells with both controls passing, or if
  closure cost consumes any excess; positive only for lower CI `>1` on three
  consecutive sizes plus a fresh held-out cell and growth law.
- **Protocol:** [experiments/EXP-AMO-L3-PROTOCOL.md](experiments/EXP-AMO-L3-PROTOCOL.md).

## 5. L1 — Anchored-target APS

- **Family:** Amadori-esque algebraic. **Status:** frozen design, unrun.
- **Fixtures:** `P_toy` for complete root parity; `P_ladder` for the charged
  cold comparison. **Stage 1:** anchored `m=3` with fixed target summand
  `Q`; factor base `V1∪V2` of two labeled parts with
  `d1=d2=ceil(sqrt(r)/2)`. **Stage 2 (only after stage 1 checks):** anchored
  `m=4` with three parts `d_i=ceil(r^{1/3}/3)` and `x(Q)` fixed.
- **Exact relation and degenerate branch:** signs give
  `A P + (B+1)Q = O`; accept only `B+1 != 0 mod r`, recover
  `d=-A/(B+1)` and verify `[d]G=Q`. Explicitly enumerate and record every
  `B+1=0` tuple; it is uninformative but must not be dropped.
- **Prediction:** `m=3` anchored complete cost is `>=1.0x` matched
  negation-folded rho on all three ladder rungs and loses to standard APS
  `m=3` at the same size; `m=4` anchored is dominated by standard APS `m=4`
  or rho, or at most gives a constant-factor component result.
- **Kill/positive:** negative for the optimization if the charged `m=3`
  ratio is `>=1.0x` rho and loses to standard APS `m=3`; a ratio `<1.0x`
  on three fresh sizes requires independent replay and a fresh holdout
  before any positive reading. Omitting the degenerate branch kills the
  protocol as invalid.
- **Protocol:** [experiments/EXP-AMO-L1-PROTOCOL.md](experiments/EXP-AMO-L1-PROTOCOL.md).

## 6. L5 — Deterministic affine-interval factor-base coverage audit

- **Family:** adjacent 2026 ePrint. **Status:** frozen design, unrun; source
  extraction gate remains.
- **Source gate:** reconcile the audited Stage-I definition in
  `workspace:docs/notes/eprint-2026-3020-audit/README.md` and its executable
  `stage1_exact.py` with the full text of ePrint 2026/3145 (still a source
  gap if inaccessible); record hashes and exact parameter formulas before
  freezing fixture parameters. No experiment may run from an abstract alone.
- **Coverage experiment:** port the deterministic affine-interval block
  construction to Rust; for cyclic groups of prime order near `2^12`,
  `2^16`, `2^20` and the matching toy-curve group models, build the specified
  blocks and compute exact `2m`-fold sumset coverage with exact integer
  convolution/counts (no floating-point acceptance), representation counts,
  minimum/maximum multiplicity, construction work and certificate size.
  Compare with equal-size random affine-interval supports and interval-only
  blocks. Include the paper/audit constants and the Saroha parameter check.
- **Prediction:** the coverage relation holds in its stated finite toy
  regime, but the interval/base size needed for full coverage at practical
  sizes exceeds the contraction-compatible bound; no charged
  coverage/construction advantage below 32 bits; representation counts show
  no exploitable excess over equal-size random sets.
- **Kill/positive:** source unreadable is a source gap, not a negative;
  failure to meet the stated coverage relation on a control is a correctness
  defect; exceeding the declared size/coverage budget on all three rungs
  with controls passing is a negative for practical coverage. A positive
  needs a non-galactic exact coverage certificate and full charged cost.
- **Protocol:** [experiments/EXP-AMO-L5-PROTOCOL.md](experiments/EXP-AMO-L5-PROTOCOL.md).

## 7. L6 — Explicit-index Boolean tensor network for APS

- **Family:** adjacent BTN representation. **Status:** frozen design, unrun.
- **Experiment:** build exact Boolean circuit/network incidence data for
  `m=3,4` explicit labeled bases at bit sizes `b=16,24,32`, with base size
  `s=ceil(p^{1/m})`; count selector/mux vertices/edges, index and sign
  inputs, arithmetic-circuit gates, max vertex degree, total edges and a
  treewidth proxy. Compare at matched `m,b,s` with the hashed-base encoding
  pins from `research/hashed_ecdl_tensor_audit_20261107/README.md` and
  `crates/hashed-ecdl-tensor`; compute D.1 admission parameters and the
  direct-summation cost when recursion is not admitted. Truth-table parity
  over all index/sign inputs on `P_toy` checks the circuit encoding, not a
  contraction result.
- **Prediction:** explicit-selector network has `Omega(m s log s)`
  edges/vertices before the arithmetic circuit, exceeds the matched hashed
  encoding, and has no D.1 admission below astronomical `b`; tiny forced
  parity is exact but contraction cost exceeds direct join/enumeration.
- **Kill/positive:** no D.1 admission or edge count above hashed encoding on
  tested sizes is the expected negative; hidden table lookups treated as
  free invalidate the protocol; a positive requires a compact charged
  constructor with edge count below the hashed encoding and independent
  audit. Do not run a contraction unless the graph is compact.
- **Protocol:** [experiments/EXP-AMO-L6-PROTOCOL.md](experiments/EXP-AMO-L6-PROTOCOL.md).

## 8. Recording a result and stopping

Each executed experiment appends to its protocol file a `## Run record`
section with: source commit/hash, protocol and seed-manifest hashes, exact
commands, host/backend and isolation, every raw record path and hash, the
complete per-case table, failures/caps/timeouts, independent replay result,
and the decision under the predeclared rule. A timeout/cap is retained as
inconclusive; it does not establish nonexistence. Stop a lead's current
protocol once its predeclared positive, negative, obstructed or
inconclusive condition is met and independently checked; do not tune seeds
until a threshold moves. Any follow-up needs a fresh protocol/holdout and its
own admission.

## 9. Open blockers and non-claims

- `research-kb` executable/catalog remained unavailable in this session;
  prior-art checks use the local lead-atlas snapshot at commit `7c4f0fd480`
  and repository records (see [PRIOR_ART.md](PRIOR_ART.md)).
- The full 2026/3145 text was not available during the lead review; the
  workspace audit of 2026/3020 was read. L5's source gate remains explicit.
- No experiment was run, no benchmark record/leaderboard/validation update
  was made, no Rust implementation exists in this PR, and no speed,
  exponent, sub-rho or security claim is made.
