# EXP-AMO-L4 — APS m=4 split-S3 pair-root hash join

## Lead record

- **Lead:** L4, exact non-F4 relation finder for the APS `m=4` system.
- **Family:** Amadori-esque solver/baseline.
- **Status:** `frozen_design_unrun`; no experiment, implementation or
  measurement in this PR. Every locally added statement is
  `[pcc:unverified]`.
- **Shared contract:** [EXPERIMENTS.md](../EXPERIMENTS.md) §0; seeds in
  [SEED_MANIFEST.json](../SEED_MANIFEST.json); machine card in
  [EXPERIMENTS.json](../EXPERIMENTS.json).

## Objective and mechanism

Use the APS §3.4 identity
`S_4(x1,x2,x3,x4) = Res_Y(S_3(x1,x2,Y), S_3(x3,x4,Y))` to enumerate exact
four-point relations without building `S_4` or calling F4. For the curve
`y² = x³ + a x + b`, use one frozen native `S_3` formula (checked against
the existing implementation before the first run):

```
S_3(x1,x2,Y) = (x1-x2)^2 Y^2
  - 2 [(x1+x2)(x1*x2+a) + 2b] Y
  + (x1*x2-a)^2 - 4b(x1+x2).
```

For each pair `(x1,x2)` in `V1×V2`, solve
`S_3(x1,x2,Y)=0` over `F_p` or `F_{p²}` and hash canonical root keys
`Y` with payload `(x1,x2)`. Do the same for `V3×V4`; join equal root keys.
Each collision is a candidate cross-part quadruple, checked by the eight
sign patterns (global negation fixed) and affine group addition. A
checked tuple with label sum `(A,B)`, `B != 0 mod r`, gives
`d = -A/B mod r` and is checked by `[d]G = Q`. A tuple with `B=0` is retained
as uninformative, never dropped.

A fixed smallest quadratic non-residue `ν(p)` defines
`F_{p²}=F_p[√ν]` with canonical pair representation `(u,v)`; roots and
keys are identical iff their canonical pairs and field/tag are identical.
Discriminant-zero roots are emitted once; repeated roots across the two
pair tables are counted and deduplicated by the candidate tuple.

## Frozen panels and base construction

### Toy parity panel

Use `P_toy` = `T101`, `T211`, `T1009` with the fixed public `(E,G,Q)`.
For each of seeds `0,1,2`, draw 16 labeled points as in L2 (uniform
`(u,v) mod r`, rejection for duplicate x/infinity, record rejected draws),
partition by draw order into four parts of four, and compare the join's
complete root and informative-recovery sets with:

1. the exhaustive affine oracle on `V1×V2×V3×V4` and all eight signs;
2. the exact `S_3` common-root test over each of the `4^4=256` cross tuples
   (exact resultant/common-root identity check);
3. existing native `Split4` and `Expanded4` on the same base, labels and
   partitions.

Include explicit controls: a pair whose quadratic has two roots in `F_p`,
one irreducible quadratic with two roots in `F_{p²}`, a repeated-root
discriminant-zero pair, a common-root pair planted from a known zero-sum
quadruple, and a near-miss pair with no common root. Record every root and
sign case.

### Ladder panel and matched rho

Use `P_ladder` = `T16`, `T20`, `P24a` (see EXPERIMENTS.md) with exact
curve/generator/order checks. For each fixture, the target point `Q=[d]G`
is derived by the frozen `target-selection` stream in evaluator custody;
the solver receives only `(E,G,Q)` coordinates. The evaluator records `d`
for verification and replay after the solve.

For each rung and each seed `0,1,2`, run both frozen profiles:

- **Balanced:** total base size `s = ceil((3 r)^{1/4})` rounded up to a
  multiple of 4, with `s/4` points in each of `V1..V4`.
- **Unequal:** same `s`, weights `4:2:1:1`; allocate `floor(s*w_i/8)`
  points to part `i` and distribute any remainder one per part in order
  `0..3`; all parts must be positive (check before the call).

Each base attempt samples `s` fresh labeled points (distinct x, finite,
labels drawn from the frozen `base-selection` stream), splits the parts,
builds both pair-root tables, joins and checks candidates. Stop on the
first checked informative relation with `[d]G=Q`; if no informative
relation is found, resample a new base and charge every failed attempt up to
the frozen cap of 64 base attempts per case. Preserve capped/failed cases;
do not reroll a seed or raise the cap after seeing the result.

Matched negation-folded Pollard rho is run on the identical public
`(E,G,Q)` for the same seeds/targets, with its complete setup, walk,
collision recovery and verification charged. Record both native operation
vectors and any repository-pinned unit conversion separately; do not mix
units.

## Charged ledger

Charge: curve/setup and non-residue selection; every base draw/rejection;
point combines and label additions; pair-table construction (every `S_3`
evaluation, discriminant, square root/Legendre symbol, extension-field
operation, hash insert/lookup); join comparisons; duplicate/candidate
checks; every sign-pattern group sum; label/informative checks; recovery
and `[d]G=Q` checks; all retries. Record `table_entries` per side, hash
probes, peak memory (or declared cap), wall/CPU only if measured under the
repository timing protocol. The primary rung metric is complete cold native
work for one recovered public target, not table-build alone.

## Frozen prediction and decision rules

- **Exactness:** complete root and informative-recovery sets equal Split4
  and the affine oracle on all `P_toy` cells/seeds; no sign, duplicate,
  `F_{p²}` root or boundary case is omitted.
- **Cost expectation:** the complete cold cost fit against `p` on
  `T16,T20,P24a` has slope at least `0.50` within its reported uncertainty,
  and complete cost is not below matched negation-folded rho on any rung
  (`ratio >= 1.0x`). Both balanced and unequal profiles are expected to
  lose to matched rho.
- **Kill/stop:** any root mismatch or missing `F_{p²}`/sign case is an
  implementation defect and a negative for that implementation; a charged
  ratio `<1.0x` to matched rho on three consecutive sizes without
  independent replay and a fresh-size check is not accepted; memory beyond
  the declared cap is an implementation failure, not a mathematical
  obstruction. A slope `<0.50` on fresh sizes is a surprising signal that
  must be independently replayed before belief.
- **Claim limit:** L4 is a solver/baseline lead with predicted rho-like
  exponent `Θ(p^{1/2})`. No sub-rho, exponent, security or complete-pipeline
  claim follows.

## Implementation target and checks

Rust-first: add the pair-root join builder in the existing root crate
(near `src/cryptanalysis/aps_single_relation.rs` and its example/test
suites) or a small Rust crate beside this study, reusing `prime_fast` and
existing `S_3`/resultant definitions. Include `#[cfg(test)]` cases for
`S_4=Res_Y(S_3,S_3)`, quadratic roots over `F_p`/`F_{p²}`, discriminant
zero, canonical hashing and all visible sign patterns. Before dispatch
commit source/protocol/manifest hashes; run the existing focused APS
example tests and release library checks. Independent replay of every
accepted tuple and final scalar is part of the result, not an optional
follow-up. No benchmark/leaderboard/PCC update is authorized by this
protocol.

## Source notes and claim limits

APS §3.4 defines the split-`S_3` presentation; existing native Split4 and
Expanded4 studies check correctness on tiny fixtures. This experiment adds
the explicit pair-root hash-join implementation and the complete charged
ladder comparison, not a new summation construction. McGuire–Mueller direct
evaluation and generic pair-table lower bounds remain context; no novelty
absence or asymptotic advantage is claimed. All predictions, thresholds
and accounting proposals are `[pcc:unverified]`.

## Run record (2026-12-14)

Stage 1 toy parity and stage 2 16/20/24-bit ladder executed locally in standalone Rust; toy parity 36/36 cases, ladder all 9/9 recoveries per arm, field mul+sq ratio >1x vs matched rho everywhere, one T16 group-op ratio 0.72x; native Split4/Expanded4 not run. Full source/raw records: [run_20261214/L4/RESULTS.md](run_20261214/L4/RESULTS.md) and [RUN_REPORT.md](run_20261214/RUN_REPORT.md). All results `[pcc:unverified]`.
