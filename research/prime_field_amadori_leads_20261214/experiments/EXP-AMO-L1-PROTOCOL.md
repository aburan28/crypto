# EXP-AMO-L1 — Anchored-target APS

## Lead record

- **Lead:** L1, anchored-target APS with one fixed target summand.
- **Family:** Amadori-esque algebraic.
- **Status:** `frozen_design_unrun`; no experiment, implementation or
  measurement in this PR. All locally added statements are
  `[pcc:unverified]`.
- **Shared contract:** [EXPERIMENTS.md](../EXPERIMENTS.md) §0; seeds in
  [SEED_MANIFEST.json](../SEED_MANIFEST.json); machine card in
  [EXPERIMENTS.json](../EXPERIMENTS.json).

## Objective and mechanism

Fix one summand of the `m`-point zero-sum relation to the public target
`Q`. For `m=3`, take two labeled factor bases `V1,V2` of known points
`R_i=[u_i]G+[v_i]Q` and solve

```
S_3(X1, X2, x(Q)) = 0,    X1 ∈ V1,  X2 ∈ V2.
```

A signed solution `ε1 P1 + ε2 P2 + Q = O` (fix the fixed-summand sign to
`+1` by global negation) gives

```
A = ε1 u1 + ε2 u2,   B = ε1 v1 + ε2 v2,   A P + (B+1) Q = O.
```

If `B+1 != 0 mod r`, recover `d=-A/(B+1) mod r` and check `[d]G=Q`. Every
`B+1=0` tuple is explicitly retained as a degenerate/uninformative branch;
it must not be dropped or divided by zero. Standard APS `m=3` and matched
negation-folded rho are the comparison arms.

For the anchored `m=3` solver, use the exact quadratic-in-`X2` structure of
`S_3(X1,X2,xQ)`: iterate `X1∈V1` (or the smaller part), solve the quadratic
for roots `X2` over `F_p`/`F_{p²}`, retain roots whose x-coordinate occurs in
`V2`, and verify every sign combination by affine group addition. This
costs `O(|V1|)` `S_3`/root evaluations per base instead of materializing
`|V1||V2|` pairs. Also validate the complete result against exhaustive
`V1×V2` enumeration on the toy panel. Do not use a planted log or hidden
oracle in the solver; the target enters only as `(E,G,Q)` coordinates.

## Frozen panels and base sizes

### Toy parity stage

Use `P_toy` = `T101`, `T211`, `T1009` with fixed public `(E,G,Q)`.
For each seed `0,1,2` (stream `anchored-base`):

- draw `V1,V2` with `d1=d2=ceil(sqrt(r)/2)` labeled points each;
  exact sizes are `(6,6)` for `T101`, `(8,8)` for `T211`, and `(16,16)`
  for `T1009`, total `s=12,16,32`;
- uniform `(u,v) ∈ Z_r²` per point, duplicate-x/infinity rejection recorded;
- partition by draw order; record all labels and rejected draws.

Standard APS `m=3` comparator uses the same fixture/seed and three balanced
parts with total `s_std=3*ceil((6r)^{1/3}/3)` (rounded up to a multiple of
3): exact sizes `9,12,21` for `T101,T211,T1009`; draw its points from a
separate `standard-aps-base` stream and record its complete setup.

### Ladder stage

Use `P_ladder` = `T16,T20,P24a`. For each rung and seed `0,1,2`, derive
the public target `Q=[d]G` in evaluator custody from the stream; only
coordinates go to the solver. Anchored `m=3` base sizes are
`d1=d2=ceil(sqrt(r)/2)`, total `s=2d`. Standard APS `m=3` comparator uses
the frozen `s_std=3*ceil((6r)^{1/3}/3)` balanced base and existing native
solver. Base attempts resample labels/points only per the frozen stream;
if an attempt has no informative relation, charge every failed attempt up
to the cap of 64 attempts and retain capped cases. Do not alter base sizes
or caps after outcomes.

## Exactness, controls and charged ledger

1. **Toy complete parity:** exhaustive `V1×V2` affine oracle over all sign
   pairs (`ε1,ε2∈{±1}`, fixed `Q` sign `+1`), including the `B+1=0` branch;
   compare complete anchored root/coordinate and informative-recovery sets
   with the anchored solver. Run standard APS `m=3` on its own base and
   compare its complete roots/informative recovery to the affine oracle on
   `V1×V2×V3` (same `Q` check). Any mismatch, omitted sign, or missed
   degenerate branch is a correctness failure/negative.
2. **Ladder:** record anchored and standard APS complete charged work,
   accepted/informative relations, attempts, timeouts/caps and recovery.
   Use one matched negation-folded rho run on the identical public
   `(E,G,Q)` per seed/rung. Charge setup, base/labels, every `S_3`/quadratic
   root evaluation, domain membership, sign and affine verification,
   recovery and final check; keep field and group primitives separate.
3. **Controls:** planted known zero-sum anchored tuple (must recover),
   planted `B+1=0` tuple (must be recorded uninformative), no-relation
   control (must return complete empty set, not timeout), label permutation
   control (same point root set), sign/global-negation dedup control, and
   independent affine replay of every accepted tuple/scalar.
4. **Cost fit and ratio:** report complete cold work per rung,
   `C_anchored/C_rho`, `C_anchored/C_aps3`, and the log-cost slope
   `C_anchored` in `p` on `T16,T20,P24a` with uncertainty. Keep setup and
   online components separate; no wall claim without the timing protocol.

## Frozen prediction and decision rules

- **Prediction:** anchored `m=3` complete charged cost scales at least
  `Ω(p^{1/2})` and is `>=1.0x` matched negation-folded rho on all three
  ladder rungs; even with one fewer variable, it loses on charged complete
  cost to standard APS `m=3` at the same `p`. No sub-`p^{1/2}` slope is
  expected.
- **Negative for optimization:** if charged anchored complete cost is
  `>=1.0x` matched rho on all ladder rungs and loses to standard APS `m=3`,
  L1 closes as an optimization lead (the variable-count trade is
  measured, not assumed).
- **Positive gate:** any charged complete ratio `<1.0x` matched rho on three
  fresh consecutive sizes requires independent replay, a fresh holdout and
  complete accounting before it is believed or promoted; a scripted or
  planted-only case is not a result. Missing the `B+1=0` branch invalidates
  the protocol.
- **Inconclusive:** timeout, cap, incomplete relation base, or unmeasured
  cost component is retained as inconclusive, never as a negative theorem.
- **Stage 2 (`m=4` anchored, three parts `d_i=ceil(r^{1/3}/3)` with fixed
  `x(Q)`):** separately frozen after stage 1's implementation/protocol
  review; predicted dominated by standard APS `m=4`/rho or at most a
  constant component result. Do not fold its outcome into stage 1.

## Implementation target and checks

Rust-first: extend the existing native APS builder/example with an
anchored mode using fixed `x(Q)` and exact domain membership, or add a
small Rust crate beside this study reusing `prime_fast`, `S_3` and the
existing APS replay/fixture code. Add `#[cfg(test)]` controls for the
`B+1=0` branch, sign dedup and empty-root case; run the existing focused
APS tests and release library checks after implementation. Commit
source/protocol/manifest hashes before dispatch; no benchmark/leaderboard/
PCC update is authorized here.

## Source notes and claim limits

APS §3.2 samples all `m` factor-base points; no existing APS study fixes a
base summand to a target and reduces the variables. Standard `m=2` Semaev
limits and the APS/PKM algebraic-oracle atlas boundary remain context. This
protocol tests only the anchored mechanism and this factor-base sizing; no
assertion about all `m` or multi-anchor variants, no exponent or security
claim. All predictions and thresholds are `[pcc:unverified]`.

## Run record (2026-12-14)

Stage 1 toy parity executed locally in standalone Rust; parity 0 failures across 9 anchored + 9 standard cases, all 5 controls pass, planted `B+1=0` retained. Ladder/rho and stage2 not run. Full source, raw JSON and caveats: [run_20261214/L1/RESULTS.md](run_20261214/L1/RESULTS.md) and [RUN_REPORT.md](run_20261214/RUN_REPORT.md). All results `[pcc:unverified]`.
