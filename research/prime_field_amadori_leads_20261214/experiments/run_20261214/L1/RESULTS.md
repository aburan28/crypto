# EXP-AMO-L1 — anchored m=3 toy exactness (stage 1 only) [pcc:unverified]

Scope: the toy parity stage of `EXP-AMO-L1` on `T101`, `T211`, `T1009`, with
replicates `0,1,2`. The ladder stage (`T16`, `T20`, `P24a`), the matched
negation-folded rho arm, and any timing were **not run**. Nothing here is a
cost ratio, timing, exponent, sub-rho, security, or PCC/leaderboard claim. All
statements are `[pcc:unverified]`.

## Result

- Anchored m=3 root sets and relation sets match the independent exhaustive
  affine oracle exactly, on every fixture, replicate and attempt run (9 anchored
  cases, 9 standard APS cases, 1 to 3 attempts each). Parity failures: 0.
- Every informative recovery equals the evaluator log (`d = log` for T101 37,
  T211 73, T1009 701).
- All 5 control families pass on all three fixtures: planted informative,
  planted `B+1=0`, no-relation empty set, label permutation, sign dedup.
- No timeout, and no 64-attempt cap, was reached.
- The `B+1=0` branch was exercised only by the planted control. Natural anchored
  toy bases produced zero `B+1=0` tuples. The standard arm produced one natural
  `B=0` tuple (T101 rep1, attempt 0).

## Files

- Protocol (read-only): `/Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L1-PROTOCOL.md`
- Crate: `/Volumes/SSD990-2/amadori-runs/L1` (`Cargo.toml`, `src/{main,ec,seed,solve,json}.rs`; no dependencies)
- Source, protocol and seed hash manifest: `results/SOURCE_MANIFEST.json` and `results/SOURCE_MANIFEST.tsv`. Written before the final run. `run` recomputes all hashes and aborts on any mismatch.
- Fixture validation: `results/fixtures.json`
- Per-case raw JSON (every attempt, base, labels, rejects, tuples, comparisons, counts): `results/raw/<FIX>-rep<k>-anchored_m3.json` and `results/raw/<FIX>-rep<k>-standard_aps_m3.json`
- Controls: `results/raw/controls-<FIX>.json`
- Summary: `results/summary.json`. Stdout log: `results/run.log`.
- Build target: `/Volumes/SSD990-2/amadori-runs/L1/target`

Hashes from `SOURCE_MANIFEST.tsv`: crate aggregate `944353b4…2d8ff1`;
`src/main.rs` `319ce2f6…f5`; `src/solve.rs` `45e8c20a…f5`; `src/ec.rs` `083999d3…0912`;
`src/seed.rs` `98a71c79…04ab3`; `src/json.rs` `a3c74aba…4d54`; protocol `0f31dda1…5c01`;
`SEED_MANIFEST.json` `284a1847…73ba`; `EXPERIMENTS.md` `06cc48c7…e484`.
Study repo commit at manifest time: `d1d8ae68352b9c6e72c93120d58962bb1a840263`.

## Commands (in order)

```
export CARGO_TARGET_DIR=/Volumes/SSD990-2/amadori-runs/L1/target TMPDIR=/Volumes/SSD990-2/llm/tmp/opencode/tmp
cd /Volumes/SSD990-2/amadori-runs/L1
cargo test                                # 6 unit tests: SHA-256 vectors, master seed, uniform range, S3 coefficient identities, group order, sqrt
cargo build --release
./target/release/l1-anchored-m3 manifest  # writes results/SOURCE_MANIFEST.{tsv,json}
./target/release/l1-anchored-m3 run 2>&1 | tee results/run.log
```

## Fixture validation (all pass)

| Fixture | p | r | `#E(F_p)` = r | G on curve, rG=O | Q on curve | log d with Q=[d]G | Source of log |
|:--|--:|--:|:--:|:--:|:--:|--:|:--|
| T101 | 101 | 107 | yes | yes | yes | 37 | public fixture; matches |
| T211 | 211 | 227 | yes | yes | yes | 73 | public fixture; matches |
| T1009 | 1009 | 1013 | yes | yes | yes | 701 | evaluator brute force (not published in the protocol; solver never receives it) |

## Base construction

- Anchored: `d1=d2=ceil(sqrt(r)/2)` = `(6,6)`, `(8,8)`, `(16,16)`; total `12, 16, 32`.
- Standard APS m=3: `3*ceil((6r)^{1/3}/3)` = `9, 12, 21`, three balanced parts `(3,3,3)`, `(4,4,4)`, `(7,7,7)`.
- Labels `(u,v)` uniform in `Z_r^2` from the stream; points `R=[u]G+[v]Q`.
- Rejections (recorded per base): 16 in total across the case files, 13 `duplicate_x` and 3 `infinity`. Uniform-sampler rejections: 0 in every case.
- Stream: SHA-256 child seed per SEED_MANIFEST (domain, master, fixture, replicate, phase, logical index). First 8 bytes, big-endian, seed SplitMix64. `uniform_below` uses the manifest rejection rule. 29 stream identities were registered with no duplicates.
- Attempts: logical index `0..63` per (fixture, replicate, arm). A new attempt is drawn only when the previous attempt had no informative relation. The cap of 64 was never reached.

## Per-case results (parity true in every case)

Roots are `S_3`-zero pairs (anchored) or triples (standard), per attempt.
Inf. = informative tuples per attempt; deg. = degenerate tuples per attempt
(anchored `B+1=0`, standard `B=0`). Every recovered `d` equals the log.

| Fixture | Rep | Anchored attempts (informative at) | Anchored roots per attempt | Anchored inf. per attempt | Standard attempts (informative at) | Standard roots per attempt | Standard inf. per attempt | Standard deg. per attempt |
|:--|--:|:--|:--|:--|:--|:--|:--|:--|
| T101 | 0 | 1 (0) | [2] | [2] | 1 (0) | [3] | [3] | [0] |
| T101 | 1 | 1 (0) | [1] | [1] | 3 (2) | [1,0,2] | [0,0,2] | [1,0,0] |
| T101 | 2 | 2 (1) | [0,3] | [0,3] | 1 (0) | [1] | [1] | [0] |
| T211 | 0 | 3 (2) | [0,0,3] | [0,0,3] | 1 (0) | [1] | [1] | [0] |
| T211 | 1 | 1 (0) | [1] | [1] | 1 (0) | [1] | [1] | [0] |
| T211 | 2 | 1 (0) | [3] | [3] | 1 (0) | [1] | [1] | [0] |
| T1009 | 0 | 1 (0) | [2] | [2] | 1 (0) | [1] | [1] | [0] |
| T1009 | 1 | 1 (0) | [2] | [2] | 1 (0) | [2] | [2] | [0] |
| T1009 | 2 | 1 (0) | [2] | [2] | 1 (0) | [1] | [1] | [0] |

Attempts with no informative relation (all kept in the raw files and all
parity-checked): T101 rep1 standard attempts 0 and 1 (attempt 0 had one
degenerate `B=0` tuple); T101 rep2 anchored attempt 0; T211 rep0 anchored
attempts 0 and 1 (zero roots); and T101 rep1 standard attempt 1 (zero roots).

## Controls (all pass; `results/raw/controls-*.json`)

| Control | T101 | T211 | T1009 | Check |
|:--|:--:|:--:|:--:|:--|
| Planted informative: `R1+R2+Q=O`, `(u1,v1)=(3,5)`, `v2=7`, `B+1=13`, `A=-(B+1)d` | pass | pass | pass | tuple `(0,0),(+,+)` found, class `informative`, `d=log`, full parity |
| Planted `B+1=0`: `R2=-(Q+R1)` with labels `(-u1,-(v1+1))`, so `A=0` | pass | pass | pass | tuple recorded as `degenerate_B+1=0`, absent from the informative set, full parity |
| No-relation: first singleton-pair base whose oracle set is empty | pass | pass | pass | solver returns the complete empty set (attempt 0 in all three) |
| Label permutation (Fisher–Yates, stream `control-label-perm`) | pass | pass | pass | coordinate-level root and tuple sets equal; permuted-base parity holds |
| Sign / global-negation dedup | pass (2 tuples) | pass (3 tuples) | pass (2 tuples) | solver keys unique; `+Q` set equals solver set; `-Q` set is the exact negation image |

Independent replay: every tuple from the solver and from the oracle is checked
by scalar multiplication only, `A·G + (B+1)·Q = O` (anchored) or `A·G + B·Q = O`
(standard), and `[d]G = Q` for informative tuples. All pass (`replay_ok` in every comparison; no replay failures recorded).

## Charged operation counts (toy only; not a cost ratio)

Case totals (sum over attempts run). Field add/sub, mul, sqr and inv, group
add and double, and scalar `Z_r` ops are counted separately. Oracle work is
reported separately and is not charged. No timing was measured.

| Case | Setup field_mul | Solver field_mul | Solver group_add | Setup group_dbl |
|:--|--:|--:|--:|--:|
| T101 anchored (rep0) | 322 | 194 | 12 | 100 |
| T101 standard (rep0) | 260 | 268 | 18 | 86 |
| T211 anchored (rep0, 3 attempts) | 1800 | 546 | 18 | 577 |
| T211 standard (rep0) | 492 | 302 | 6 | 161 |
| T1009 anchored (rep0) | 1636 | 1580 | 12 | 525 |
| T1009 standard (rep0) | 1030 | 4643 | 6 | 327 |

Setup (base sampling by scalar multiplication) dominates the anchored toy cases.
Solver field work for standard APS on T1009 is large because the standard
solver makes a quadratic solve for every `(x1,x2)` pair. These are toy
counters for stage 1 only. They do not support any ratio, slope, or
"standard APS has an advantage over anchored" claim.

## Failures, caps, timeouts

- Parity failures: **0** across all cases and controls.
- Timeouts: none. The solver has no time budget and is pure arithmetic.
- Attempt caps (64): **none reached**.
- Degenerate tuples are retained in every case. None was dropped.

## Deviations and caveats (read before citing)

1. **Standard APS arm is a standalone S_3-quadratic solver** (`standard_solve`, `src/solve.rs`), not the repository's native APS builder or replay code. Its oracle `standard_oracle` is exhaustive on `V1×V2×V3`.
2. **F_p² roots are not computed.** Domain membership needs `x2 ∈ X(V2) ⊂ F_p`, so roots outside `F_p` cannot match a base point. Non-residue discriminants are counted as `nonrational_disc` and discarded. This is a documented simplification. It does not drop any valid relation.
3. **SplitMix64 output order** follows the `mixing` text in SEED_MANIFEST.json literally: the state is read before the increment. The reference SplitMix64 increments first. The frozen manifest governs, and the difference is recorded here, not silently changed.
4. **Control stream phases** `control-no-relation` and `control-label-perm` are not listed in SEED_MANIFEST.json. They use the same child-stream construction. Each controls file lists them under `control_streams_outside_manifest`.
5. **Planted controls** are built from label algebra, not by search. The informative case has `B+1=13` and `A=-(B+1)d`. The degenerate case has `A=0`. The solver receives only `(E,G,Q)` and the labeled base, never a planted answer.
6. **T1009 log = 701** is evaluator brute force, recorded in `fixtures.json` under `log_source`. The protocol publishes a log only for T101 and T211.
7. **Duplicate-x rejection is scoped per part.** Cross-part `x` coincidences are allowed and do occur.
8. **Control base changed once, before the final run, after a control failure (disclosed).** In the first full run, the `label_permutation` control on T211 used attempt 0's base, which had zero roots. The control required a nonempty root set, so it failed. I deleted that run's outputs, changed the control to use the first informative attempt's base (attempt 0 if none is informative), regenerated the manifest, and reran everything. No seed, size, cap, or threshold changed. The other controls were unaffected.
9. **`outcome.verified_group_identity` in the arm JSON is only a presence flag** (`true` whenever a scalar was recovered). The actual verification is `attempts[].comparison.replay_ok`. Cite that field, not the flag.
10. **Ladder stage and matched rho were not run.** There is no `P_ladder` run, no negation-folded rho, no cost slope, no ratio, and no timing. The protocol's ladder prediction is untested.
11. **Stage 2 (`m=4`) was not run.**
12. **The protocol's "existing focused APS tests and release library checks" do not apply.** The crate is standalone. Its own `cargo test` (6 tests) passed.

## Claim limits

- Toy exactness only, on `T101`, `T211`, `T1009`, with 3 replicates. The groups are tiny (r = 107, 227, 1013).
- No cost, speed, exponent, sub-rho, or "advantage over APS" claim is supported.
- The natural `B+1=0` anchored branch was not observed. Its handling is validated only by the planted control.
- The protocol predictions (`>=1.0x` rho, an `Omega(p^{1/2})` slope, losing to standard APS) are untested here and remain `[pcc:unverified]`.
- Nothing is promoted to PCC, a canonical graph, a leaderboard, `VALIDATION.json`, or a benchmark row.

## Decision under the protocol

Stage 1 (toy complete parity) **passes** on the frozen toy panel, with all
controls passing, under the caveats above. The ladder stage was **not run**, so
no optimization decision (negative, positive, or inconclusive) is made here.
