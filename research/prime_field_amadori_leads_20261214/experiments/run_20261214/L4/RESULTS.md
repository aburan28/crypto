# EXP-AMO-L4 run record: APS m=4 split-S_3 pair-root hash join (standalone Rust)

Status: executed locally in `/Volumes/SSD990-2/amadori-runs/L4`. Everything below is `[pcc:unverified]`.
No repository was edited, nothing was committed or pushed, no cloud resources were used, and no timing or speed claim is made (no wall/CPU timing was recorded; counters only).

## 1. What was built

Standalone zero-dependency crate `amadori_l4` (`Cargo.toml`, `src/*.rs`):

- `sha256.rs`: SHA-256 (checked against the `abc` vector and the master-seed derivation in SEED_MANIFEST.json).
- `rng.rs`: SEED_MANIFEST child streams (SHA-256 domain-separated, SplitMix64, rejection `below(n)`), target scalar `d = 1 + (be_u64(digest[0..8]) mod (r-1))`.
- `field.rs`: F_p arithmetic with global class counters (add, mul, sq, inv, group, probe, compare, label), Tonelli-Shanks sqrt, Legendre, smallest non-residue `nu(p)`, Miller-Rabin primality.
- `curve.rs`: affine short-Weierstrass arithmetic, double-and-add scalar multiplication, point counting (validation only).
- `join.rs`: protocol S_3 coefficients, quadratic roots over F_p and F_p2 = F_p[t], t^2 = nu(p) (canonical keys `(1,y,0)` or `(2,u,v)`, discriminant-zero emitted once), pair-root hash join (V1xV2 probes a table built from V3xV4), eight-sign group check with label sums (A,B), `d = -A/B`, exhaustive affine oracle over V1xV2xV3xV4 x 8 signs, Sylvester-resultant common-root test over the 256 cross tuples.
- `rho.rs`: Brent-style x-partitioned rho (16 partitions) with negation-class collision detection (see deviation D5).
- `runs.rs`, `main.rs`: validation, manifest, stage 1, stage 2, JSON output.

## 2. Validated fixtures (`results/validate.json`)

All six fixtures pass: p and r prime, curve non-singular, G on curve, `[r]G = O` with `G != O` (so ord G = r), counted `#E(F_p) = r` by full Legendre enumeration.

| id | p | r | a | b | G | Q / target | Q check |
|---|--:|--:|--:|--:|---|---|---|
| T101 | 101 | 107 | 59 | 6 | (78,4) | Q=(28,28), d=37 (public log) | `[37]G=Q` |
| T211 | 211 | 227 | 166 | 158 | (155,121) | Q=(79,79), d=73 (public log) | `[73]G=Q` |
| T1009 | 1009 | 1013 | 1 | 14 | (0,425) | Q=(779,357), d=701 (brute-force dlog; no public log in EXPERIMENTS.md) | `[701]G=Q` |
| T16 | 65353 | 65003 | 1 | 16 | (1,15165) | ladder, derived | counted |
| T20 | 550813 | 550657 | 310059 | 228047 | (470175,462863) | ladder, derived | counted |
| P24a | 16777199 | 16782299 | p-3 | 31 | (2,5412647) | ladder, derived | counted (full enumeration) |

S_3 identity self-test (roots of S_3(x1,x2,Y) equal `x(P1+P2)`, `x(P1-P2)`): exhaustive over all point pairs on T101 (5512), T211 (25312), T1009 (511060); sampled over `G, 2G, ..., 40G` on T16/T20/P24a (780 pairs each). All pairs agree.

## 3. Stage 1: toy exactness (`results/stage1_toy.json`)

Design: 16 labeled points per seed (attempt index 0 of the base-selection stream), partitioned into V1..V4 of four points by draw order. Seeds 0,1,2. Three fixtures.

| check | result |
|---|---|
| cells (fixture x seed x case) | 36 (main + 3 controls each) |
| cases passing | 36 / 36 |
| pair-level root parity (`pair_roots` vs `{x(Pi+Pj), x(Pi-Pj)}`) | 1152 / 1152 |
| relation set: join vs exhaustive affine oracle (symmetric difference) | 0 in every case |
| matched root-key set vs oracle-derived keys (symmetric difference) | 0 in every case |
| resultant common-root test vs oracle tuple set (256 tuples/case) | 0 mismatches |
| accepted relations total | 344 (informative 335, zero-label 9) |
| informative d equal to evaluator d | 335 / 335 |
| planted informative zero-sum (A,B) with B=1 recovers d | pass in all 12 cells |
| planted zero-label relation retained as uninformative | pass in all 12 cells |
| near-miss (sum = G, not O) has no relation for the planted tuple | pass in all 12 cells |

Controls on synthetic pairs over all x1<x2 in F_p (roots checked as Fp2 evaluations of S_3):

| fixture | pairs with two F_p roots | pairs irreducible (F_p2 roots) | discriminant zero on fixture curve |
|---|--:|--:|---|
| T101 | 2506 | 2544 | 0 (see D3) |
| T211 | 11081 | 11074 | 0 |
| T1009 | 254018 | 254518 | 0 |

Discriminant-zero control was built on an auxiliary curve over the same field (`b' = -(1+a)`, so x=1 is 2-torsion); the single double root is checked as an S_3 root in F_p2 for every fixture. See D3.

Stage 1 claims are limited to these toy cells. The "Split4" and "Expanded4" native comparators were NOT run (see D1).

## 4. Stage 2: ladder (`results/stage2_ladder.json`)

s = ceil((3r)^(1/4)) rounded up to a multiple of 4: T16 -> 24, T20 -> 36, P24a -> 88.
Balanced: s/4 per part. Unequal (4:2:1:1): parts 12/6/3/3, 19/9/4/4 (T20), 44/22/11/11 (P24a). Cap 64 base attempts per profile; bases are shared by profile at the same attempt index. Rho: matched negation-class walk, same public (E,G,Q), 64 start cap.

Solver inputs are only (a,b,p), G and Q. The scalar `d` is withheld from solver code and compared only after the solve. Evaluator scalars and Q coordinates are in `results/stage2_ladder.json` under `evaluator_targets` (see D9).

| rung | rep | s | balanced attempts | unequal attempts | rho steps | recovered (bal/unq/rho) | balanced/rho field mul+sq | unequal/rho field mul+sq | balanced/rho group ops | unequal/rho group ops |
|---|--:|--:|--:|--:|--:|---|--:|--:|--:|--:|
| T16 | 0 | 24 | 14 | 5 | 1178 | ok/ok/ok | 28.46 | 11.05 | 7.60 | 2.75 |
| T16 | 1 | 24 | 1 | 9 | 797 | ok/ok/ok | 2.45 | 23.49 | 0.72 | 6.07 |
| T16 | 2 | 24 | 1 | 50 | 332 | ok/ok/ok | 3.26 | 174.53 | 1.00 | 47.67 |
| T20 | 0 | 36 | 8 | 41 | 1052 | ok/ok/ok | 35.37 | 201.76 | 7.65 | 38.86 |
| T20 | 1 | 36 | 5 | 24 | 3636 | ok/ok/ok | 10.68 | 57.14 | 2.08 | 9.98 |
| T20 | 2 | 36 | 19 | 23 | 1701 | ok/ok/ok | 65.62 | 88.54 | 13.50 | 16.33 |
| P24a | 0 | 88 | 22 | 36 | 13569 | ok/ok/ok | 117.20 | 213.26 | 8.80 | 14.40 |
| P24a | 1 | 88 | 5 | 12 | 7145 | ok/ok/ok | 46.01 | 122.77 | 3.55 | 8.51 |
| P24a | 2 | 88 | 10 | 36 | 11480 | ok/ok/ok | 61.97 | 248.06 | 4.68 | 16.82 |

Every profile run completed within the 64-attempt cap, and every recovered d matched the evaluator d. The rho counters show one start per case (no degenerate restarts recorded in these 9 cases). Table entries per side: balanced 72 (T16), 162 (T20), 968 (P24a); unequal 18, 32, 242 (side 34 table).

Planted controls in each rung (balanced partition): planted informative relation recovers the evaluator d (pass 9/9); near-miss has no relation for the planted tuple (pass 9/9).

Log-log OLS slope of cost vs p over the three rungs (three points; descriptive only, not a fit claim):

| profile | metric | per-rep slopes | mean | sd |
|---|---|---|--:|--:|
| balanced | field mul+sq | 0.629, 0.788, 0.885 | 0.768 | 0.129 |
| balanced | group ops | 0.417, 0.566, 0.668 | 0.550 | 0.126 |
| unequal | field mul+sq | 0.851, 0.560, 0.491 | 0.634 | 0.191 |
| unequal | group ops | 0.633, 0.341, 0.276 | 0.417 | 0.190 |
| rho | field mul+sq | 0.365, 0.269, 0.406 | 0.347 | 0.070 |
| rho | group ops | 0.389, 0.291, 0.445 | 0.375 | 0.078 |

Reading against the protocol: the field mul+sq ratio is above 1.0x for every rung and replicate for both profiles, consistent with the predicted "loses to matched rho" direction. The group-op ratio is below 1.0x in one cell (balanced, T16 rep 1: 0.72x) and about 1.0x in another (balanced, T16 rep 2: 1.00x). The protocol's kill rule (ratio below 1.0x on three consecutive sizes) is not triggered; the cells are single-target samples and the T16 rung is small. Units are not converted between classes; no single cross-class ratio is reported.

## 5. Deviations and caveats

- **D1 (no native Split4/Expanded4 comparison).** The task asked for a standalone crate with zero dependencies and no repository edits, so the repository's `Split4`/`Expanded4` were not called. The comparators actually used are (i) the exhaustive group-only affine oracle and (ii) the exact Sylvester-resultant common-root test over all 256 cross tuples.
- **D2 (not in a repository, no PR).** Per the instruction, no commit, push or PR was made; the crate lives only under the L4 run directory.
- **D3 (discriminant-zero control moved to an auxiliary curve).** On each fixture curve the pair discriminant is never zero over F_p: a double root needs 2P1 = O or 2P2 = O, and the fixtures have odd prime order, so E(F_p) has no 2-torsion. The control is therefore built on the auxiliary curve `y^2 = x^3 + a x + b'`, `b' = -(1+a)`, with x = 1 a root (2-torsion x); the auxiliary curve is not a fixture and is labelled as such in the JSON.
- **D4 (seed-manifest extensions and mixing detail).** The manifest's SplitMix64 description applies the mixing to the pre-increment state (`z = state; state += INC; mix(z)`), which is what is implemented. Two phases not listed in SEED_MANIFEST.json are used: `rho-partition` (rho partition constants, idx 0) and `rho-start` (rho start scalars, idx 0). Stage 1 uses the `base-selection` stream at idx 0 (16 points); stage 2 uses idx 0..63 per the manifest. Controls use the main base draw with a substituted point, with the replaced point's label derived from the evaluator d (control construction only, not solver input).
- **D5 (a rho design fault, found and fixed in this run).** A first version walked on negation-folded canonical points. Its partition selection allowed a length-2 trap (`Y = -(X+R_j)` followed by the same partition gives back X), so every Brent collision was trivial and all 64 starts were wasted in several cells. The shipped version walks on actual points with x-keyed partitions and detects x-equal collisions, handling sign collisions with the `d = -(a_t+a_h)/(b_t+b_h)` formula. The failing version's output was discarded and is not reported as a result. Every reported rho result comes from the shipped version.
- **D6 (partial-attempt charging).** Within an attempt the full pair join and sign checks complete before the stop decision; the first informative relation is then checked by `[d]G=Q` plus an in-process replay (sum recomputation and `A + B d = 0`). The replay is code in this crate, not an independent implementation.
- **D7 (single rho variant).** One matched negation-class Brent rho was run with 16 partitions; no rho tuning was done. Rho setup (partition constants) is charged to setup; start scalars are not charged as group work.
- **D8 (costs are native counts only).** No wall or CPU time was measured and none is claimed. Memory is reported only as table entries per side; no peak-bytes measurement. No unit conversion is applied.
- **D9 (evaluator custody).** The target scalars and Q coordinates are written into `stage2_ladder.json` under `evaluator_targets` after the run, as the protocol's "released with the result record" step. The solver functions take only (curve, G, Q, r); `d` is used only in the post-solve comparison.
- **D10 (fixtures).** Fixture coordinates were taken from the EXPERIMENTS.md table. The fixture files under `research/aps_replay_20261029/fixtures/` were located but not compared byte-for-byte. The T1009 public log is not given in EXPERIMENTS.md; d = 701 was found by brute force and checked.
- **D11 (no independent replay).** All accepted tuples and final scalars are re-checked in-process (group recomputation, `A+Bd=0`, `[d]G=Q`). An independent implementation replay was not run.
- **D12 (prime-field pair sets).** On real base points every pair root lies in F_p (x of a real point sum). F_p2 roots appear only in the synthetic irreducible control, as required by the protocol's controls list.

## 6. Determinism and reproducibility

- `stage2` was executed twice; the two JSON outputs are byte-identical (`cmp`). `stage1` was also re-run and is byte-identical.
- Counters are deterministic (no timing included), so cost records reproduce bitwise.

## 7. Source, protocol and seed hashes

Hashes are in `results/manifest.json` (written by the binary before the final stage runs) and cross-checked with `shasum -a 256` in `results/shasum_cross_check.txt`:

- `src/*.rs` and `Cargo.toml`: see `results/manifest.json` (`source_files`).
- Binary `target/release/amadori_l4`: `6bca27f466a26f01c19cd2b9ce3c9275537f8665332697beb6101268c586920a` (shasum prefix, full in cross-check).
- `EXP-AMO-L4-PROTOCOL.md`: `cc97b703c4a2aed988401b6de3981fc7639d7be9debe167045a416401faa1445`
- `EXPERIMENTS.md`: `06cc48c70d64999b9c46e0182fe09aaffe67df470f8de33234d16ad91532e484`
- `SEED_MANIFEST.json`: `284a18478ac8442abafa66dc0b09264fed612a21e5df12d860ca6ecfa1fba73e` (equals recorded `SEED_MANIFEST.sha256`)
- Master seed `85b1e2a3c3a82d1bcacf901ddfda7e346677840ec9f37e8a4dc62ba2561db4f6` reproduced from `isogeny-labs/crypto/prime-field-amadori-leads/2026-12-14/v1`.

Run start/finish (UTC, from `date -u`): `results/run_started_utc.txt`, `results/run_finished_utc.txt`.

## 8. Exact commands

```
cd /Volumes/SSD990-2/amadori-runs/L4
export CARGO_TARGET_DIR=/Volumes/SSD990-2/amadori-runs/L4/target TMPDIR=/Volumes/SSD990-2/llm/tmp/opencode/tmp
cargo build --release
./target/release/amadori_l4 manifest  > results/stdout_manifest.txt  2> results/stderr_manifest.txt
./target/release/amadori_l4 validate  > results/stdout_validate.txt  2> results/stderr_validate.txt
./target/release/amadori_l4 stage1    > results/stdout_stage1.txt    2> results/stderr_stage1.txt
./target/release/amadori_l4 stage2    > results/stdout_stage2.txt    2> results/stderr_stage2.txt
./target/release/amadori_l4 stage2 >/dev/null   # determinism replay; compared with cmp against results/stage2_ladder_run1.json
shasum -a 256 src/*.rs Cargo.toml <protocol> <EXPERIMENTS.md> <SEED_MANIFEST.json> target/release/amadori_l4 > results/shasum_cross_check.txt
```

Build warnings (unused `identity`, unused `k`) are harmless and left in place.

## 9. Claim limits

- No sub-rho, exponent, security, leaderboard, benchmark or PCC claim follows. The rho-like expectation of L4 is not tested beyond the three rungs above.
- The log-log slopes are a three-point descriptive fit per replicate, with replicate spread shown; they are not a claim about the asymptotic exponent.
- The ratio cells are single-target samples with one rho walk each and a small number of rungs; the group-op ratio at T16 is close to or below 1.0x in two cells, so the "always loses to rho" prediction is only partly supported at this size.
- All exactness results are toy-panel results on three curves (T101, T211, T1009); the ladder runs check recovery, not relation-set equality against an oracle (the oracle is toy-only by design).
