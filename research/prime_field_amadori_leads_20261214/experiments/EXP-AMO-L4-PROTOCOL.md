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

## Run record (2026-12-15, native root-crate execution)

Native execution of this protocol in the root crate (PR #8311), complementing
the standalone-crate run recorded above (2026-12-14, PR #8319). All results
`[pcc:unverified]`.

### Provenance

- Source commit: `8030a9fc01180a0b83275a28f9065bf7708dbf9d` (binary built from
  this commit; working tree clean at build time except session logs). The
  `analyse` subcommand that writes `analysis.json` from the records was
  committed in this PR's final commit; the record-producing code paths
  (toy-parity, ladder, replay) are identical to the cited commit.
- Protocol sha256: `58f2b4bd3a83d4d070e9927cac7637d1c2c3b2be978feddcbfcf9465884a4f94`.
- Seed manifest sha256: `284a18478ac8442abafa66dc0b09264fed612a21e5df12d860ca6ecfa1fba73e`.
- Host: local Linux 7.0.0-48-generic, AMD Ryzen Threadripper PRO 9975WX. No
  isolation tier: operation counts are the metric and are contention-free; the
  recorded `wall_ms` values are contended and are not claimed. Build profile:
  release with `CODEGEN_UNITS=16 LTO=off DEBUG=0` (op counts profile-independent;
  wall time not claimed).
- Exact commands (from the worktree root):
  - `./target/release/examples/aps_pair_root_join_check toy-parity --out research/prime_field_amadori_leads_20261214/runs/native-20261215/toy-parity --degree 24 --budget-ms 60000`
  - `./target/release/examples/aps_pair_root_join_check ladder --out research/prime_field_amadori_leads_20261214/runs/native-20261215/ladder`
  - `./target/release/examples/aps_pair_root_join_check replay --dir research/prime_field_amadori_leads_20261214/runs/native-20261215/ladder`
  - `./target/release/examples/aps_pair_root_join_check analyse --dir research/prime_field_amadori_leads_20261214/runs/native-20261215/ladder`
- Raw records: `runs/native-20261215/toy-parity/` (36 files), `runs/native-20261215/ladder/`
  (18 ladder + 18 evaluator + 9 rho + `replay_receipt.json` + `analysis.json`),
  preserved attempts `toy-parity-attempt1/` (MISMATCH run, console log),
  `toy-parity-attempt2/` (pre-record-schema binary, byte-identical toy records),
  `ladder-attempt1/` (pre-record-schema ladder records). Every file's sha256 is
  in `runs/native-20261215/RECORDS.sha256` (203 files).

### Stage 1: toy parity (P_toy × seeds 0,1,2)

9/9 cells PARITY: join == affine oracle; Split4-verified == oracle;
Expanded4-verified == oracle; resultant control over all 256 cross tuples
(genuine quadratics; same-x degenerate pairs recorded as
`resultant_degenerate_pairs` per the unit-control scoping); planted common-root
and near-miss controls verified; structural controls identical across cells
(two_fp=12, irreducible=0, disc_zero=4). Cross-implementation check: the unit
test `base_draw_matches_amadori_exp_8319_record` reproduces all 9 toy base
cells of PR #8319's committed `run_20261214/L4/results/stage1_toy.json`
exactly. Two comparator defects found and fixed during this run (solver-order
tuple canonicalisation; degenerate-pair resultant scoping) — see session log
2026-12-15; both are plumbing of the comparison arms, not of the method.

### Stage 2: charged ladder (P_ladder × seeds 0,1,2 × balanced/unequal)

18/18 cases `status=complete` (attempts 1–50, cap 64 never reached; no
timeout, no cap). Matched negation-folded rho run on the identical public
targets: rho logs equal the frozen target scalars (e.g. T16 rep0 = 14029).

Per-cell charged work (counted ops; `fmul+sq` = field_mul + field_sq from the
ledger; rho group ops = total_steps + table + starts + restarts + escapes +
collision checks):

| fixture | rep | profile | attempts | L4 fmul+sq | L4 group | rho group | ratio |
|---|---|---|---|---|---|---|---|
| T16 | 0 | balanced | 14 | 137580 | 14456 | 258 | 56.03 |
| T16 | 0 | unequal | 5 | 53087 | 5226 | 258 | 20.26 |
| T16 | 1 | balanced | 1 | 10048 | 1104 | 362 | 3.05 |
| T16 | 1 | unequal | 9 | 95385 | 9429 | 362 | 26.05 |
| T16 | 2 | balanced | 1 | 9916 | 1060 | 784 | 1.35 |
| T16 | 2 | unequal | 50 | 526597 | 51319 | 784 | 65.46 |
| T20 | 0 | balanced | 8 | 175730 | 15129 | 1166 | 12.98 |
| T20 | 0 | unequal | 41 | 994420 | 76948 | 1166 | 65.99 |
| T20 | 1 | balanced | 5 | 109642 | 9407 | 1231 | 7.64 |
| T20 | 1 | unequal | 24 | 582377 | 45162 | 1231 | 36.69 |
| T20 | 2 | balanced | 19 | 416666 | 35615 | 1012 | 35.19 |
| T20 | 2 | unequal | 23 | 557712 | 43124 | 1012 | 42.61 |
| P24a | 0 | balanced | 22 | 1560864 | 129834 | 1815 | 71.53 |
| P24a | 0 | unequal | 36 | 2776502 | 212512 | 1815 | 117.09 |
| P24a | 1 | balanced | 5 | 354926 | 29558 | 3453 | 8.56 |
| P24a | 1 | unequal | 12 | 925494 | 70837 | 3453 | 20.52 |
| P24a | 2 | balanced | 10 | 709486 | 59018 | 6843 | 8.63 |
| P24a | 2 | unequal | 36 | 2776022 | 212368 | 6843 | 31.03 |

Class note (declared gap): the repo rho reference (`prime_fast::rho_parallel`)
exposes group-op counters only, so the group-ops ratio is the only both-sided
class; L4 field mul+sq is one-sided and rho field work is `null` in the
records. No cross-class conversion is applied (protocol: "do not mix units";
consistent with PR #8319 deviation D8).

Log-log OLS slopes of cost vs p per replicate across the three rungs
(three-point descriptive fits, not exponent claims; `analysis.json`):

| profile | metric | per-rep slopes | mean | sample sd |
|---|---|---|---|---|
| balanced | L4 field mul+sq | 0.457, 0.615, 0.712 | 0.595 | 0.129 |
| balanced | L4 group ops | 0.417, 0.569, 0.671 | 0.552 | 0.127 |
| unequal | L4 field mul+sq | 0.675, 0.384, 0.316 | 0.458 | 0.191 |
| unequal | L4 group ops | 0.633, 0.342, 0.276 | 0.417 | 0.190 |
| (rho) | rho group ops | 0.331, 0.397, 0.406 | 0.378 | 0.041 |

### Independent replay

`replay` subcommand: for all 18 cases the scalar recomputed from the record
labels (`d = A·(-B)^{-1} mod r`) equals the evaluator custody scalar, the
affine zero-sum `[A]G + [B]Q = O` and the target identity `[d]G = Q` are
re-verified from the fixture alone, and the record's `verified_group_identity`
agrees. `replay_receipt.json`: 18/18 `all_passed=true`.

### Decision under the frozen rules

- **Exactness:** met (9/9 PARITY, both native comparators included).
- **Cost expectation:** the group-ops ratio is >= 1.0x on all 18 cells
  (range 1.35x–117.09x), so complete cost is not below matched rho on any
  rung in the both-sided class; both profiles lose to matched rho everywhere,
  as expected. Slope: balanced point estimates are >= 0.50 (0.595/0.552);
  unequal point estimates are below 0.50 (0.458/0.417) but within the wide
  three-point uncertainty (sd ~0.19, intervals contain 0.50). The slope
  verdict is therefore "consistent with the rho-like Θ(p^{1/2}) expectation
  within reported uncertainty", not a decisive confirmation; PR #8319's
  standalone slopes on the same rungs (balanced 0.768±0.129, unequal
  0.634±0.191) bracket the native ones within replicate noise.
- **Kill/stop:** not triggered (no ratio < 1.0x on three consecutive sizes;
  no root mismatch; cap 64 never reached).
- **Retry factor:** attempts per verified success span 1–50 and dominate the
  cold-cost spread (the T16 rep1 balanced cell recovers on attempt 1 at 3.05x
  rho; T16 rep2 unequal needs 50 at 65.46x).
- **Claim limit:** no sub-rho, exponent, security or complete-pipeline claim
  follows. All numbers `[pcc:unverified]`.
