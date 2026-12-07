# The E' engine check: x-frames on the 2-isogenous curve E' = E/<T0> against E, at engine cost (frozen before data)

Status: DRAFT until the freeze commit named in `FREEZE.md`; no confirmatory data before that commit.
Pre-freeze amendments (2026-12-05, before any data, recorded in git): P7 reworded twice (first to a
constant unit factor, then, when the factor was found to be cell-dependent, to the target sequences only) and the
yield sizes set after the instrument control and the smoke; see "Unit note".

## Question

Wave-7 lead L3 (`research/curve25519_wave7_untried_20261122/L3_translated_involution/`, validated
pass_with_errata) measured, by exact census, that plain x-frames on the 2-isogenous curve E' = E/<T0>
cover more order-r targets than x-frames on E: 1.22 to 1.24x at t = 4, 1.10 to 1.12x at t = 5, 1.05 to
1.06x at t = 6, fading as about 1 + c/2^t [pcc:unverified]. That was coverage only. Does the gain survive
at engine cost: is the F4 decomposition of an m = 2 bits system on E' as cheap as on E, does the engine
find the relations the census predicts on E' as on E, and what is the derived cost per relation on E'
against E once the isogeny transport of the target is charged?

## Mechanism (stated before data)

E(F_p) is cyclic of order 8r with one rational 2-torsion point T0 = (0, 0); E'(F_p) = Z/2 x Z/4r with all
of E'[2] rational. The order-r subgroups correspond under the isogeny phi (injective on E[r]). An x-frame
base B = {P : x(P) in V} is closed under negation on both curves; within-fibre relations P - (-P) land in
the order-r subgroup on 2 of 8 cosets on E and on 4 of 8 on E' (L3 DESK, Theorem 4 and section 3), which
is the L3 model of the gain, about N/2 more covered points for N columns. The m = 2 decomposition system
depends only on (t, m, form) and the short-Weierstrass coefficients through S3, so its F4 cost should not
depend on the curve beyond noise. Transport: an E target R is decomposed on E' as phi(R); phi costs one
inversion and a few multiplications per target.

## Instrument

- Binary: `target/release/curve25519_family` built from this branch at the freeze commit, sha256 in
  `FREEZE.md`; the explicit short-Weierstrass input `w=<p>,<a>,<b>` and the `twoisog` subcommand are the
  engine additions of this task (commit named in `FREEZE.md`); the Montgomery paths are unchanged, which
  P7 checks against recorded cells.
- Curves: the family miniatures k = 16 (p = 65437, A = 1058), 18 (p = 262133, A = 78), 20 (p = 1048573,
  A = 926); E' = E/<T0> for each from `twoisog K` (the `w=` string it prints; #E' = #E asserted by the
  instrument; the same r).
- Frames: translation frames lo in [0, p) of the short-Weierstrass x, `lo = splitmix64(2026120500*1000 +
  10000 k + 1000 t + 100 (tag + role) + j) mod p`, tag E = 1, E' = 2, A/A = 3 (a second independent set on
  E), role 0 for data and 8 for smoke, j = 0..199. Base kind `bits`: V = [lo, lo + 2^t).
- Census cells: `subcensus <curve> bits t 0 <lo> 2` for every (k, t in {4, 5, 6}, arm in {E, E', A/A},
  j in 0..199): exact m = 2 coverage `covered_points.m2` of the order-r subgroup.
- Cost cells: `f4sub <curve> bits t 0 <lo> 2 sym N SEED 600` for arms E and E', frames j < 10 at t = 4, 5
  (N = 20 targets) and j < 5 at t = 6 (N = 10), `SEED = 2026120500 + 100000 (tag + role) + 10000 k + 1000 t
  + j`. Unit: `field_ops` (counted F_p multiplications of the F4 row reduction) per target, complete
  targets only; system descriptors `n_vars, sym_terms, input_terms, input_degree`.
- Yield cells: `f4sub` with N = 20,000 targets at (16, 4) and N = 10,000 at (16, 5) on frame j = 0 of
  arms E and E', SEED with j = 999; a hit is a target with `complete` and not `inconsistent`.
- Transport: per-target charge of one phi evaluation from `twoisog`'s `transport_cost_per_point`,
  inversions charged at 1.5 ceil(log2 p) multiplications (Fermat; derived), added to the E' arm's cost
  per target in P4.
- One process at a time per arm; RAYON_NUM_THREADS=1; shared 4-core host (counted units only; wall
  time is recorded but not analysed).

## Estimators (frozen `analyse.py`)

Mean coverage per (k, t, arm) over frames; ratio of means E'/E with a 95 % percentile bootstrap over
frames (2000 resamples, unpaired); same for A/A. Cost: mean `field_ops` per target per frame, then the
ratio of means E'/E over frames with the same bootstrap. Derived cost per relation
C = (cost per target + transport) / (coverage / (r - 1)); its E'/E ratio with a joint bootstrap. Engine hit
rate: hits against N * coverage(j = 0) / (r - 1), z = (hits - expected) / sqrt(expected).

## Predictions (numeric, written before data; a failed prediction stays failed)

- P1 (positive control, census reproduces L3): for each of the 18 (k, t, arm in {E, E'}) cells, the mean
  coverage over 200 translation frames is within 3 standard errors of L3's 2000-frame Moebius null mean
  (`l3_baselines.json`; SE = sd_L3 sqrt(1/2000 + 1/200)); at least 17 of 18.
- P2 (the lead at the engine's base): E'/E coverage ratio in [1.12, 1.33] at t = 4, [1.04, 1.18] at t = 5,
  [1.01, 1.11] at t = 6, in every k; the bootstrap CI excludes 1 at t = 4 and 5 in all 6 cells and at t = 6
  in at least 2 of 3.
- P3 (cost per target): E'/E ratio of mean `field_ops` per target in [0.90, 1.10] at all 9 (k, t), and the
  four system descriptors identical between E and E' at each (k, t).
- P4 (cost per relation, derived, transport charged): E'/E < 1 with the bootstrap upper bound below 1 at
  t = 4 and 5 in all 6 cells; the transport share of the E' per-target cost is below 1e-3.
- P5 (engine hits = census): in the 4 yield cells, |z| <= 3.
- P6 (A/A, negative control): the A/A ratio's CI contains 1 in at least 8 of the 9 (k, t) cells.
- P7 (instrument): the binary's sha256 in every cell record equals the freeze value, and the new binary
  reproduces the per-target `target_x` sequences of three recorded cells exactly (`control_check.py`:
  flat study k = 20 subflat D = 12 m = 3, D = 7 m = 4, and the k = 24 explicit Montgomery member
  D = 12), which binds the curve, generator and seed paths that the engine edit refactored. The
  recorded `field_ops` are not reproduced (see "Unit note"); their per-cell ratios are recorded as a
  disclosure, not a pass criterion.

## Unit note (found before the freeze, 2026-12-05)

The F4 library on today's main counts `field_ops` differently from the binary of 2026-11-15 (5abc70ba)
on identical systems, and not by one factor: the recorded flat-study cells give 90,960,567 against
27,263,959 per target at k = 20 subflat D = 12 m = 3 (3.336x; the same at the k = 24 member), and
66,510,502 against 24,975,934 at D = 7 m = 4 (2.663x), with identical targets. A binary built from main
without this task's engine edit gives the same new values, so the change is upstream (this clone is
shallow; the commit is not bisected here). This study compares E against E' within one binary, so its
ratios do not depend on the unit, but its absolute `field_ops` must not be compared with the wave-6 and
flat-study numbers. The smoke also showed that the per-target cost is identical between E and E' to the
last digit (the F4 run does not depend on the curve coefficients), so P3 is expected to hold exactly and
P4 reduces to the inverse of the coverage ratio plus the transport term.

## Verdict rule

Instrument valid iff P1, P5, P6 and P7 hold. If the instrument is not valid: no verdict. If valid: the
lead is "confirmed at engine level" iff P2, P3 and P4 hold; otherwise "not confirmed", naming the failed
prediction. Either way this is a component effect on the algebraic track; it changes no leaderboard row
and no distance to rho (imported from `curve25519_frame_search_20261103`: best algebraic arm 18x
rho-neg at w = 0, 9.6e5x at 0.1, 5.9e6x at 1 [pcc:unverified]); a coverage factor of at most 1.24 at t = 4
cannot change those orders.

## Budget and disclosures

Estimated < 2 h CPU on one core (census 5,400 cheap calls; cost 2 x 3 x (10 x 20 + 10 x 20 + 5 x 10)
F4 runs at about 0.04, 0.22 and 2.3 s per target; yield 2 x 20,000 + 2 x 10,000 small F4 runs). Smoke (role 8 seeds, 20 frames, 3 targets, 200 yield
targets) under `smoke/`, labelled "smoke, not data". No Conductor task (not installed here), EKS run,
S3 checkpoint (the upload token expired on 2026-11-12 and the AWS CLI is absent), benchrec record,
VALIDATION.json or pcc claim is reachable from this runtime; the research knowledge base and the lead
atlas are unreachable (disclosed; sources checked are repository files). Every result sentence will
carry [pcc:unverified].

Sources checked: `research/curve25519_wave7_untried_20261122/L3_translated_involution/{README.md,
DESK.md, PROTOCOL.md, analysis/summary.json, validator-report.json}`,
`research/curve25519_frame_search_20261103/README.md`, `research/curve25519_flat_exponent_20261115/`
(control cells), `src/bin/curve25519_family.rs`, `src/cryptanalysis/ic_framework/subgroup_semaev.rs`.
