# P-192 quartic conic-residual expansion protocol — 29 November 2026

## Question and decision rule

Change the residual universe of the retained P-192 plane-quartic experiment.
Instead of extending the completed fixed-base line schedule, construct
nonsingular conics through five points of the accepted 9,978-point quartic
base.  A conic meets a plane quartic in degree eight.  After the five known
simple intersections are removed, the residual has degree three.  Admit only
sections whose residual cubic splits into three distinct rational points,
promote those points explicitly, check the complete degree-eight divisor in
the actual quartic Jacobian, apply the retained back map, and independently
replay the geometry and P-192 rows.

The primary bounded positive gate is all of:

1. 512 admitted conic relations within the frozen 8,192-candidate cap;
2. 512/512 actual Khuri--Makdisi zero checks and independently replayed
   geometry/back-map/P-192 zero sums;
3. positive combined rank gain over the retained rank 428; and
4. at most six promoted projected columns per unit of rank gain, strictly
   improving the accepted vertical expansion's `10111/413 = 24.482`.

Report conic-only and combined rank, left nullity, all collisions, promoted
quartic points, promoted projected columns, and both promotion/rank ratios.
Positive collection efficiency is not a complete matrix, target recovery, or
matched-rho speedup.  Recovery remains `not reached` unless a verified
dependency includes a predeclared target coefficient and independently
replays its scalar.

## Requirements frozen from the request

| Requirement | Frozen evidence gate |
|---|---|
| changed residual universe | degree-eight nonsingular conic sections, never another fixed-base line scan |
| actual target relations | complete conic divisor, factor product and actual KM zero check for every admitted row |
| transfer | evaluate every new point with retained `B=f_*`; check subgroup membership and every transported P-192 sum |
| independent verification | separate conic reconstruction/factorization and OpenSSL P-192 replay, plus retained exceptional-map controls |
| yield and independence | attempts, classifications, collisions, ranks, nullity, singleton/private columns and promotion ratios |
| total cost | strict builds, producer, checker, failed candidates, bytes, RSS and retained-path cost |
| reproducibility | immutable inputs/source/binary manifests, one frozen run, byte-identical deterministic replay |

## Immutable inputs and retained certificate

The quartic model is
`research/nist_cover_three_tests_20261116/evidence/p192-d7-kernel3-plane-quartic.json`
with SHA-256

```
38df7f8a2635de0d241fce94e3a9ba3060d04373cee48c8d4fd73e96229ea540
```

The accepted base/row input is
`research/p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json`
with SHA-256

```
2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500
```

It contains 9,978 affine quartic points, 9,977 canonical projected P-192
columns, 429 split vertical fibres, 428 transported rows and rank 428.  The
back map is
`research/nist_cover_three_tests_20261116/evidence/elliptic-backmap-v1/result.json`
with SHA-256

```
72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129
```

The retained typed maps are

```
F = phi o pi^* : E[r] -> J(C)(F_p)
B = pi_* o phi^vee : J(C)(F_p) -> E(F_p),
B F = [6].
```

Here

```
p = 6277101735386680763835789423207666416083908700390324961279
r = 6277101735386680763835789423176059013767194773182842284081.
```

The retained construction, transfer, accepted base and complete fixed-line
closure cost 2,139.284 one-CPU wall seconds.  Its certificate covers source
and destination infinity, old-shift, local-map, repeated-support, special
Riemann--Roch and triple-pole representations.  Those completed suites are
charged but not presented as new work.  The checker must replay the retained
local/infinity cases and four public `B F=[6]` companions.

## Frozen conic schedule

For raw candidate number `a = 0,...,8191`, select the five accepted point
indices

```
(a + o) mod 9978,  o in [0, 1997, 3991, 5987, 7981].
```

The order above is part of the protocol.  A raw candidate remains charged if
it is rejected.  Reject candidates with repeated indices or abscissae.  On
the monomial basis `(x^2,xy,y^2,x,y,1)`, require the five evaluation rows to
have rank five.  Normalize the unique conic coefficient vector by scaling its
first nonzero coefficient to one.  Reject duplicate normalized conics and
singular conics; singularity is the zero determinant of

```
[[2a,b,d],[b,2c,e],[d,e,2f]].
```

Choose the first scheduled anchor for which `Q_y` is nonzero and use lines
`y-y0=t(x-x0)` to parameterize the conic.  Reject if none exists.  Substitute
the resulting rational `(x(t),y(t))` in the homogeneous degree-four quartic
and clear the fourth power of the denominator.  Require an exact degree-eight
restriction.  Divide exactly by the conic-tangent parameter at the chosen
anchor and by the four chord parameters to the other anchors.  Require five
distinct simple known roots and an exact residual cubic.

Classify the cubic before admission:

- `split`: three distinct roots in `F_p`;
- `repeated`: nontrivial gcd with its derivative; or
- `nonsplit`: every other factorization pattern.

For a split cubic, require nonzero parameter denominators, reconstruct the
three residual points, verify eight distinct support points, multiply all
eight factors back to the restriction, and check every point on both conic
and quartic.  A residual point already in the accepted base, a repeated point
across admitted conics, or an image colliding up to sign is merged and
reported rather than silently charged twice.  Stop after 512 admitted split
conics.  Failure to reach 512 by raw candidate 8,192 invalidates the positive
gate; do not change offsets, cap, filters or target after observation.  Hash
the ordered candidate classification stream and admitted relation stream.

## Quartic and transported relations

For admitted conic `Q`, with complete intersection divisor `D_Q`, check

```
D_Q - 2 H_ref = div(Q / L_ref^2) = 0.
```

The actual Khuri--Makdisi check uses the degree-12 representative
`D_Q + H_aux`, where `H_aux` is the first accepted vertical fibre disjoint
from the eight support points, against `3 H_ref`.  Arbitrary residual field
coordinates enter the Riemann--Roch constraints directly.

Evaluate each residual point through the executable retained rational map.
Finite images must lie on named curve `prime192v1` and in its order-`r`
subgroup.  Merge an image with an old or new projected column up to elliptic
negation, recording the row sign.  The transported row is

```
B(D_Q) - 2 B(H_ref) = O.
```

Check it once in the producer and once with OpenSSL in the separate checker.
Compute exact sparse rank modulo `r` for the 512 conic rows and for the 428
retained rows plus all conic rows.  Replay every dependency against the full
rows.  Report row/column frequencies, singleton/private promoted columns,
rank gain, nullity and whether any dependency supplies a declared target
coefficient.

## Independent checker and controls

The checker consumes typed JSON only.  It independently implements the
five-by-six elimination, conic normalization/singularity test, rational
parameterization, complete candidate schedule, factor multiplication and
point incidence.  It uses the separate retained rational-map evaluator and
OpenSSL named-curve operations for old/new image, order and zero-sum checks.
It recomputes sparse ranks and every dependency witness.  It binds the
producer's actual KM result count; it is not described as a second KM
implementation.

Frozen controls are:

- a small-field nonsingular conic fixture with five anchors and a split
  three-point residual;
- duplicate-row and independent-private-column rank fixtures;
- one retained vertical relation and the local/infinity/public-composition
  map cases;
- rejection after changing a conic coefficient, known factor, residual root,
  quartic coordinate, projected image, row coefficient, attempt number or
  dependency coefficient; and
- confirmation that control rows never enter the measured matrix.

Producer and checker stop on the first mismatch or non-rejecting mutation.

## Cost ledger and stopping boundary

Record exact build and run commands, hashes, exit codes, wall/user/system
seconds, peak RSS and output bytes.  Producer stage clocks separate input,
all raw conic construction/classification, accepted KM checks, map/subgroup
work, sparse ranks/recovery and controls.  The checker separately prices all
reconstruction and OpenSSL replay.  All rejected candidates and duplicate
work are charged.

```
C_path = retained 2,139.284 s
       + strict producer/checker builds
       + 8,192-cap candidate work, including failures
       + accepted KM and transfer checks
       + rank/recovery and independent verification.
```

Nested clocks are not double-counted.  Recovery is `not reached`, never zero
cost, unless its gate opens.  Freeze one selected CPU, a 1 GiB virtual-memory
cap per process, 600-second build limits and 7,200-second producer/checker
limits.  The repository's preferred EKS runner and `isolab-eks` skill are not
available in this runtime; this run therefore uses the same strict local
one-CPU functional route as the retained controls and labels timing as a
single functional observation, not a matched benchmark.

The completed scope is only the frozen 8,192-candidate nonlinear family.  A
positive efficiency gate does not extrapolate to full relation-matrix
coverage; a negative result does not cover other conics, higher-degree
sections, factor bases or large-prime trees.

## Sources checked before the freeze

- Claus Diem, *On the discrete logarithm problem for plane curves*, JTNB 24
  (2012), Sections 3.1--3.3, <https://doi.org/10.5802/jtnb.815>.  It supplies
  the plane-section, factor-base expansion and staged-tree accounting; it does
  not claim that this bounded base is at the asymptotic scale.
- `research/p192_quartic_transfer_scale_20261128/{PROTOCOL.md,REPORT.md}` and
  `research/p192_quartic_fixed_base_20261129/{PROTOCOL.md,REPORT.md}` fix the
  accepted map, arithmetic and completed line universe.
- `research/p192_quartic_large_prime_20261129/{PROTOCOL.md,REPORT.md}` supplies
  the coefficient-aware PP control with 512 private edges.
- `research/p192_quartic_base_expansion_20261129/{PROTOCOL.md,REPORT.md}`
  supplies the 10,111-column/413-rank vertical-expansion comparator.
- `research/p192_bielliptic_line_sweep_20261128/REPORT.md` supplies the
  horizontal and antipodal residual controls, on a different quartic/map.

No research-KB MCP tool is exposed, `scripts/research-kb status` reports no
executable, and the local lead-atlas helper is absent.  These fallbacks do not
support a novelty claim.  All results remain `[pcc:unverified]`.
