# P-192 cubic bicontact relation protocol — 9 December 2026

## Question and boundary

Test whether a plane-cubic pencil with first-order contact at two
Frobenius-stable degree-two places produces more repeated degree-one/two
residual support than a matched cubic pencil through four degree-two places.
Both arms consume geometric degree eight of a degree-12 quartic/cubic
intersection and leave a residual divisor of degree four.

This is a prospective successor to the quadratic-contact conic experiment. It
does not extend the closed fixed-base line schedule, the five-rational-anchor
conic schedule or the quadratic-contact member count. No P-192 relation yield,
rank or cost is claimed by the algebra control. [pcc:unverified]

Scientific execution requires an independently produced, checked and
byte-replayed 225-fiber census with at least four distinct degree-two places.
If there are fewer than four, record both paired arms as inapplicable. Do not
reuse a place inside a quartet, substitute rational anchors or choose places
after seeing residuals.

## Frozen inputs and retained transfer

The eventual scientific source closure must bind the same public inputs as the
merged quadratic-contact runner:

- P-192 field
  `6277101735386680763835789423207666416083908700390324961279`;
- prime subgroup order
  `6277101735386680763835789423176059013767194773182842284081`;
- accepted quartic input SHA-256
  `2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500`;
- quartic model SHA-256
  `38df7f8a2635de0d241fce94e3a9ba3060d04373cee48c8d4fd73e96229ea540`;
- back-map SHA-256
  `72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129`;
- exact complete-fiber census payload hash from the admitted run.

The retained maps are

```text
F = phi o pi^* : E[r] -> J(C)(F_p),
B = pi_* o phi^vee : J(C)(F_p) -> E(F_p),
B F = [6].
```

Before accepting a new relation, the independent path must replay all 225
whole-fiber `B F=[6]` checks, the four public composition companions, all
9,978 retained map images and their local/infinity exceptional counts. Every
degree-two place is evaluated at both conjugates and checked in the P-192
subgroup.

## Common cubic space

Use the complete degree-at-most-three affine basis, corresponding to
`H^0(C,O_C(3))`:

```text
1, x, y, x^2, xy, y^2, x^3, x^2y, xy^2, y^3.
```

For `Z=(u(x),y-v(x))`, a cubic `N` contains the Frobenius orbit exactly when
`N(x,v(x))=0 mod u`; this gives two base-field rows. First-order contact adds

```text
F_y N_x - F_x N_y = 0 mod u,
```

which gives two more. Canonically row-reduce every constraint matrix. Only a
rank-eight `8 x 10` matrix is a pencil; rank drops are retained rejections.

## Bicontact arm

For census places in canonical order, raw ordinal `a` uses the cyclic pair

```text
i = a mod m,  local = floor(a/m),
(Z_i,Z_j) = (Z_i, Z_((i+1) mod m)).
```

Impose incidence and contact at both places. A proper member satisfies

```text
C . N = 2 Z_i + 2 Z_j + R_N,       deg(R_N)=4.
```

The exact transported relation is

```text
2 Tr(B(Z_i)) + 2 Tr(B(Z_j)) + Tr(B(R_N)) - 3 B(H_ref) = O.
```

The census identities `Tr(B(Z_k))=[2]Q_k` imply fixed contribution
`[4]Q_i+[4]Q_j`, but the checker must still evaluate both conjugates directly.

## Matched four-place arm

The same raw ordinal uses the cyclic quartet

```text
Z_i, Z_((i+1) mod m), Z_((i+2) mod m), Z_((i+3) mod m).
```

Reject a quartet unless all four keys are distinct. Impose simple incidence at
all four places, again giving eight base-field rows. A proper transverse member
satisfies

```text
C . N = Z_i + Z_j + Z_k + Z_l + R_N,       deg(R_N)=4,
```

with transported relation

```text
sum Tr(B(Z_s)) + Tr(B(R_N)) - 3 B(H_ref) = O.
```

This arm has the same cubic dimension, constraint count, fixed geometric
degree, residual degree, raw member count, factor filter and cost ledger as the
bicontact arm. It distinguishes reuse caused by doubled support from reuse
caused merely by fixing four nonrational places.

## Deterministic member schedule

Each arm has exactly 4,096 raw ordinals. Canonical row reduction fixes a
two-vector kernel basis. Local ordinal zero selects the projective infinity
member; later parameters are the big-endian SHA-256 reduction modulo `p` of:

```text
protocol domain || arm name || complete ordered place keys || local ordinal.
```

The protocol domain is `p192-quartic-cubic-bicontact-v1`. Count duplicate
parameters, rank drops, cubic singularities, nonproper intersections, wrong
contact multiplicities, elimination chart failures, nonunit `y` recovery,
nonsquarefree residuals and every factorization pattern. Do not stop early.

The first admitted member of a pencil is its reference. Retain both every full
row and the residual/reference difference row, which cancels the fixed places
only after both full relations pass quartic and P-192 checks.

## Admission and arithmetic checks

Admit only squarefree residual patterns

```text
1+1+1+1,  1+1+2,  2+2.
```

The random-squarefree calibration remains `5/12`; it is not a prediction for
these pencils. Patterns `1+3`, `4`, repeated factors and degree drops remain
charged classifications.

For every admitted member:

1. reconstruct all eight fixed geometric points and their multiplicities;
2. multiply the fixed and residual factors back to the complete degree-12
   intersection resultant;
3. check every rational point and both conjugates of every quadratic place on
   the quartic and cubic;
4. represent the complete degree-12 divisor in the actual Khuri--Makdisi
   Jacobian and check `D_N-3H_ref=0`;
5. evaluate the retained back map at every support, including local and
   infinity charts, and check subgroup membership;
6. verify the transported P-192 sum with a separate OpenSSL implementation;
7. recompute every sparse row, rank, dependency product and 2-core statistic.

The separate checker must not import the producer's polynomial, pair-field,
elliptic or sparse-elimination implementation. It may bind the producer's KM
zero outcome only after reconstructing the complete divisor and all other
arithmetic independently.

## Measurements and stopping rule

Report both arms separately and pooled:

- all 4,096 raw ordinals and rejection classes;
- admitted patterns, yield and failed work;
- distinct/private/repeated rational and degree-two residual places;
- projected-image collisions and exceptional map charts;
- full, reference-difference, combined and dependency ranks/nullities;
- hypergraph components, peel rounds and coefficient-aware 2-core;
- actual KM, conjugate-map, subgroup, OpenSSL relation and transfer checks;
- build, setup, constraints, elimination, factorization, KM, map, sparse
  elimination, checker and deterministic replay costs, bytes and peak RSS;
- retained predecessor costs, charged once and shown separately.

Record the bicontact arm as useful at this bounded scope only if it produces a
strictly larger independently replayed 2-core or more target-difference
dependencies than the four-place arm at no worse wall time per dependency.
Otherwise retain the bounded negative. Do not tune the place order, raw count,
factor patterns or utility rule from partial outcomes.

## Nonscientific algebra gate

`cubic_bicontact_control.cpp` reads no P-192 or census input. On the smooth
Fermat quartic `x^4+y^4+1=0` over `F_101`, with `F_101[t]/(t^2-2)`, it
deterministically enumerates degree-two places and requires:

- rank eight and kernel dimension two for both constraint systems;
- exact second-order contact at the four geometric bicontact points;
- transverse incidence at the eight geometric control points;
- fixed geometric degree eight and residual degree four in both arms;
- rejection after a coefficient mutation;
- `scientific_sources_read=0`.

This gate validates the linear/contact geometry only. It does not validate the
P-192 factorization yield, KM path, transfer, rank or cost. [pcc:unverified]

## Sources checked

- Claus Diem, *On the discrete logarithm problem for plane curves*, JTNB 24
  (2012), Sections 3.1--3.3, <https://doi.org/10.5802/jtnb.815>.
- `research/nist_cover_three_tests_20261116/actual_kernel.cpp`: established
  ten-monomial degree-12 cubic-section and KM construction.
- `research/p192_quartic_fiber_degree2_20261130/NEXT_LEADS.md`: frozen
  degree-two place ordering, contact constraints and paired-arm discipline.
- `research/p192_quartic_quadratic_contact_20261208/PROTOCOL.md`: predecessor
  transfer, replay, exceptional-case and accounting boundary.

The repository KB wrapper was tried with four mechanism/negative/application/
adjacent queries and reported no executable in this cloud image. No novelty
claim is inferred from that unavailable search. [pcc:unverified]
