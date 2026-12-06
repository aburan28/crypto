# CM and cover/decomposition programme for ECDLP over prime fields

Focus (owner, 2026-12-05): complex multiplication and cover/decompositions of
E(F_p).  This file is the standing state: read it first, do one tranche, record
the outcome, and open a PR for anything substantial.  Timestamps come from
`date -u` or the commit, never from estimate.  Public synthetic benchmarks
only; no key recovery against deployed systems; no fabricated results.

## 1. CM endomorphisms are generic on E(F_p) (C1 - DONE)

**Lemma.** Let E/F_p be an elliptic curve and G the prime-order subgroup of [pcc:unverified]
E(F_p) (cyclic of order r). Every endomorphism phi in End(E) restricts to a
group endomorphism of G, hence acts as multiplication by an integer lambda mod
r. Any algorithm that uses only the group law on G and endomorphisms of E is
therefore a generic-group algorithm on G and cannot beat the Omega(sqrt(r))
generic lower bound.

*Proof.* G is cyclic of prime order r, so End(G) = Z/r, i.e. every group
endomorphism of G is multiplication by a scalar. An endomorphism of E maps G
to G (it is defined over F_p or at least maps F_p-points to F_p-points when
it is F_p-rational; a non-rational endomorphism maps G into E(F_{p^k}), which
does not give an operation on G). Hence phi|_G = lambda for some lambda mod r.
Qed.

**Numerical check** (`cm_generic.sage`): j = 0 curve y^2 = x^3 + 2 over
p = 10069 (p = 1 mod 3, n = 9871 prime), phi(x,y) = (zeta x, y) with zeta a
primitive cube root of 1. phi acts as the same scalar lambda = 9219 on five
random points, and lambda^2 + lambda + 1 = 0 mod n, as the j = 0 theory
predicts. The CM structure is invisible on E(F_p).

Consequence: CM (j = 0, j = 1728, or any ordinary curve whose Frobenius field
is quadratic) gives no non-generic DLP operation on E(F_p).  The only
non-generic handle remains the coordinate representation (the 2026 circuit
route), which is independent of CM.

## 2. Covers cannot beat the generic exponent (C2 - argument, numeric check closed by C5-C8)

**Lemma (cover cost).** Let C -> E be a cover of degree d defined over F_p with [pcc:unverified]
C of genus g >= 2. The Albanese map J_C -> E embeds the DLP of E(F_p) into
J_C(F_p), a group of size about p^g. An index-calculus attack in J_C(F_p)
with a factor base of size p^{g alpha} and m summands has density
p^{g alpha m}/p^g = 1 (so alpha m = 1) and relation cost
p^{g alpha (m-1)} = p^{g (1 - 1/m)} >= p^{1/2}, with equality only for
g = 1, m = 2 (E itself). For g >= 2 the exponent is at least 1/2 and grows
with g and m. Covers therefore cannot improve the exponent over E(F_p).

Numeric check pending: construct a small genus-2 cover, count J_C(F_p), and
confirm the density/exponent bookkeeping.

## 2b. C9 (DONE): CM automorphisms are scalars on prime-order Jacobian subgroups

**Lemma.** For an abelian variety A/F_p (in particular the Jacobian of a
genus-2 curve) and a prime-order cyclic subgroup G in A(F_p), every
endomorphism of A restricts to a group endomorphism of G, hence acts as a
scalar on G.  CM or automorphism structure therefore gives no non-generic DLP
operation on G.  This extends C1 from elliptic curves to Jacobians, which is
the setting of the current genus >= 2 programme [pcc:unverified].

**Numerical check** (`scripts/cm_cover_c9c.sage`): J of y^2 = x^5 + 1 over
F_1021 has #J = 999,680 = 2^8 * 5 * 11 * 71; the order-5 automorphism
phi(x,y) = (zeta_5 x, y) acts as the scalar lambda = 57 on the order-71
subgroup, with lambda^5 = 1 mod 71 [pcc:unverified].

## 2c. C10 (DONE): CM does not change the decomposition cost (measured)

CM versus generic curve at the same prime, same factor-base size, m = 2:
p = 1000003, B = 1001, prime-order curves y^2 = x^3 + 5 (j = 0, CM) with
n = 999007 and y^2 = x^3 - 3x + 1 (generic) with n = 999979.  Both bases have
~1000 points and the pair tables ~500k sums; 200 random targets each:

  CM:      coverage 200/200 = 1.000, density 1.004, build+probe 7.13 s
  generic: coverage 200/200 = 1.000, density 1.073, build+probe 7.39 s

The CM structure does not change the decomposition yield or cost
[pcc:unverified].  The automorphism-orbit compression of the pair table
(store one representative per zeta-orbit, probe three mates) is a constant
tradeoff: build /3, probe x3, which at the p31 frontier is net worse because
the descent dominates (measured decomposition 67 ms versus build 40 ms)
[pcc:unverified].

## 2d. C11 (DONE): the CM automorphism orbit gives a constant (sqrt 3) rho speedup [pcc:unverified]

Model measurement on the j = 0 automorphism (order 3) at n = 999007: a
hash-mixed rho walk on Z_n, with and without canonicalising each state to the
minimum of its orbit {y, lambda y, lambda^2 y}, 25 trials each:

  plain:  mean 1257.4 steps  (birthday estimate sqrt(pi n / 2) = 1253)
  orbit:  mean  675.4 steps
  speedup 1.862 (sqrt 3 = 1.732, the expected orbit factor) [pcc:unverified]

So CM gives a constant-factor rho speedup (about sqrt 3 for j = 0, sqrt 2 for [pcc:unverified]
the negation map on any curve), not an exponent change [pcc:unverified].  This
is the only positive CM lever found; it does not affect the 2^{o(b)} question.

## 2e. C12 (DONE): automorphism-orbit relation multiplication - a relation-solving speedup

**Correction (C20, see 2m).** The factor-of-2 half of these numbers (the negation
image) is a doubled-column artefact and adds no rank in the standard x-only
model; the order-3 orbit part remains, but j = 0 curves are out of scope by
owner instruction (2026-12-05) [pcc:unverified].

**Idea.** A relation R = A1 + ... + Am is preserved by every automorphism g of E:
g(R) = g(A1) + ... + g(Am), and if the factor base is g-stable the image is a
second valid row with coefficients scaled by the scalar lambda_g.  For m = 2 the
images of one decomposition give up to |Aut(E)| rows for the cost of one
decomposition [pcc:unverified].

**Measured** at p = 1000003, m = 2, |F| ~ 1000, 150 decompositions each:

  generic y^2 = x^3 - 3x + 1: negation image only (Aut = {+1,-1}), 300 rows,
      rank 300, rank per decomposition 2.0
  CM j = 0, y^2 = x^3 + 5 (p = 1 mod 3, full order-6 orbit), matched base 960,
      900 rows, rank 840, rank per decomposition 5.6

So the relation-collection cost per unit of rank drops 2x on any curve (the
negation map) and about 5.6x on a j = 0 CM curve over a prime with p = 1 mod 3
[pcc:unverified].  This is a constant-factor relation-solving speedup, not an
exponent change.  It requires an automorphism-stable factor base (unions of
scaled intervals); the pair-table build/probe tradeoff is separate and was
measured in C10.

## 2f. C13 (DONE): the automorphism-stable base is free

**Correction (C20, see 2m).** The rank-per-decomposition figures inherit the
same factor-of-2 artefact; the search-cost comparison itself is unaffected
[pcc:unverified].

Timed comparison at p = 1000003, search cost only (pair-table lookups), 150
decompositions each:

  generic interval base, negation rows: |F| = 1036, 0.08 ms per decomposition,
      rank per decomposition 2.0
  CM j = 0 orbit-stable base, order-6 rows: |F| = 960, 0.09 ms per
      decomposition, rank per decomposition 5.16

The decomposition search costs the same per decomposition, while the rank per
decomposition rises to 5.16 (2.58x over the generic negation baseline)
[pcc:unverified].  The C12 speedup is therefore free: same base size, same
pair-table size, and the membership predicate is three interval tests (the
orbit of scaled intervals) instead of one [pcc:unverified].

## 2g. C14 (DONE): the orbit-compressed pair table is memory-only

j = 0 base |F| = 960 at p = 1000003: the full pair table has 369,637 entries
and builds in 1.26 s; compressing one representative per automorphism orbit
gives 61,607 entries (6.0x less memory) but the naive build takes 9.64 s
because each pair pays six canonicalisation applications, and the search needs
six lookups per step (0.007 s versus ~0 s for 150 targets).  The same 63/150
targets are found by both, so coverage is unchanged [pcc:unverified].  Verdict:
memory-only; no time gain, and the six probes make it worse where the descent
dominates.  Closed.

## 2h. C15 (DONE): the negation image gives 2x at the p31 frontier (m = 3, density one)

**RETRACTED by C20 (see 2m).** In the standard x-only factor base the negation
image is exactly minus the original relation, so it adds no rank; the 2x here is
a doubled-column artefact [pcc:unverified].

p = 2^31-1, benchmark curve y^2 = x^3-3x+21, B = 1290, base 1264 points, pair
table 798,675 sums.  200 decompositions collected from 1,373 target trials
(density one); rows over the base columns:

  original rows only:           200 rows, rank 200, rank/dec 1.000
  with the negation image:      400 rows, rank 400, rank/dec 2.000

So the negation image doubles the rank per decomposition at the actual
benchmark, at no extra search cost (the interval base is negation-symmetric)
[pcc:unverified].  This is the order-2 automorphism case and applies to any
curve, including the incumbent; the order-6 CM orbit extends it to ~5x on j=0
curves (C12/C13).

## 2i. C16 (DONE): the order-6 CM orbit gives 6x at p = 2^31-1 (j = 0 subgroup)

**Correction (C20, see 2m).** The 6x includes the retracted factor of 2; the
genuine part is the order-3 orbit, and j = 0 is out of scope [pcc:unverified].

Curve y^2 = x^3 + 5 over p = 2^31-1 (j = 0, p = 1 mod 3), order
n = 13 * 165188041; work in the prime-order subgroup r = 165188041.  Base =
orbits of the projected interval points (|F| = 648, density |F|^3/r = 1.65).
60 decompositions from 240 target trials; 6 orbit rows per decomposition:
360 rows, rank 360, **rank per decomposition 6.0** [pcc:unverified].  A run
with 150 decompositions saturated at rank 642/648 (near-full column rank).
So at the benchmark prime a j = 0 CM curve gives six independent relation rows
per decomposition, i.e. 6x fewer decompositions per unit of rank, versus 2x
on the generic curve from the negation image (C15) [pcc:unverified].

## 2j. C17 (DONE): the rank-tail gain - full-rank cost with 1, 2 and 6 rows per decomposition

**Retracted (negation half) and overstated (CM); see 2m.** C17 also measured
GF(2) support rank rather than rank over Z/n [pcc:unverified].

p = 1000003, m = 2, collect decompositions until the row matrix reaches full
column rank (the rank tail included):

  generic y^2 = x^3 - 3x + 1, base 1036:
      1 row/dec:  3471 decompositions to full rank
      2 rows/dec (negation image): 1607 decompositions -> 2.16x fewer
  CM j = 0, y^2 = x^3 + 5, base 960:
      1 row/dec:  3055 decompositions to full rank
      6 rows/dec (order-6 orbit): 801 decompositions -> 3.81x fewer

The full-rank cost is dominated by the rank tail (3471 >> 1036), and the
extra rows cut the tail as well: 2.16x on the generic curve (the negation
image) and 3.81x on the j = 0 curve (the order-6 orbit) [pcc:unverified].
These are the numbers to use for the relation-stage budget, not the per-row
ratios of C12.

## 2k. C18 (DONE, negative): canonicalising the target set adds nothing to C17

Query: can a negation- or orbit-closed target set halve the DESCENT count on its
own, independently of the row multiplication of C17?  Measured at p = 1000003
with orbit-stable bases (generic |F| = 1036, |Aut| = 2; CM j = 0 |F| = 960,
|Aut| = 6), descent = successful/attempted pair-table lookup [pcc:unverified].

  generic, 1200 random targets:        1199 classes after canonicalisation
      (1.00x), 0.9 ms uncanonicalised vs 11.1 ms canonicalised.
  generic, 1200 Aut-closed targets:    600 classes (2.00x), but 0.9 ms vs 9.6 ms.
  CM j = 0, 3600 random targets:       3561 classes (1.01x), 2.4 ms vs 603.7 ms.
  CM j = 0, 3600 Aut-closed targets:   598 classes (6.02x), but 3.3 ms vs 580.3 ms.

Random targets almost never share an automorphism orbit (expected coincidences
N^2|Aut|/2n ~ 0.2 at this size), so canonicalisation saves nothing and costs
|Aut| point maps per target.  On an Aut-closed set it does cut descents by
exactly |Aut| (2.00x, 6.02x), but the canonicalisation overhead exceeds the
saved lookups; it only pays when a descent costs more than |Aut| orbit maps.
In relation collection that regime is already covered for free by C17, which
emits the |Aut| images of one descent without canonicalising anything
[pcc:unverified].  Verdict: closed; C17 is the whole gain.

## 2l. C19 (DONE): the orbit gain grows with m - 10.24x at m = 3 on the benchmark prime

**Correction (C20, see 2m).** The 10.24x includes the retracted factor of 2;
j = 0 is out of scope and the lead is closed [pcc:unverified].

At p = 2^31-1, j = 0 curve y^2 = x^3 + 5, p + 1 = 13 * 165188041, working in
the prime-order subgroup r = 165188041.  Orbit-stable base |F| = 654 (216
interval reps projected by [13], then the full order-6 orbit), predicted 3-sum
density |F|^3/r = 1.69.  2000 decompositions collected from 8,340 target
trials, then rows emitted and rank accumulated until full support rank (654
columns):

  1 row per decomposition:   1690 decompositions to full rank
  6 rows per decomposition:   165 decompositions to full rank
  gain 10.24x

Small-prime control at p = 1000003, m = 3, 6000 decompositions (same
decomposition list for both arms):

  generic y^2 = x^3 - 3x + 1, |F| = 1036:  3275 -> 1860 decompositions
      (negation image), 1.76x
  CM j = 0, y^2 = x^3 + 5, |F| = 966:      2933 -> 445 decompositions
      (order-6 orbit), 6.59x

So the orbit gain grows with m: 3.81x at m = 2 (C17), 6.59x at m = 3 on the
generic-prime control and 10.24x at the benchmark prime, because the rank tail
grows faster than the column count as m rises and the extra rows cut it
[pcc:unverified].  Metric note: "rank" is the rank of the 0/1 support matrix
over GF(2), the same proxy as C12-C17; the arithmetic here is pure-Python
affine coordinates, because Sage's point constructor costs about 0.1 s per
E((x, y)) at this prime [pcc:unverified].

## 2m. C20 (CORRECTION, generic curves): the negation image is rank-neutral in the x-only model

The standard factor-base model has one column per x value (the two points with
that x differ by sign, and the sign is a coefficient of +1 or -1).  In that
model the negation image of a relation is exactly minus the relation:

  R = A1 + A2 (+ A3)  =>  -R = (-A1) + (-A2) (+ -A3),
  and column(-A) = column(A), coefficient(-A) = -coefficient(A).

Checked directly on every run below ("negation row = -original row: True") [pcc:unverified].
Hence it adds no rank, over any field.

Measured at p = 1000003, generic y^2 = x^3 - 3x + 1, interval 1..1001 (518
x-columns), rank over Z/n with n = 999979, until full column rank:

  m = 2:  1 row per decomposition  1871 decompositions
          with the negation image 1871 decompositions  (no change)
  m = 3:  1 row per decomposition  2088 decompositions
          with the negation image 2088 decompositions  (no change)

Cost accounting that counts decomposition ATTEMPTS (the honest unit, since the
base size changes the density), same target stream, 40000-try cap:

  m = 2:  x-only base, 1 row                    5424 tries
          doubled base (1036 columns), 1 row   11410 tries
          doubled base, 2 rows (negation)       4466 tries
  m = 3:  x-only base, 1 row                    1597 tries
          doubled base, 1 row                   3906 tries
          doubled base, 2 rows (negation)       2545 tries

So the only way to make the negation image "add rank" is to materialise a base
with both signs as separate columns, which doubles the number of columns and
the rank needed; doing that recovers at most 1.21x at m = 2 and is 1.59x WORSE
than the standard x-only base at m = 3 [pcc:unverified].

**Retraction.** The 2x claim of C15 and the 2.16x claim of C17 are artefacts of
that doubled-column bookkeeping (and C17 additionally measured GF(2) support
rank, not rank over Z/n).  The correct statement is: the negation image is an
identity, not a speedup.  The CM figures of C12, C16 and C19 multiply in that
same factor of 2 and are correspondingly overstated by it; CM special curves
(j = 0, j = 1728) are out of scope from this entry on, so only this correction
is recorded here [pcc:unverified].

## 3. Decomposition leads (all closed in the p31 programme)

Semaev/lattice (reduction-independent pivot theorem), SAT oracle
(2^{1.06 b} per bit), algebraic and sparse bases (resultant degree 16 L^2),
hash pruning, treewidth contraction (2.17 b).  The open doors remain A1 (a
subquadratic m-sum over a prime-order group) and A2 (a contraction theorem
better than 2^{O(s/sqrt(log s))}).

## 4. Queue for the standing loop (one tranche per run)

- C3 (DONE): j = 1728 curve y^2 = x^3 + 199x over p = 10069, prime-order
  subgroup r = 997: phi(x,y) = (-x, i y) acts as the scalar lambda = 836 on
  two independent generators, lambda^2 + 1 = 0 mod r [pcc:unverified].  On the
  full composite-order group the scalar is only determined modulo each
  point's order (1833 vs 836), which is the same lemma.
- C4 (DONE): supersingular y^2 = x^3 + 10x + 48 over p = 10069 has #E = p+1 =
  10070 and cyclic group Z/10070, so every endomorphism restricts to a scalar
  on it [pcc:unverified]; the same barrier applies.
- C5 (DONE): genus-2 cover C: y^2 = x^6 + 3x^4 + 5x^2 + 7 over q = 1009 with the
  degree-2 map (x,y) -> (x^2,y) to E: y^2 = u^3 + 3u^2 + 5u + 7 (#E = 989):
  #J_C(F_q) = 950,429 vs q^2 = 1,018,081 (ratio 0.9335, within the Hasse-Weil
  bound), confirming the ~q^2 group growth behind the cover-cost exponent
  [pcc:unverified].
- C6 (DONE): the split Jacobian J_C ~ E_sigma x E'' over q = 1009 with
  #E_sigma = 989, #E'' = 961 (the Jacobian of the quotient quartic
  Y^2 = X f(X), i.e. the quotient by (x,y) -> (-x,-y)), and #J = 989 x 961 =
  950,429 exactly [pcc:unverified]. The small-x points of C project to
  small-x^2 points of E_sigma (x_E = x_C^2, verified <= 100), so the cover's
  factor base maps into E's small-x set and adds no decompositions beyond E's
  own with factor base [1,B^2]; the decomposition search happens in the ~q^2
  group, so the cover-cost exponent applies and the split gives no advantage
  [pcc:unverified].
- C7 (DONE): Mumford pair factor base (both x-coordinates in [1,B]) on the
  genus-2 curve y^2 = x^6+3x^4+5x^2+7 over q = 1009 (#J = 950,429): at
  B = 45 the base has 38 points / 741 pairs and m = 2 density 0.58, so
  density one needs B ~ sqrt(2) q^{1/2} and the search costs |F| ~ 741 ~ 0.73q,
  about 12x rho (2 q^{1/2} = 63.5) [pcc:unverified]. The E case at B = 32 has
  density 1.46 and cost B = 32 ~ q^{1/2}, matching rho. The Mumford factor base
  is the same m-sum in the ~q^2 group, as the cover-cost lemma predicts
  [pcc:unverified].
- C8 (DONE): x-only (Kummer) pair bookkeeping on the same genus-2 curve: at
  B = 45 only 19 x-values carry points, giving 190 x-only pairs and m = 2
  density 0.038; density one needs B ~ 90 and a search of ~3000 pairs ~ 3q,
  still worse than rho [pcc:unverified]. The Kummer quotient changes the
  constants, not the exponent; the m = 2 system has 4 variables of degree 2
  against 2 variables of degree 2 for E, and the same m-sum solution count
  [pcc:unverified].

Closed after this file: C1 (CM generic), C2 argument (cover exponent).

Queue status (2026-12-06): C1-C20 all closed. The CM/cover focus is
exhausted: CM endomorphisms are scalars on E(F_p) and on prime-order Jacobian
subgroups (C1, C3, C4, C9), and covers - split or not, Mumford or x-only - pay
the ~q^2 group price that caps them at the generic exponent (C2, C5-C8). C20
retracts the relation-stage negation claim: in the standard x-only factor base
the negation image is exactly minus the original relation, so C15 and C17 are
withdrawn and the multipliers of C12, C16 and C19 are overstated by that factor
of 2. The five p31 frontier leads derived on 2026-12-06 (LEADS.md section Q) are
also closed: Q1 -20% descent, Q2 no headroom, Q3 neutral, Q4 negative, Q5 no
action; the only stable frontier lever left is the prefilter membership flag,
which is already implemented. The standing loop is idle-safe: it re-checks this
queue and does not repeat closed items.

## 5. Record

Every tranche appends a dated section to `CM_COVER_LOG.md` (timestamp from
`date -u`, what was run, the exact numbers, verdict, next item) and, for a
substantial result, a research note under `research/` in the repository with a
PR (branch off the latest `main`, local pre-push checks first: `pcc lint-prose`,
`artifacts check`, `prepush_research_gate`; draft-first if the PR adds `.md`).
