# Elliptic-surface relation follow-up

This note extends the initial diagnostics in [PR #7288](https://github.com/isogeny-labs/crypto/pull/7288).
The scope is archived toy data and exact synthetic controls. There is no timing comparison.

## Rank and coverage from the archived rational surfaces

The inputs are the [two archived receipts](https://github.com/isogeny-labs/crypto/tree/main/research/smoothness_fp_20261205/records)
from [PR #6960](https://github.com/isogeny-labs/crypto/pull/6960), seeds
20261205 and 20261206. Their SHA-256 digests are, in order,
`cde1a602f4e3e0b2e3aa6acfceda7f5d5a1caf8bab8f5dc383c653f6f5a3990a` and
`3516f7e89ed7dde642ca1cf47d659eec4260a148ed5b48f043233746b243558c`.

Project each archived section divisor D to D − O − (m9 + 1)F, where F
is the fiber class and O is the zero section. Check orthogonality to
F and O, the recorded height, and sign symmetry. Reduce the projected
vectors modulo the prime fiber order and compute the row rank. Two
elimination implementations agreed.

| Seed | Field prime | Fiber order | Retained sign pairs | Rank at heights 4 / 6 / 8 |
| --- | ---: | ---: | ---: | --- |
| 20261205 | 1021 | 1063 | 14 | 0 / 3 / 7 |
| 20261205 | 2039 | 2113 | 9 | 0 / 1 / 6 |
| 20261205 | 4093 | 4021 | 3 | 1 / 1 / 3 |
| 20261205 | 8191 | 8167 | 2 | 0 / 0 / 2 |
| 20261206 | 1021 | 971 | 17 | 1 / 5 / 6 |
| 20261206 | 2039 | 2111 | 8 | 0 / 1 / 5 |
| 20261206 | 4093 | 4093 | 3 | 1 / 1 / 3 |
| 20261206 | 8191 | 8147 | 2 | 0 / 0 / 2 |

The archived subset does not contain coordinates for every collision difference
or marked target lifts. At height 8 the census enumerated 26,641 classes per
fiber, reaching 96.82% to 100% of each group. The section arm exceeded all
20 random-base arms at p = 8191 in both seeds, and fell below all 20 at
p = 4093 in the second seed. On the rank-seven fiber the counts of distinct
images at heights 2, 4, 6 and 8 are 235, 1011, 1063 and 1063. Height 6
enumerated 9,121 classes. A materialized lookup table needs at least one
entry per represented point. These are coverage and count comparisons.

## Marked cubic pencils

On E over F_43 with y² = x³ + 7 take P = (2,12) of order 31 and
Q = (34,40). Use O, P, Q and [2,3,4,6,12]P as eight base points. The
eight cubic evaluation rows have rank 8. In monomial order
(x³,x²y,x²z,xy²,xyz,xz²,y³,y²z,yz²,z³), a second cubic has coefficients
(1,20,2,13,14,28,0,0,1,36). The cubics meet transversely at all nine
base points. The ninth is R = (40,18) = −Q − [28]P. This gives the
equation k + log_P(R) + 28 = 0 in F_31, which leaves k free.

For many marked pencils, write the residual equations as x + b k = c.
An added family of constraints Cx = d determines k exactly when Cb is
nonzero, assuming consistency. In a 16-pencil linear-algebra control
over F_31, the full and auxiliary ranks were 16 and 16. A planted equality
of residuals with equal coefficients left both ranks unchanged.
A planted equality with unequal coefficients raised the full rank to 17.

Varying Q over all 30 nonidentity points with the other seven positions
fixed gave 20 transverse pencils, six repeated inputs and four repeated
residuals. Cubic interpolation and projective gradients matched direct
group-law predictions in all 30 cases. For eight distinct points D,
the degree-one line bundle O_E(3)(−D) has a one-dimensional section
space by Riemann–Roch. The remaining zero is the group-law residual.
A repeat of this zero at one of the eight points is the transversality
failure.

For the 20 transverse pencils, all 1,680 projective collinearity tests
agreed with the group-law triple sums. There were 32 target-bearing
triples across 18 targets. Each line component of a reducible member
contains a triple of base points by Bézout. Conversely, through a
collinear triple, the pencil member vanishing at any fourth point on the
line contains the line. Only triples involving exactly one of Q and R
have a nonzero target coefficient. Thus a fixed configuration has
at most 2×binomial(7,2) = 42 candidate scalars from this test. The
32 observations count triples, and several triples may belong to one member.

## Rational readout on a smooth fiber

Suppose f is a single rational function of pole-divisor degree d and agrees
with the integer representative of the scalar on a subset S of a subgroup
of order r in characteristic p with p not dividing r. Then
2d ≥ 2|S| − r − 1. The function f(X+P) − f(X) − 1 has pole degree
at most 2d, and every covered consecutive pair except the wrap is a zero.
The function cannot vanish identically, since iterating r times would
give 0 = r in the field. On the toy F_43 fiber, interpolation in L(dO)
from all 30 nonzero points had coefficient and augmented ranks 29 and
30 at d = 30, and 30 and 30 at d = 31. The monomials were x^a and
x^a y of pole order at most d. This degree bound does not price a
general algorithm.

## Open comparison

The archived rank-seven example isolates the cost of constructing a target
link. The marked-pencil examples supply a coordinate-only lift, with
residual equations whose target contribution can be checked by elimination.
For a candidate geometric relation, hold out the target, verify the new
row directly on the target fiber, and compare the complete cost with direct
point arithmetic. Charge construction, unresolved witnesses, elimination
and verification. The covered toy instances do not justify extrapolation.
