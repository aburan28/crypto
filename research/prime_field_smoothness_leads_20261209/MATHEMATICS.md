# Candidate mathematics for exposing smoothness

These are candidate constructions, not established algorithms.  Their novelty
is `novelty-unverified`; the KB and repository review in `SOURCES.md` records
the closest prior mechanisms found.  Every construction must supply an exact
relation and a charged decomposition method before it is useful.

## 1. What a representation must provide

Let `G = <G>` be a prime-order subgroup of `E(F_p)`.  Following the section
criterion in `research/smoothness_fp_20261205/NOTE.md`, a useful smoothness
structure has a free relation module `M`, a homomorphism `pi: M -> G`, a smooth
set `D`, and a map `s: D -> M` with `pi(s(Q)) = Q`.  The cost of `s`, the
density of `D`, and the rank of `M` all matter.

Two obstructions constrain every construction below:

1. A homomorphism from prime cyclic `G` to a torsion-free group is zero.  A
   homomorphic "readout" therefore cannot supply a nontrivial free-coordinate
   section by itself.
2. A selector for `D` without a cheap `s` is only branch (C) of the section
   criterion.  It does not solve the decomposition it selects.

The invariant differential `dx/(2y)` is also translation invariant.  Pulling it
back by a point translation gives the same differential, so it cannot by itself
distinguish points or expose a scalar.  We therefore use tangent lines,
coefficient factorization and higher-order jets, not a bare differential label.

## 2. Dual-tangent coordinates and a concurrency selector

Let `E: y^2 = x^3 + a x + b` with `p > 3`.  At an affine nonsingular point
`P = (u,v)` with `v != 0`, define

```text
lambda(P) = (3u^2 + a)/(2v),
mu(P)     = v - lambda(P) u.
```

The tangent line is `T_P: y = lambda(P) x + mu(P)`.  Thus `(lambda,mu)` is a
coordinate on the dual tangent curve.  Points with `v = 0` are handled by a
projective tangent formula or excluded explicitly; their density is only
`O(1/p)` and they are never silently dropped from a correctness statement.

Three tangent lines are concurrent exactly when

```text
C(P,Q,R) = det [ lambda(P)  -1  mu(P)
                 lambda(Q)  -1  mu(Q)
                 lambda(R)  -1  mu(R) ] = 0.
```

This is a different algebraic condition from collinearity of `P,Q,R`.  It must
not be confused with `P+Q+R=O`.

For a fixed dual point `(xi,eta)`, the points whose tangent lines pass through
it satisfy `mu + lambda xi - eta = 0`.  Clearing the denominator gives the
explicit selector

```text
2v(v - eta) + (3u^2 + a)(xi - u) = 0.
```

Together with the curve equation, this defines a candidate smooth set of points
whose dual tangents belong to one pencil.  The research question is whether
this selector has useful density and makes a subsequent factor-base relation
system cheaper than the original Semaev system.  The selector alone is not a
relation.

### Exact experiment

Construct the selector and the original relation system on identical points.
Compare monomial support, Macaulay rank, solving degree, checked relation yield
and total field/group operations.  A random `(xi,eta)` null and a planted
concurrent-tangent triple are mandatory.  Positive closure requires both a
usable relation section and the common `C/R <= 0.90` cost gate.  If concurrency
is unrelated to the desired group relations or the combined system is no
smaller, close the protocol negatively.

## 3. Coefficient-space split-cubic representation

Write a nonvertical line as `L_(lambda,mu): y = lambda x + mu`.  Substitution
into `E` gives

```text
F_(lambda,mu)(X) = X^3 - lambda^2 X^2 + (a - 2 lambda mu) X
                   + (b - mu^2).
```

Its three roots `x_1,x_2,x_3` determine three curve points on the line, with
signs fixed by `y_i = lambda x_i + mu`, and their sum is `O`.

The representation changes the search from coordinates alone to line
coefficients plus a factorization pattern.  If `e_1,e_2,e_3` are the elementary
symmetric polynomials of the roots, then

```text
lambda^2 = e_1,
2 lambda mu = a - e_2,
mu^2 = b + e_3.
```

Here the monic cubic is `X^3-e_1X^2+e_2X-e_3`, so its constant term is
`-e_3 = b-mu^2`.  Hence an exact compatibility identity is

```text
(a - e_2)^2 = 4 e_1 (b + e_3).
```

For a sign control, roots `1,2,3` give
`F=X^3-6X^2+11X-6`, hence `e_1=6`, `e_2=11`, `e_3=6` and
`mu^2=b+6`, not `b-6`.  The execution protocol checks this identity before any
solver comparison.

A line is smooth over an x-coordinate factor base `X(V)` when
`F_(lambda,mu)` splits with all roots in `X(V)` and the induced point signs are
admissible.  A coefficient-indexed table can store such lines and return the
three point witnesses directly.

This is not automatically better than Semaev: the compatibility equation may
have the same solving cost, and enumerating lines can cost `p^2`.  The lead is
positive only if coefficient-space solving or a structured line family reduces
the complete charged relation cost.  A table that merely stores all relations
is the enumeration baseline, not a new oracle.

### Exact experiment

Compare three arms on identical bases: Semaev elimination, direct line
enumeration, and coefficient-space compatibility solving.  Check every cubic
root and point relation.  Measure split-line yield, independent relation rank,
setup/query/recovery costs and memory.  Include a planted split cubic and a
random-coefficient cubic null.  Close obstructed if the coefficient table or
compatibility solve exceeds the incumbent, even when the identity works.

## 4. Higher-order local jets

At `P = (u,v)` with `v != 0`, use the local parameter `t = x - u` and write

```text
y = v + c_1(P) t + c_2(P) t^2 + c_3(P) t^3 + O(t^4).
```

Substitution into the curve equation gives

```text
c_1 = (3u^2 + a)/(2v),
c_2 = (3u - c_1^2)/(2v),
c_3 = (1 - 2 c_1 c_2)/(2v).
```

Thus `J(P) = (c_1,c_2,c_3)` is a higher-order local representation.  The first
coordinate is the tangent slope; the later coordinates record local curvature
and the next jet.  Unlike the anomalous-curve tangent readout already in
`research/elliptic_surface_tangent_20261209/`, this construction uses no
multiplication by `p`, no anomalous subgroup and no deformation logarithm.

A candidate smooth stratum is defined by a low-degree relation
`H(c_1,c_2,c_3) = 0`.  To be useful, truncated addition must be computed on the
jets and must produce a relation system with lower exact cost.  A low-degree
`H` that merely selects random points is not enough.

### Exact experiment

Implement the group law in the truncated local ring through order three,
including exceptional points and changes of local chart.  Compare the jet
system with the affine chord system on identical present/absent relations.
Measure truncated-series operations, selector density, solving degree, root
recovery and exact curve checks.  Include a planted jet identity and a random
jet null.  Close negatively if the truncated system is equivalent at no lower
cost; close obstructed if chart changes or series arithmetic dominate.

## 5. What would constitute a mathematical advance

A representation advance requires at least one of:

- a new smooth set with measured density and an explicit cheap section;
- a relation system whose solving degree or charged cost is strictly below the
  matched Semaev system on growing inputs;
- a proof that a previously unpriced representation cost is negligible, with
  the accounting correction recorded separately from any algorithmic change.

A coordinate identity, a concurrency formula, a local Taylor expansion or a
valid relation is only the enabling mathematics.  None is presented as a
sub-square-root ECDLP method here.
