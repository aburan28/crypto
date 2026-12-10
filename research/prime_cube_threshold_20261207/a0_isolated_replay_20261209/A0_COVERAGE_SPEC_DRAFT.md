# Restricted A = 0 coverage: mathematical specification draft

This is a plain-English transcription for review of the theorem
`TensorBoundaryBounds.zmodCanonical_oneTwelfth_linear_decomposition_coverage`.
It is not an independently checked formal challenge. The transcription was
written from the theorem statement and the source definitions cited below;
its agreement with the saved export has not been checked by a statement
comparator. In particular, reading the same definitions on both sides does
not independently establish that those definitions capture an external
mathematical specification.

## Objects and hypotheses

For every choice of natural numbers `p`, `X`, and `n`, assume `p` is prime
and `n >= 1`. Let `K = ZMod p`. Assume that its characteristic is not 2
and, separately, that the element 2 is nonzero in `K`.

For every `B` in `K`, assume all of the following, retaining the assumptions
as separately stated even where some may be mathematically redundant:

- The Weierstrass model with coefficients `(0, 0, 0, 0, B)`, named
  `shortCharacterCurve 0 0 B`, has an `IsElliptic` instance.
- The discriminant `Delta` of the affine short model `shortW 0 B` is nonzero.
- `27 * B^2` is nonzero in `K`.
- `B` is nonzero in `K`.

For every finite set `T` of elements of `K`, write `t = |T|`. Assume:

- Each `a` in `T` has canonical natural representative `a.val` satisfying
  `0 < a.val <= X`.
- `12 * n < t`, and separately `2 <= t`.
- `324 <= |K|`.
- `(t - 1)^(n + 1) < p <= t^(n + 1)`, with subtraction in the natural
  numbers.
- `3 * X < p`.
- `3 * (2^(2 * (n + 1)) * (2 * (n + 1)))^2 < p`.

These are universal choices followed by hypotheses. Only after all choices
and hypotheses does the theorem assert existence of a set of good dilations.

## Definitions used in the conclusion

Let `E` be the affine short Weierstrass curve `y^2 = x^3 + B` over `K`, with
the point-at-infinity included in its point type. For a nonzero field element
`u`, let `E_u` be the short curve with coefficients `(u^4 * 0, u^6 * B)`.
Let `F_u` be the set of non-infinity points of `E_u` whose x-coordinate is in
`T`; let `f_u = |F_u|`.

For a point `R` of the whole curve `E`, say that `R` is covered at `u` when
there is an ordered tuple `(P_0, ..., P_n)` of points of `E` such that:

1. Every `P_i` is non-infinity and `u^2 * x(P_i)` belongs to `T`.
2. The sum of the tuple is `R` in the elliptic-curve point group.
3. For every `k = 1, ..., n`, the partial sum
   `S_k = P_0 + ... + P_(k-1)` is non-infinity, and its optional
   x-coordinate differs from the optional x-coordinate of `P_k`.

The optional x-coordinate is `none` at infinity and `some x` at a finite
point. The genericity condition in item 3 is the condition named `Generic`
in the source; in this use each `P_k` is finite. Let `N_u` be the number of
points `R` in the entire point type of `E` that are covered at `u`. A point is
counted once, regardless of how many qualifying tuples represent it; the
point at infinity is not excluded as a possible target.

Define the natural-number constants, for `m = n + 1`, by

```text
D_n = (2 * m) * 2^(2 * m - 2)
C_n = (product over i = 0, ..., m - 1 of (2 * i + 1)) * 8^m
      + 4 * D_n * 16^m.
```

The product is the source definition `ECDLP.L40.dfac m`; `D_n` and `C_n`
are respectively `zmodCanonicalDilationDegree n` and
`zmodCanonicalEnergyLinearConstant n`. Arithmetic in these definitions is
natural-number arithmetic. The inequalities below coerce the relevant
natural numbers to real numbers before division.

## Asserted conclusion

There exists a finite set `Good` of units of `K` such that

```text
|K^*| <= 12 * |Good|,
```

and, **for every** `u` in that same `Good`, all three inequalities hold:

```text
t <= 2 * f_u

((f_u^(n + 1) / 2)^2) / (12 * C_n * p) <= N_u

p / (48 * 4^(n + 1) * C_n) <= N_u.
```

The first inequality is in the natural numbers; the other two are in the
real numbers after coercion of the counts and constants.

The one-twelfth statement is therefore about the fraction of nonzero
dilations `u`. The lower bounds count covered points of the whole curve for
each good dilation; they do not assert that every point is covered, that a
given point is covered, or that the counted points lie in any designated
subgroup. The theorem states existence and cardinality properties; it does
not assert a procedure for finding `Good` or decompositions, a running time,
or an end-to-end discrete-logarithm bound.

## Source and interpretation notes

- The original binders, hypotheses, and three inequalities are in
  `research/tensor_boolean_breakthrough_20261031/lean/SemaevRelationSigns.lean`,
  theorem `zmodCanonical_oneTwelfth_linear_decomposition_coverage`; its
  constant definitions appear immediately earlier in the same file.
- `shortCharacterCurve` is defined in `TensorBoundaryBounds.lean`. The
  definitions `shortW`, `fb`, `xc`, and `xco` are in
  `upstream_fast_ecdlp/lean/ECDLP/L43_Curve.lean`. The source definition of
  `Dec` and its finite-point factor base are in `L46_Bridge.lean`; `Generic`
  and partial sums are in `L40_Generic.lean`; `dfac` is in `L40_Trivial.lean`.
- The source describes `shortW` as an affine Weierstrass model and uses its
  associated point type and group law. This draft interprets those library
  types in their ordinary mathematical sense; their implementation and the
  entire imported dependency graph were not independently audited here.
- The two models in the conclusion have distinct roles: `f_u` counts points
  on `E_u`, while `N_u` counts points on the original curve `E` using the
  condition `u^2 * x in T`. No identification of those sets is assumed by
  this specification.
