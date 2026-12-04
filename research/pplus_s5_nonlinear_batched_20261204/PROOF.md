# Proof note: nonlinear Dickson orbit norm

This note proves the algebraic contraction and its coefficient-growth boundary.
`[pcc:unverified]`
It does not prove that the native transcript executed or that the construction
is a complete query algorithm. The corresponding Lean declarations are in
`lean/NonlinearOrbit.lean`.

## 1. One-coordinate parity norm

Write a Laurent polynomial uniquely by parity in `u`:

```text
f(u,v,w) = A(u^2,v,w) + u B(u^2,v,w).
```

Changing `u` to `-u` preserves `A` and negates the second summand. Therefore

```text
f(u,v,w) f(-u,v,w)
  = (A+uB)(A-uB)
  = A^2-u^2 B^2.
```

The result is a Laurent polynomial in `U=u^2`. Repeating the same decomposition
in `v` gives the complete four-child orbit norm

```text
N(f) = product_(epsilon,delta in {+1,-1}) f(epsilon*u,delta*v,w).
```

Lean declaration: `PPlusS5NonlinearOrbit.parityNormIdentity`; checked with Lean
4.34.1, using only `propext` according to `#print axioms`.

## 2. Exact dense product count

The actual target-specialized S5 Laurent tensor has dimensions `17 x 17 x 17`.
For dense schoolbook convolution, multiplying tensors of scalar sizes `m,n`
uses exactly `m*n` base-field products.

The paired baseline first multiplies the full tensor by its `u` flip, descends
the even coordinate, and then multiplies the resulting `17 x 33 x 33` tensor by
its `v` flip:

```text
M_paired = (17*17*17)^2 + (17*33*33)^2
         = 366868738.
```

The fused circuit splits 17 terms into 9 even and 8 odd terms in `u`, then the
33-term `v` dimension into 17 even and 16 odd terms:

```text
M_fused = (9*17*17)^2 + (8*17*17)^2
        + (17*17*33)^2 + (17*16*33)^2
        = 183633490.
```

Thus `M_fused < M_paired < 2*M_fused`; the exact ratio is approximately
`1.997831321`. This is a component operation-count comparison, not a wall-clock
or complete-query result. `[pcc:unverified]`

Lean declaration: `PPlusS5NonlinearOrbit.exactComponentCountBoundary`; it has
no axioms according to `#print axioms`.

## 3. Materialized-state obstruction

If the input Laurent widths are `(L_u,L_v,L_w)`, multiplying all four sign
children and descending the two even coordinates produces widths

```text
(2*L_u-1, 2*L_v-1, 4*L_w-3).
```

The scalar-state ratio therefore tends to `2*2*4=16`. At width 17 the result
has dimensions `33 x 33 x 65`, or 70,785 scalars. This is about 14.4077 times
one input tensor and 3.6019 times four input lanes. The single-step finite ratio
to four lanes is below four, but the all-depth fixed factor is not.

Lean declaration: `PPlusS5NonlinearOrbit.stateFactorSixteenFailsAdmission`;
it has no axioms according to `#print axioms`.

## 4. Missing selector

The materialized norm is zero exactly when at least one of the four child values
is zero. The product alone does not identify which child vanished. Recovering a
child requires retained cofactors, a gcd/subresultant tree, or another exact
selector; none is supplied by this construction. Consequently the tested
representation can certify a nonzero four-child miss but cannot complete the
zero/witness branch or admit `m=7`.

## Proof map

| Report statement | Lean declaration | Scope |
| --- | --- | --- |
| parity contraction | `parityNormIdentity` | integer identity; `propext` |
| exact count boundary | `exactComponentCountBoundary` | closed natural-number theorem; no axioms |
| factor-16 stop | `stateFactorSixteenFailsAdmission` | closed natural-number theorem; no axioms |
