# Proof note: nonlinear Dickson orbit norm

This note proves the algebraic contraction and its coefficient-growth boundary.
`[pcc:unverified]`
It does not prove that the native transcript executed or that the construction
is a complete query algorithm. The corresponding Lean declarations are in
`lean/NonlinearOrbit.lean`.

## 1. One-coordinate parity norm

Write any polynomial uniquely by parity in `x`:

```text
f(x,y,z) = A(x^2,y,z) + x B(x^2,y,z).
```

Changing `x` to `-x` preserves `A` and negates the second summand. Therefore

```text
f(x,y,z) f(-x,y,z)
  = (A+xB)(A-xB)
  = A^2-x^2 B^2.
```

The result is a polynomial in `U=x^2`. Repeating the same decomposition in `y`
gives the complete four-child orbit norm

```text
N(f) = product_(epsilon,delta in {+1,-1}) f(epsilon*x,delta*y,z).
```

Lean declaration: `PPlusS5NonlinearOrbit.parityNormIdentity`; checked with Lean
4.34.1, using only `propext` according to `#print axioms`.

## 2. Laurent predecessor count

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

## 3. Ordinary/Dickson count

The sign action is already `x -> -x` in the ordinary S5 coordinate
`x=u+u^-1`. The target-specialized S5 tensor before Laurent lifting therefore
has dimensions `9 x 9 x 9`. The strongest paired construction and parity
circuit use

```text
M_paired_norm = 729^2 + (9*17*17)^2 = 7296642,
M_fused_norm  = (5*9*9)^2 + (4*9*9)^2
              + (9*9*17)^2 + (9*8*17)^2
              = 3663306.
```

The norm is first expressed in `U=x^2,V=y^2`. To retain the actual next-depth
Dickson coordinates `X=D_2(x)=x^2-2,Y=D_2(y)=y^2-2`, substitute
`U=X+2,V=Y+2`. Horner translation of one degree-16 line uses
`1+...+16=136` field products. There are `17*33=561` lines on each of two axes,
so both arms charge

```text
M_translate = 2*561*136 = 152592.
```

The totals are 7,449,234 paired and 3,815,898 fused products. Thus the fused
ordinary/Dickson circuit is strictly less than the paired total, the paired
total is less than twice the fused total, and the Laurent fused count is
strictly between 48 and 49 times the Dickson fused total. `[pcc:unverified]`

Lean declaration: `PPlusS5NonlinearOrbit.dicksonBasisCountBoundary`; it has no
axioms according to `#print axioms`.

## 4. Materialized-state obstruction

If the input ordinary widths are `(L_x,L_y,L_z)`, multiplying all four sign
children and descending the two even coordinates produces widths

```text
(2*L_x-1, 2*L_y-1, 4*L_z-3).
```

The scalar-state ratio therefore tends to `2*2*4=16`. For the degree-eight S5
input, the Dickson output has dimensions `17 x 17 x 33`, or 9,537 scalars:
13.082304527 times the 729-scalar input. Translation changes coefficients but
not dimensions, so it does not change the all-depth factor.

Lean declaration: `PPlusS5NonlinearOrbit.stateFactorSixteenFailsAdmission`;
it has no axioms according to `#print axioms`.

## 5. Missing selector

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
| Laurent predecessor count | `exactComponentCountBoundary` | closed natural-number theorem; no axioms |
| Dickson charged count | `dicksonBasisCountBoundary` | closed natural-number theorem; no axioms |
| factor-16 stop | `stateFactorSixteenFailsAdmission` | closed natural-number theorem; no axioms |
