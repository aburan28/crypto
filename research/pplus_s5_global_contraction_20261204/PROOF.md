# Proof: the complete S5 orbit has four linear channels

Standing: `[pcc:unverified]`.  This is a theorem for the frozen
branch-separable linear-orbit transfer class, not a lower bound for nonlinear
S5 identities or arbitrary arithmetic circuits.

## Setup

Over `F=GF(2^31-1)`, let

```text
f(u,v,w) = S5(a, u+u^-1, v+v^-1, w+w^-1, r).
```

At a two-selector cyclic split, choose nonidentity coset multipliers `alpha`
and `beta`.  The four complete child polynomials are

```text
f00=f(u,v,w),       f10=f(alpha*u,v,w),
f01=f(u,beta*v,w),  f11=f(alpha*u,beta*v,w).
```

A branch-separable linear-orbit transfer linearly encodes these four
polynomials, applies one recursive cyclic-resultant channel per retained
linear component, and retains enough information to select a child during
witness descent.  Its work ledger charges every componentwise recursive
channel.  A nonlinear identity that forms the combined resultant without
retaining this orbit is outside the class.

## Four-column minor

Suppose four nonzero Laurent coefficients of `f` occur at exponent triples

```text
(i0,j0,k00), (i1,j0,k10), (i0,j1,k01), (i1,j1,k11).
```

Call the coefficients `c00,c10,c01,c11`.  Restricting the coefficient vectors
of `(f00,f10,f01,f11)` to those columns gives a character matrix times
`diag(c00,c10,c01,c11)`.  Up to column ordering, its determinant is

```text
c00*c10*c01*c11
  * (alpha^i1-alpha^i0)^2
  * (beta^j1-beta^j0)^2.
```

The selected rectangles have `i1-i0=j1-j0=1`.  Consequently this determinant
is nonzero for every `alpha != 1` and `beta != 1` whenever the four
coefficients are nonzero.  The four whole child polynomials are then linearly
independent, so every injective linear encoding has at least four scalar
channels.

## All-depth coefficient certificate

For a selected Laurent exponent `e`, its coefficient is a polynomial
`c_e(a)` of degree at most eight after specializing the public target `r`.
The candidate and verifier independently check

```text
gcd(c_e(a), D_(2^k)(a)) = 1,  0 <= k <= 30,
```

using only `D_1=a` and

```text
D_(2n) = D_n^2 - 2 mod c_e.
```

Thus `c_e` is nonzero at every root of every checked dyadic Dickson
polynomial, without enumerating those roots.  This includes the complete
split Prime31 norm-one-torus range and one extra algebraic depth.

The exact target-specific rectangles are:

```text
g:
  (-8,-8,-8), (-7,-8,-7), (-8,-7,-7), (-7,-7,-8)

g17:
  (-8,-8,-1), (-7,-8,-5), (-8,-7,-5), (-7,-7,-5)
```

All eight coefficient/Dickson gcd degrees are zero at every checked depth.
The independent verifier reconstructs S5 by 729-point interpolation with
numeric Gaussian Sylvester determinants, rather than using the candidate's
formal determinant expansion.

## Consequence and boundary

Within the frozen class, a parent must retain four independent recursive
channels.  Hence its state and componentwise recursive work satisfy

```text
S_(k+1) >= 4 S_k,
W_(k+1) >= 4 W_k.
```

This rules out a fixed doubling factor below four for that class.  It does not
rule out a nonlinear batched-resultant identity that computes a zero/miss
invariant and child selector without preserving the four-polynomial orbit.
No such identity, witness recovery, or miss certificate is supplied here.

