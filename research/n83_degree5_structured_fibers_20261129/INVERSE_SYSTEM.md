# Explicit quadratic norm fiber

This note isolates the algebraic structure hidden by the independent-label
model. It is a formula and measured toy-field obligation, not a claimed n=83
solver. [pcc:unverified]

Let the quadratic factor of a degree-five support be

```text
g(u)=u^2+s*u+t
```

and write the lifted source ordinate modulo `g` as

```text
V(u)=A*u+B mod g.
```

For a root `theta`, its conjugate is `theta+s`. The two image points on
`E: y^2+x*y=x^3+1` have

```text
x1 = theta^3,
y1 = theta*V(theta)+1.
```

Set `d=t+s^2`. Direct reduction modulo `g` gives

```text
x1+x1^q = s*d,
y1+y1^q = A*s^2+B*s.
```

When `d != 0`, the binary-curve addition slope and the closed-point norm are

```text
C      = A*s+B,
lambda = C/d,
X_N    = lambda^2+lambda+s*d,
Y_N    = lambda*(s*t+X_N)+X_N+A*t+1.
```

Thus targeting a base-field norm point `N=(X_N,Y_N)` can be written without
an extension-field variable. Together with the two coefficient equations of

```text
g divides U=W0+u^2*k+k^2*u0,  k=k1*u+k0,
```

it is a constant-degree system in `(k0,k1,s,t)`. Fixing `s` leaves a
zero-dimensional system in three base-field variables. The exceptional
`d=0` locus uses the equal-x/doubling branch and must remain separate.

## n=9 checks

For transported scalar one, the exhaustive degree-five chart contained 43,948
type-2+3 candidates. The formula above agreed with the residue-field
Frobenius-orbit norm for all 43,594 generic `d != 0` cases; 354 `d=0` cases
were classified separately and no generic check failed. [pcc:unverified]

For each of the 127 projected target labels:

- the full fiber contains 285--416 chart points;
- it occupies 220--281 distinct quadratic-trace values `s`;
- it uses 285--416 distinct quadratic supports `(s,t)`;
- no support occurs more than twice.

Therefore a uniformly sampled `s` hits the observed target fiber with constant
probability at n=9. This makes a fixed-`s` resultant/root-finding solver a
well-posed next algebraic obligation. Dimension counting and toy occupancy do
not establish its general-n cost.

## Algorithmic boundary

Even a unit-cost exact solver for this system does not rescue the ordinary
two-label factor-base matrix design. For a base `F` of size `B`, a random RHS
lies in `F+F` with probability about `B^2/r`; collecting `B` rows after a
`B^2` pair-sum setup costs `r/B` RHS samples, and linear algebra costs at least
`B^2`. Balancing gives `B=r^(1/3)` and total `r^(2/3)`, still above rho.

The explicit inverse remains relevant only if it supports a different direct
algebraic attack or a non-generic way to avoid the `F+F`/matrix obligation.
That possibility is open; this experiment does not reject it.
