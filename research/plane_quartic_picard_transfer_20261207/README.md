# Plane-quartic Picard transfer assessment

This lane implements one explicit, bounded non-hyperelliptic genus-three
transfer family. It is not a search for every higher-genus representation of
an elliptic curve and is not a Jacobian index-calculus solver.

## Source and theorem boundary

The original genus-at-most-five statement is already audited in
[`hyperelliptic_cover_theorem_audit_20261128`](../hyperelliptic_cover_theorem_audit_20261128/README.md).
The exact primary source is Xavier Xarles, *Hyperelliptic curves covering an
elliptic curve twice*, arXiv:1303.4220v1, Corollary 3. It gives, over any field
of characteristic other than two or three, a hyperelliptic curve of genus at
most five with **two independent maps** to the elliptic curve, all over the
same field. It is not the genus-one identity interpretation. For one
higher-genus map, the elementary genus-two quadratic pullback described in
that audit is already enough when its squarefreeness condition holds.

The family here is different. For a smooth short-Weierstrass curve

```text
E: y^2 = x^3 + a*x + b,
```

it uses

```text
C: V^4 = X^3*Z + a*X*Z^3 + b*Z^4.
```

This is an elementary Kummer construction. Bardelli--Del Centina,
*Bielliptic curves of genus three: canonical models and moduli space*,
Indagationes Mathematicae 10(2) (1999), 183--190,
DOI `10.1016/S0019-3577(99)80015-9`, is background for genus-three
bielliptic canonical models. Mumford, *Prym Varieties I* (1974), is standard
background for norm/Prym operators. Neither reference is presented as the
source of this finite-field formula.

## Geometry contract

Use coordinates `[V:X:Z]` and

```text
F = V^4 - X^3*Z - a*X*Z^3 - b*Z^4.
```

The target discriminant condition `4*a^3 + 27*b^2 != 0` makes the affine
singularity equations equivalent to a repeated root of the target cubic. At
the unique point at infinity `P0=[0:1:0]`, `F_Z(P0)=-1`; hence a supported
source is smooth. A smooth plane quartic has genus three and is
non-hyperelliptic.

Away from infinity the map is

```text
[V:X:Z] |-> [X*Z : V^2 : Z^2].
```

That homogeneous tuple is `[0:0:0]` at `P0`; it is a rational formula, not a
globally basepoint-free tuple. The finite morphism extends with `P0 |-> O_E`.
In the chart `X=1`, write `w=V/X` and `z=Z/X`. The equation gives
`z=w^4+...`, while the target parameter `t=-x/y=-z/w^2` has valuation two.
This is the required infinity witness and shows ramification index two. The
function-field extension `y=V^2` is separable quadratic in the supported odd
characteristic.

## Evidence states

The lane-specific non-authoritative work plan is
[`PLAN.mock.json`](PLAN.mock.json). Until code and receipts are added, its
implementation requirements remain `in_progress`. A later assessment must
distinguish:

- proved existence of the mathematical family;
- explicit construction for one supported input;
- checked geometry and map identity;
- executed Picard arithmetic and composition identities;
- named-subgroup preservation;
- independent divisor-map replay; and
- solver or performance evidence.

No state implies the next one. Bounded constructor failure is never evidence
of nonexistence. The norm and anti-invariant maps are operators satisfying
`N^2=2N`, `A^2=2A`, `NA=0`, and `N+A=2`; they are not idempotent projectors
without justified division by two. [pcc:unverified]
