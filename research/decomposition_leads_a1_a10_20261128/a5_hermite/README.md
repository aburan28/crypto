# A5 degree-six Hermite-jet determinant

Status: the repeated-affine-leaf determinant gap identified in
`../A5_REVIEW.md` is repaired for `m=5` on nonsingular short-Weierstrass
curves in characteristic `p>5`.  This is a producer-local algebraic
construction plus deterministic finite controls, not an A5 oracle or a
VFDOPI data structure.  Every conclusion is `[pcc:unverified]`.

## Exact confluent matrix

Let

```text
E: y^2 = f(x) = x^3 + a*x + b
```

over `F_p`, where `p>5` and `4*a^3+27*b^2 != 0`.  On the affine coordinate
ring use the tangent derivation

```text
D = 2*y*d/dx + (3*x^2+a)*d/dy.
```

It preserves the curve equation.  Its tangent vector at `(x,y)` is
`(2y,3x^2+a)`.  These two entries cannot vanish together on a nonsingular
affine point: a common zero would be a common zero of `y`, `f`, and `f'`.
In particular, at an affine two-torsion point `y=0`, `D(x)=0` but
`D(y)=f'(x)!=0`; no `x`-coordinate local-parameter assumption is used.
`[pcc:unverified]`

Use the basis

```text
(f_0,...,f_5) = (1, x, y, x^2, x*y, x^3)
```

of `L(6*O)`.  For an effective affine divisor

```text
A = sum_P e_P [P],                  sum_P e_P = 6,
```

define the six-by-six confluent evaluation matrix by rows

```text
H_A[(P,k),j] = (1/k!) * (D^k f_j)(P),   0 <= k < e_P.
```

The factorials and the diagonal coefficients relating iterated `D` to a
local derivative are invertible because `p>5` and `D` is nonvanishing.
Consequently, the rows at `P` vanish on a function exactly when it has local
vanishing order at least `e_P`. `[pcc:unverified]`

The kernel of `H_A` is nonzero exactly when a nonzero `g in L(6*O)` vanishes
along `A`.  The zero degree is already six, so its pole allowance and zero
divisor are exhausted:

```text
div(g) = A - 6[O].
```

Under `Pic^0(E) ~= E`, this divisor is principal exactly when

```text
sum_P [e_P]P = O.
```

Therefore

```text
det(H_A)=0  iff  sum_P [e_P]P=O.
```

For five factor-base leaves and an affine target `T`, take
`A=P_1+...+P_5+[-T]`.  Combining equal points before making the rows handles
all leaf collisions and the case `-T=P_i`; the determinant vanishes exactly
when `P_1+...+P_5=T`. `[pcc:unverified]`

The eleven degree-six multiplicity patterns are

```text
6
5+1
4+2
4+1+1
3+3
3+2+1
3+1+1+1
2+2+2
2+2+1+1
2+1+1+1+1
1+1+1+1+1+1.
```

They are all covered by the same matrix definition.  The point at infinity
is deliberately outside this affine artifact.  Standard prime-field factor
bases omit `O`; the exceptional target `T=O` needs the analogous degree-five
`L(5*O)` chart or a separately specified policy.  Characteristics `2,3,5`
also need Hasse-jet/curve-model variants and are not covered here.
`[pcc:unverified]`

## Deterministic checker

Run from the decomposition-lead directory:

```sh
python3 a5_hermite/check_hermite.py --random-cases-per-curve 2000
```

The standard-library checker:

1. implements the curve group law independently of the determinant;
2. computes `D^k` in `F_p[x,y]/(y^2-f(x))` as `A(x)+B(x)y`;
3. constructs the confluent matrix from combined multiplicities;
4. finds a positive divisor for every one of the eleven partitions;
5. maps every support point of each positive divisor to the distinguished
   `-T` occurrence, including target/leaf collisions;
6. applies a leaf mutation and a matrix-entry mutation to every positive
   fixture; and
7. checks 2,000 deterministic random `(five leaves,T)` cases on each of four
   nonsingular curves.

Frozen summary: [`results.json`](results.json).  The command produced stdout
SHA-256
`04af46b647e33d4aa92b69d7893279ebf90bacafa1cb6d88f6c25cb3cb7fe8e6`.
It passed 8,000 random equivalence checks (483 positive and 7,517 negative),
including 2,189 target/leaf collisions and 3,452 cases containing affine
two-torsion.  It also passed 35 constructed target-positive controls, 35
divisor mutations, 11 matrix mutations, and 68 nonzero-tangent checks.
These are finite producer checks, not independent PCC verification.
`[pcc:unverified]`

## Propagation to the exterior/VFDOPI reduction

For `m=5`, label the six row roles as the five leaves and `-T`.  A confluent
template consists of:

1. a set partition of the six roles describing point equality; and
2. within each block of size `e`, an assignment of the jet orders
   `0,...,e-1` to its labelled roles.

There are finitely many such templates (4,051 before removing determinant-
sign redundancies).  This is independent of `N`.  For each template,
precompute the two pair-role catalogues

```text
J_r(P_i) wedge J_s(P_j),
```

where `J_k(P)` is the order-`k` Hermite row.  If the two roles belong to the
same equality block, require `i=j`; otherwise retain the template's equality
or inequality metadata.  Each catalogue has at most `O(N^2)` records, and a
constant number of catalogues remains `O(N^2)`.  Orders through five and all
individual jet rows cost only `O(N)` additional work.  Thus the actual
Hermite multiplicity preprocessing preserves `s'=2`. `[pcc:unverified]`

At query time, `-T` fixes its role's point and jet order.  Enumerate one leaf
role in at most `N` ways and wedge its jet row with the target jet row to form
`u`.  The two pair records must then satisfy

```text
u wedge a wedge b = 0
```

plus the fixed equality/inequality pattern on their source indices.  Templates
where the enumerated leaf is forced equal to `-T` or to another role only
reduce this enumeration.  Iterating all 4,051 templates is a constant factor,
so a **pattern-aware** VFDOPI primitive with `M=Theta(N^2)` and query
`M^(q+o(1))` would retain

```text
s' = 2,
t  = 1 + 2q.
```

The full piecewise Theorem-20 criterion at `m=5` is therefore unchanged:
for positive `q`, `s'-t<1` and sub-rho requires

```text
1+2q < 3/2,  hence q < 1/4.
```

This propagation removes the repeated-affine-leaf determinant gap, but it
also changes the missing primitive: ordinary source-disjoint VFDOPI is not
enough.  The data structure must enforce any one of the finite Hermite source-
equality templates, return the exact leaf witnesses, and certify `none`.
No such `q<1/4` index is constructed or lower-bounded here.
`[pcc:unverified]`
