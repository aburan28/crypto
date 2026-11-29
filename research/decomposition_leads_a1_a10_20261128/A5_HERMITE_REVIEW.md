# Independent review of the A5 Hermite-jet repair

Date: 2026-11-29. All findings are `[pcc:unverified]`. This review does not
construct an oracle, prove a VFDOPI bound, or change A5's standing.

## Review verdict

The degree-six confluent determinant in `a5_hermite/` is mathematically sound
within its declared scope:

```text
short Weierstrass E/F_p, p>5;
nonsingular curve;
effective degree-six divisor supported on affine F_p-points;
five affine leaves and affine nonidentity target T.
```

It repairs the repeated-affine-leaf false positives identified in
`A5_REVIEW.md`, including affine two-torsion and `-T=P_i` collisions. The
producer output was reproduced byte-for-byte, and an independent local-series
checker exhaustively passed every degree-six affine multiset on an additional
curve over `F_7`. `[pcc:unverified]`

No incorrect algebraic claim was found inside that declared scope. The result
is nevertheless only a determinant representation. The pattern-aware
Hermite-VFDOPI index, its `q<1/4` query exponent, the point-at-infinity chart,
and small-characteristic variants remain open. `[pcc:unverified]`

## Files and reproduced controls

Stable producer files reviewed:

| file | SHA-256 |
|:--|:--|
| `a5_hermite/README.md` | `b076477d42975856eb9cdb414968849de01707ddbbab0aecb0523f8084d05edc` |
| `a5_hermite/check_hermite.py` | `1b4ffc72026ae3ed2977d49d2503758618238222bc7e6758d5f1f96346763bcc` |
| `a5_hermite/results.json` | `fb56dcfc64defa29f6a11fc97d317eb5f1a7cae9330ac246ded5e8081d1b69a8` |

Re-running

```text
python3 a5_hermite/check_hermite.py --random-cases-per-curve 2000
```

from the decomposition directory reproduced stdout SHA-256
`04af46b647e33d4aa92b69d7893279ebf90bacafa1cb6d88f6c25cb3cb7fe8e6`.
The frozen summary counts also matched: 11 partition fixtures, 35 mapped
positive target controls, 35 divisor mutations, 11 matrix mutations, and
8,000 random equivalence cases (483 positive, 7,517 negative), including
2,189 target collisions and 3,452 two-torsion cases. `[pcc:unverified]`

## Sound claims

### 1. Tangent derivation and local jets

For `F=y^2-(x^3+a*x+b)`,

```text
D = 2*y*d/dx + (3*x^2+a)*d/dy
```

satisfies `D(F)=0`, so it descends to the affine coordinate ring. Its value at
`P=(x,y)` is `(2y,3x^2+a)`. Simultaneous vanishing would give `y=0` and a
common root of the cubic and its derivative, contradicting nonsingularity.
At affine two-torsion, the first component vanishes but the second is nonzero.

If `t` is any uniformizer at an affine point, nonvanishing means
`D=u(t)d/dt` with `u(0)!=0`. For `k<=5<p`, the transformation from normalized
local derivatives to `(D^k/k!)|_P` is lower triangular with invertible diagonal
`u(0)^k`. Thus the first `e` producer rows vanish on a function exactly when
its local order is at least `e`. This is valid without assuming that `x-x(P)`
is a local parameter. `[pcc:unverified]`

### 2. The `L(6O)` basis

On a short-Weierstrass elliptic curve, `ord_O(x)=-2` and `ord_O(y)=-3`.
Therefore

```text
1, x, y, x^2, x*y, x^3
```

lie in `L(6O)`. Riemann--Roch gives dimension six, and `y^2` is eliminated by
the curve equation, so the listed functions form a basis. `[pcc:unverified]`

### 3. Determinant iff multiplicity-weighted group sum

For `A=sum e_P[P]` of affine degree six, singularity of the confluent matrix is
equivalent to a nonzero `g in L(6O)` with `ord_P(g)>=e_P` for every support
point. The six required zeros exhaust the pole allowance, hence

```text
div(g)=A-6[O].
```

Under `Pic^0(E) ~= E`, this divisor is principal exactly when
`sum [e_P]P=O`. Because the divisor and curve are defined over `F_p`, a
one-dimensional principal-function line descends to `F_p` (equivalently by
Frobenius/Hilbert 90), matching singularity of the matrix over `F_p`.

This proves both directions of

```text
det(H_A)=0  iff  sum [e_P]P=O
```

for the declared affine divisors, not just the positive direction tested by
constructed fixtures. `[pcc:unverified]`

### 4. Multiplicity and target-collision coverage

The eleven integer partitions of six are complete. Combining coincident
roles into one support point and taking jet orders `0,...,e-1` handles every
affine multiplicity, including all five leaves equal and equality of one or
more leaves with `-T`. Unlike ordinary repeated evaluation rows, these rows do
not make the determinant vanish automatically.

The 4,051 labelled templates are also counted correctly:

```text
sum over set partitions of six labelled roles of product_B |B|! = 4051.
```

The factorial assigns the distinct jet orders within each equality block.
This enumeration is constant in `N`; determinant signs from row permutations
are redundant but harmless. `[pcc:unverified]`

### 5. Producer implementation

The coordinate-ring implementation represents `A(x)+B(x)y`. Applying `D`
gives

```text
A_new = 2*f*B' + f'*B,
B_new = 2*A',
```

which is the correct reduction modulo `y^2=f(x)`. The determinant routine is
ordinary finite-field elimination. The group-law path does not call the
determinant or derivative implementation. The producer module, imported
without modification and extended only by a new curve input
`E: y^2=x^3-x` over `F_7`, passed all 924 degree-six affine multisets: 123
zero-sum and 801 nonzero-sum, with zero mismatches. `[pcc:unverified]`

## Independent finite control

An independent scratch checker did not use the producer's derivation rows.
For `E/F_7: y^2=x^3-x`, it constructed actual local power series through
order five:

- at `y(P)!=0`, it used `t=x-x(P)` and recursively solved
  `y(t)^2=f(x(P)+t)`;
- at each of the three affine two-torsion points, it used `t=y` and
  recursively solved `f(x(t))=t^2`, relying on `f'(x(P))!=0`;
- it evaluated the six basis functions as truncated series and used their
  coefficients as independent Hasse-jet rows; and
- it used a separately written elliptic group law for the expected sum.

All 924 degree-six affine multisets were exhausted, covering all eleven
multiplicity partitions. The result was:

```text
affine points = 7
two-torsion points = 3
zero-sum multisets = 123
nonzero-sum multisets = 801
determinant/group-sum mismatches = 0
```

This is an independent finite control of the algebraic equivalence, but it is
still producer-session evidence rather than independent PCC verification.
`[pcc:unverified]`

## Incorrect or overbroad claims

No incorrect claim was found in the stable `a5_hermite` files after applying
their explicit exclusions. The following stronger readings would be
incorrect and are **not** established:

1. The artifact does not cover a divisor containing `O`. In particular,
   `T=O` is not handled by the six affine rows; the proposed `L(5O)` special
   chart has not been implemented or checked.
2. It does not cover characteristic `2`, `3`, or `5`. Division by `k!` through
   order five and the short-Weierstrass model are part of the proof.
3. It does not construct a query data structure. Computing one determinant
   after a tuple is known is not a decomposition oracle.
4. Ordinary source-disjoint VFDOPI is insufficient. Equality blocks can force
   indices to coincide across `u` and either pair record, while their jet
   orders differ.
5. The finite checker does not prove an asymptotic exponent or a lower bound.

These are scope boundaries, not counterexamples to the affine `p>5`
determinant theorem. `[pcc:unverified]`

## Propagation to pattern-aware VFDOPI

For each fixed template, only constantly many jet orders and role-pair types
occur. A same-block pair has `O(N)` possible source records and a
different-block pair has `O(N^2)`; across 4,051 constant templates the
preprocessing remains `N^(2+o(1))`. At query time, the target fixes one point
and one jet order. Enumerating one of the five leaf roles costs at most `N`,
and the other four roles form two pair-jet records. Therefore, **if** a
pattern-aware index answers each constrained bilinear wedge query in
`M^(q+o(1))` for `M=Theta(N^2)`, then

```text
s'=2,
t=1+2q.
```

The full Theorem-20 branch check is correctly propagated. For positive `q`,
`s'-t<1`, so sub-rho requires `t<3/2`, equivalently `q<1/4`. At `q=0`, the
first-branch boundary gives relation exponent `2/5`. `[pcc:unverified]`

This exponent statement is conditional on a stronger primitive than the
original VFDOPI: it must enforce all cross-record equality and inequality
constraints, handle query-point equalities, return exact leaf witnesses, and
certify `none` while charging rejected candidates and output. Cataloguing the
templates does not supply this data structure or show that its query exponent
matches unconstrained VFDOPI. `[pcc:unverified]`

## Open obligations

- Construct or lower-bound pattern-aware Hermite-VFDOPI in an explicit
  algebraic-RAM or cell-probe model; the constructive target is `q<1/4`.
- Implement and check the `T=O` / point-at-infinity policy.
- Generalize with genuine Hasse jets and suitable curve models if small
  characteristics are in scope.
- Specify whether factor bases can contain `O`; the current affine factor base
  excludes it.
- Add an independent verifier/PCC path if the determinant artifact is used as
  evidence beyond this desk construction.
- Keep direct point-sum verification on every returned tuple.

A5 remains open, and the protocol's no-experiment-until-an-oracle rule remains
in force. `[pcc:unverified]`
