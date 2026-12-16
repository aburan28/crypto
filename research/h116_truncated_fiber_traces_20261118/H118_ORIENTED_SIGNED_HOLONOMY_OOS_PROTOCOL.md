# H118 oriented signed relative-holonomy OOS protocol

Protocol ID: `H118-ORIENTED-SIGNED-RELATIVE-HOLONOMY-OOS-001`

Status: frozen before implementation and before evaluating any oriented bit
against a scalar label, with pre-source validity erratum
`H118-ORIENTED-SIGNED-HOLONOMY-PROTOCOL-ERRATUM-001`. This is a bounded
coordinate-selector experiment over small prime fields. It is not a scalar
decoder, an ECDLP algorithm or a complexity result. [pcc:unverified]

## Distinct question

For `p = 3 mod 4`, choose the least quadratic nonresidue `nu` and write

```text
F_(p^2) = F_p[u]/(u^2-nu),       F(a+b*u)=a-b*u.
```

H117 showed that its coefficient-major trace-fiber section is negation
equivariant on every measured target, while the x-coordinate character of
the relative holonomy is negation invariant. Odd-order scalar pairs then force
exactly one correct prediction per pair.

H118 retains the same trace-fiber geometry but does not reuse that closed
character. For an anti-fixed affine holonomy

```text
h(Q)=F(s(Q))-s(Q)=(xh, ch*u),
```

define the oriented coefficient bit from `ch in F_p`. Negating `h` replaces
`ch` by `-ch`. Because `Legendre(-1)=-1` when `p=3 mod 4`, its quadratic
character reverses rather than staying fixed. The bounded question is whether
this frozen sign-retaining bit has any out-of-sample association with scalar
parity after a null that preserves the forced target-pair anti-symmetry.

## Sources and overlap boundary

The scoped review checked:

- Jones--Rouse, [*Galois theory of iterated
  endomorphisms*](https://arxiv.org/abs/0706.2384), for affine Kummer fibers;
- Gorla--Massierer, [point compression for trace-zero
  subgroups](https://arxiv.org/abs/1403.0126) and [trace-zero
  varieties](https://arxiv.org/abs/1405.1059), for extension-field
  representations;
- the repository's quadratic-twist guide and twist anti-fixed experiments;
- the H116 division-torsor and return-cohomology experiments; and
- H117's complete trace-fiber, x-character and exact negation obstruction.

Trace-zero subgroups, quadratic twists, coefficient representations and the
character identity are standard and are not claimed as new mathematics. The
new scoped work is the frozen oriented coefficient test, pair-preserving null,
alternate-basis polarity control, separate replay, mutation refusals and
formal conditional bridge. The search receipt is not a novelty or priority
claim. [pcc:unverified]

## Fresh locked panel

The panel was selected before implementing or evaluating the oriented bit.
The public criteria were: prime `p=3 mod 4`, nonsingular short Weierstrass
model, prime full group order, different `j` invariants, and modest exhaustive
cost. The first eligible fixed scan outputs are:

```text
slug       p    E: y^2=x^3+A*x+B    r    trace   |K^-|   j    G
h118-223   223  A=1, B=25            199   25      249     181  (0,5)
h118-263   263  A=1, B=17            241   23      287      91  (0,65)
h118-347   347  A=1, B=7             373  -25      323     228  (1,3)
h118-443   443  A=1, B=1             433   11      455     323  (0,1)
```

For each curve, independently enumerate `E(F_p)`, require `#E(F_p)=r`, require
the displayed lexicographically least affine point `G` to have order `r`, and
evaluate every coordinate target `Q=[d]G`, `1<=d<r`. The fixed total is

```text
198 + 240 + 372 + 432 = 1,242 targets.
```

Only `(p,A,B,r,G,x(Q),y(Q))` enters the evaluator. The scorer may retain `d`;
the selector, holonomy and candidate bit may not read it.

## Field, fiber and selector

Use the least integer `nu>=2` with `Legendre(nu)=-1`; the expected values are
`3,5,2,2` in panel order. Enumerate

```text
K^- = {O} union {(x,c*u): nu*c^2=x^3+A*x+B}.
```

Require `F(T)=-T`, closure, no duplicates and `|K^-|=p+1+trace(E)`. For each
target use the rational half `R=[(r+1)/2]Q` and the complete trace fiber
`X_Q={R+T:T in K^-}`. Require exactly one rational point and the identity
`F(P)-P=-2(P-R)` throughout.

Remove the unique rational point `R`, order the remaining affine points of
`X_Q` lexicographically by coefficient-major `(x0,x1,y0,y1)`, and select the
unique least tuple `s(Q)`. This is the H117 ordering restricted to the explicit
non-rational orbit. The restriction is necessary before source freeze because
a rational selection has zero holonomy and therefore cannot satisfy the
preregistered sign-complement law. Every frozen anti-fixed order is odd and
greater than one, so a selected non-rational point exists and its holonomy has
nonzero pure-`u` y coefficient. No tuple order may change after this freeze.

## Frozen oriented bit and controls

For `h(Q)=F(s(Q))-s(Q)` require either `h=O` or

```text
h=(xh, ch*u),     xh,ch in F_p.
```

Define the total primary bit

```text
signed(Q)=1  if h is affine, ch!=0 and Legendre(ch)=-1,
signed(Q)=0  if h=O, ch=0 or Legendre(ch)=+1.
```

Score both global polarities against `d mod 2`, tie breaking in favor of
polarity zero. Freeze these controls:

1. **Pair sign law.** For every `Q,-Q`, require `s(-Q)=-s(Q)` and
   `signed(-Q)=1-signed(Q)`. Any exception invalidates the run rather than
   being fit as an exceptional rule.
2. **Pair-preserving null.** For each curve and each target pair `{d,r-d}`,
   freeze one seed-derived swap bit. A null replicate independently decides
   whether to exchange the two oriented bits inside each pair. It preserves
   exactly one bit of each sign per pair and tests alignment with which member
   has even scalar parity. Run 4,096 replicates and reselect the two global
   polarities in each replicate.
3. **Closed x-character.** Recompute H117's total quadratic character of
   `x(h)`. It must be equal on `Q,-Q` and score exactly half on every curve.
4. **Complete fiber.** The sorted holonomy spectrum and both x/coefficient
   histograms must be target-independent within each curve.
5. **Rational section.** Force `s_0(Q)=R`; its holonomy is `O` and both global
   polarities are exactly half correct.
6. **Alternate-basis control.** Replace `u` by `v=lambda*u`, where `lambda` is
   the least quadratic nonresidue other than `nu` reduced modulo `p`, and
   serialize the same geometric selected point in the `v` basis. Since the
   coefficient changes by `lambda^-1`, its character changes by the known
   curvewise factor `Legendre(lambda)`. After applying this preregistered
   factor, every oriented bit must agree. This checks representation
   dependence without pretending the raw orientation is intrinsic.
7. **Cyclic-pair placebo.** Rotate the vector of pair orientations within each
   curve by the nonzero offset in the seed manifest; preserve the one-zero,
   one-one pair structure and score both polarities.
8. **Planted scorer.** The supplied scalar parity fixture must score
   1,242/1,242; it does not enter candidate selection.

No y-coordinate alternative, rational-selection exception, subgroup feature,
curve-dependent polarity or replacement decoder may be added after the run.

## Seeds, costs and replay

Use
[`H118_ORIENTED_SIGNED_HOLONOMY_SEEDS.json`](H118_ORIENTED_SIGNED_HOLONOMY_SEEDS.json).
Derive every per-curve/per-replicate child stream with domain separation and
retain the exact receipt. Two producer runs must be byte-identical.

Record setup, input, coordinate-query, statistics and verifier buckets with
base/quadratic additions, multiplications and inversions; point additions and
doublings; scalar bits; enumerated points; selector comparisons; Legendre
evaluations; pair swaps; seed derivations; and verifier repeated additions.

A separately structured Rust verifier must rebuild the curves and anti-fixed
groups in reverse loop order, reconstruct targets by repeated addition, and
recompute all bits, pair laws, spectra, seeds and scores. It must reject:

1. a selected tuple replaced by the next sorted fiber point;
2. one oriented coefficient bit flipped with holonomy unchanged; and
3. one complete-fiber coefficient histogram/digest changed.

## Formal obligations

Extend the imported H117 Lean module, or add an imported H118 module, with an
explicit conditional theorem:

- an anti-equivariant bit `b(-Q)=1-b(Q)` on an odd-order scalar orbit has equal
  value on the labels of `k` and `n-k` after the fixed parity correction; and
- if it is correct for one member, it is correct for the other.

The theorem must leave the concrete selector and finite-field character law
as hypotheses. It introduces no axiom, `sorry`, `native_decide` or standalone
gate and passes the existing exact auditor.

## Decision rule and claim boundary

- If one frozen global polarity is total and exact, preregister a second fresh
  panel and a recursive bit-extraction obligation before any algorithm claim.
- Otherwise retain the calibrated result and close only this exact oriented
  construction on the measured panel.
- Any pair-law, fiber, basis, rational, planted, replay or mutation failure
  invalidates the run; do not repair the formula after scoring.

Even a total exact bit here would be representation-dependent and would still
need canonicalization, independent replication, recursion and end-to-end cost.
Nothing in this protocol establishes a scalar decoder, ECDLP recovery,
generic applicability, subexponential runtime, speed improvement or `PCC-*`
claim. [pcc:unverified]
