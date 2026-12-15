# H122 cubic trace-torsor Frobenius-simplex OOS protocol

Protocol ID: `H122-CUBIC-TRACE-TORSOR-FROBENIUS-SIMPLEX-001`

Status: frozen before implementing `F_(p^3)`, enumerating a trace fiber,
evaluating a triangle determinant, or comparing a candidate bit with any
scalar label.  H122 is a bounded coordinate-section experiment on four public
toy curves.  It is not an index-calculus algorithm or a complexity result.
[pcc:unverified]

## Question and intrinsic boundary

For `E/F_p`, cubic Frobenius `F`, and a nonzero rational target `Q`, define

```text
X_Q = {P in E(F_(p^3)) : P + F(P) + F^2(P) = Q}.
```

With `R=[3^-1 mod r]Q`, translation `P=R+T` identifies `X_Q` with
`K=ker(1+F+F^2)`.  Thus the abstract torsor is a translated copy of a fixed
group; its coordinate-minimum section is the only target-dependent ingredient
under test.  No full-fiber determinant distribution is assumed invariant
under translation.

For an exact length-three orbit, set

```text
D(P) = det [[1,x(P),y(P)], [1,x(FP),y(FP)], [1,x(F^2P),y(F^2P)]].
```

Frobenius cyclically permutes the rows, hence fixes `D`; require its two
nonconstant field coefficients to be zero.  Because the three distinct affine
points sum to the nonidentity `Q`, they are not collinear and `D != 0`.
Negating the orbit negates `D`.  Every locked prime is `3 mod 4`, so the
quadratic character of `D` flips under negation.  The bounded question is:
does the frozen coordinate section turn this oriented character into exact or
calibrated scalar parity on the untouched structural panel?

## Locked population

Bind
[`H122_CUBIC_FROBENIUS_SIMPLEX_PANEL.json`](H122_CUBIC_FROBENIUS_SIMPLEX_PANEL.json).
It was produced by the committed structural selector at `d4cbb5e207`, which
had no cubic field, determinant, candidate bit, or scalar label:

```text
p=43, E:y^2=x^3+x+3,  r=47, trace=-3,  j=1
p=47, E:y^2=x^3+x+4,  r=59, trace=-11, j=40
p=59, E:y^2=x^3+x+13, r=67, trace=-7,  j=52
p=67, E:y^2=x^3+x+8,  r=79, trace=-11, j=19
```

On each curve enumerate `E(F_p)`, choose the least affine `(x,y)` as `G`,
and require `#E(F_p)=r` and `[r]G=O`.  Evaluate every `Q=[d]G`,
`1 <= d < r`: 248 targets in 124 negation pairs.  The evaluator accepts only
`(p,A,B,r,G,x(Q),y(Q))`; `d` exists only in the scorer sidecar.

## Exact cubic field and field controls

Choose the lexicographically least coefficient triple `(c2,c1,c0)` such that

```text
f(U)=U^3+c2 U^2+c1 U+c0
```

has no root in `F_p`; for a cubic this is exactly irreducibility.  Use the
polynomial basis `(1,U,U^2)` and least residues `0..p-1`.  The control field
uses the second such triple.  Implement addition, multiplication with explicit
reduction, exponentiation, inverse by `z^(p^3-2)`, and Frobenius by `z^p`.
Require `F^3(z)=z` on every coordinate encountered and cross-check both field
presentations' point and trace counts.  No result from one presentation may
repair the other.

Enumerate all `x in F_(p^3)` in coefficient-major order.  Since `p^3=3 mod 4`,
compute a square-root candidate of `x^3+A*x+B` by exponent
`(p^3+1)/4`, verify it by squaring, and include both signs (once for zero).
Require the resulting count to equal the locked `#E(F_(p^3))`.

## Frozen equivariant coordinate section

For a rational affine target, define its canonical sign by

```text
Q+ = min_lex(Q,-Q).
```

Enumerate all affine points of exact Frobenius-orbit length three whose group
trace is `Q+`.  Order them by

```text
(x0,x1,x2,y0,y1,y2).
```

Let `P+` be the least tuple.  Define `s(Q+)=P+` and `s(-Q+)=-P+`.
This makes `s(-Q)=-s(Q)` by construction, using target coordinates but no
scalar.  Require the complete trace fiber to have the locked kernel size,
exactly one rational member `[3^-1]Q`, and `kernel-1` length-three points.

Compute `D(Q)=D(s(Q))` and require

```text
D(Q) in F_p^*,  D(-Q)=-D(Q).
```

The total primary bit is

```text
b(Q)=0 if Legendre(D(Q))=+1,
b(Q)=1 if Legendre(D(Q))=-1.
```

Score both global polarities against `d mod 2`, tie-breaking in favor of
polarity zero.  Report target and pair matches, exactness, per-curve tables,
selected-point/determinant digests, and every failed invariant.  No alternate
character, tuple order, exception, curve, or decoder may be fitted.

## Frozen controls

1. **Rational section:** `R=[3^-1]Q` has a repeated one-point Frobenius orbit
   and zero determinant.  Its constant-zero bit must give 124/248 matches for
   each polarity.
2. **Seeded exact-orbit section:** on `Q+`, use the frozen seed stream to
   choose an index in the complete sorted length-three fiber, then negate for
   `-Q+`.  It has identical population and equivariance but no coordinate-
   minimum rule.
3. **Second cubic presentation:** rebuild the complete primary section under
   the second irreducible cubic.  This measures representation dependence;
   it cannot replace the primary.
4. **Square model change:** apply `(x,y)->(lambda^2 x,lambda^3 y)` with
   `lambda=4`, rebuild the entire section, and score it separately.  For a
   fixed orbit `D` scales by `lambda^5`, a square, so bit changes arise from
   the coordinate section rather than the character.
5. **Pair rotation:** within each curve rotate the primary pair-bit vector by
   the frozen nonzero offset.  Restore the negative-target complement and
   score both polarities.
6. **Planted scorer:** supplied bit `d mod 2` must score 248/248.  It never
   enters candidate evaluation.

## Statistics and seeds

Bind
[`H122_CUBIC_FROBENIUS_SIMPLEX_SEEDS.json`](H122_CUBIC_FROBENIUS_SIMPLEX_SEEDS.json).
For each of 4,096 replicates, independently flip the orientation of each of
the 124 target pairs, preserving `b(-Q)=1-b(Q)`, and reselect the better global
polarity.  The primary statistic is the better-polarity target match count.
Report exceedances and plus-one `p=(1+e)/4097`.  Apply the same null flip
schedule to each control, but keep its calibration separate.  No Holm family
claim is made because only the frozen primary can pass.

## Costs, producer, verifier, and mutations

Record base-field and cubic-field additions, multiplications, inversions,
exponent bits, Frobenius applications, point additions/doublings, enumerated
field elements and points, trace evaluations, tuple comparisons, Legendre
calls, hash/seed derivations, and label comparisons.  Partition field/curve
setup, complete map construction, cold coordinate-only query, statistics, and
independent verification.  Report cold single-target cost with all setup and
the amortized lookup cost separately.  The `Theta(p^3)` exhaustive setup is
not hidden or described as subexponential in `log p`.

Use a zero-dependency Rust producer and a separately structured Rust verifier.
The verifier parses retained result and ledger bytes only, enumerates field
elements in a different loop order, rebuilds targets by repeated addition,
and recomputes all selections, determinants, scores, seeds, and controls.  Two
producer executions and two verifier executions must agree.  The verifier
must reject at least:

1. replacing one selected point by the next exact-orbit point;
2. changing one determinant while preserving the selected point;
3. flipping one bit while preserving the determinant;
4. breaking one `Q,-Q` pairing; and
5. changing one null child seed.

Diagnostic wall time is retained but is not a speed comparison.

## Formal obligations

In Lean, with an additive commutative group and additive endomorphism `sigma`,
prove translation between the cubic trace fiber and trace-zero kernel under a
fixed rational third.  In a commutative ring, define the displayed affine
triangle determinant and prove invariance under cyclic row rotation and sign
change under simultaneous `y` negation.  No theorem is asserted for the
coordinate-minimum section.  The module must have no `sorry`, added axiom, or
`native_decide`, and must pass the existing proof auditor.

## Decision and claim boundary

- Exact 248/248 under one frozen polarity permits only a fresh larger-size,
  recursive-recovery preregistration using the identical rule.
- Otherwise retain the calibrated result and do not fit a replacement.
- Any field, count, trace, equivariance, rational, planted, replay, or mutation
  failure invalidates the run.

Even exact toy parity would not establish complete scalar recovery, generic
applicability, or subexponential runtime. [pcc:unverified]
