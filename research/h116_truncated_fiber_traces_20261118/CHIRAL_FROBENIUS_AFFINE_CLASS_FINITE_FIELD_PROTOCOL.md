# H116 trace-conditioned affine-class finite-field protocol

Protocol ID: `H116-CHIRAL-FROBENIUS-AFFINE-CLASS-FINITE-FIELD-004`

Filed after the replay-qualified rational-two-torsion compatibility census and
before executing a class scorer or reading its scalar-parity outcomes. The
unchanged cohort, target order and branch construction remain frozen.
[pcc:unverified]

## Question

On the marked source/dual curves already constructed for H116, does the exact
Frobenius affine class distinguish compatible classes that the complete
quotient-decorated point-cycle signature, Frobenius trace and determinant do
not distinguish, and does that distinction predict canonical scalar parity?

The first census survivor `17/22` is retained as a control. Because its two
linear determinants differ modulo four, it cannot vary within one base prime.
The first surviving pair with equal linear trace and determinant is frozen as
the candidate: classes `16/25`.

## Locked population

Reuse [`COHORT_V2.json`](COHORT_V2.json) byte for byte. For every nonidentity
target `[k]P`, `1 <= k < r`, reconstruct the eight ordered marked fibers used
by the parent-child lift-tree experiment:

1. branch features for multipliers `1,2,3,4` and chiralities `+,-`;
2. branch-index pairs `(0,2),(1,3),(4,6),(5,7)`;
3. for every smooth pair, the marked source followed by its marked two-isogeny
   dual.

This gives at most eight ordered fibers per target and exactly 1,520 target
labels over the five curves. Singular or repeated branch pairs abstain exactly
where the preceding frozen panels abstained.

## Exact candidate classifier

For each admitted marked model

```text
E: y^2=x^3+A*x^2+B*x,   T=(0,0),
```

recompute the lossless point-cycle and parent-incidence signature of
`[4]^-1(T)`. A fiber enters the candidate only if its signature is

```text
full=2x8|parents=q1[2x2];q1[2x2];q1[2x2];q1[2x2],
```

its curve trace is `2 mod 4`, and `p=1 mod 4`. Independently enumerate
`E(F_p)[4]` and require full rational `E[2]`. Define the feature

```text
0  if |E(F_p)[4]|=16  (class 16),
1  if |E(F_p)[4]|=8   (class 25),
-1 otherwise.
```

The finite group oracle must independently enumerate the compatible
`AGL(2,Z/4)` classes and prove by exhaustive lookup [pcc:unverified] that, under the signature,
trace and determinant gates, these fixed-subgroup sizes select only classes
`16` and `25`. No scalar label may enter this classifier.

## Frozen rules and statistics

For each of the eight ordered fibers, test its candidate bit and complement:
16 rules in fixed order. Score only nonabstaining targets and report coverage,
matches, binary excess, `(2M-C)^2/C`, total exact rules and covered exact
rules. Select by statistic, then coverage, then smaller feature index, then
smaller polarity.

The control uses the identical candidate coverage but erases the fixed-subgroup
size, leaving the shared signature as a constant bit. Test both constant
polarities independently for each ordered fiber. This measures whether the
new class distinction adds anything beyond membership in the frozen
collision.

Run 4,096 deterministic within-curve parity shuffles. In every replicate,
reselect across all candidate rules and, separately, all control rules. Use
the same shuffle for both arms. Report `(1+exceedances)/4097`; do not change a
threshold or stop rule after seeing the result.

## `17/22` determinant control

Also count every realization of the frozen canonical pair. The run must reject
unless every class-17 realization has `p=3 mod 4`, every class-22 realization
has `p=1 mod 4`, and neither class varies within a fixed base prime through
this pair. This control is reported but is not rescored as a parity candidate.

## Independent controls

The producer and a separately written verifier must both reject unless:

1. the cohort hash and target count match the frozen predecessors;
2. every marked model is nonsingular and has rational `T=(0,0)`;
3. direct point enumeration and the prior square-root table give the same
   point count and trace;
4. direct duplication gives exactly four rational `E[2]` points on every
   candidate fiber;
5. direct `[4]` annihilation and an independent gcd/division-polynomial count
   give the same `|E(F_p)[4]|`;
6. the point-cycle census and parent-incidence census reproduce the committed
   second-lift and lift-tree aggregate controls;
7. the complete compatible-class table reproduces the 18 classes, five
   collided signatures and excluded classes `3/6/9`;
8. classes `16/25` have the claimed shared signature, trace and determinant
   and fixed-subgroup sizes `16/8`;
9. a planted class-bit scorer is exact and the constant-signature control
   cannot distinguish the two finite-group fixtures;
10. two producers and one independent verifier are byte-identical, followed
    by a third producer and second verifier in a separate replay job.

## Formal obligations

Lean must prove the finite-module endpoints [pcc:unverified]

```text
|ker(I-I : (ZMod 4)^2 -> (ZMod 4)^2)| = 16,
|ker([[1,0],[2,1]]-I)| = 8,
```

and a conditional classifier theorem: within a supplied two-class table whose
signatures, traces and determinants agree and whose fixed-subgroup counts are
`16` and `8`, equality of the fixed count selects the class. This formal layer
does not claim the Rust curve enumerator implements elliptic Frobenius.

## Decision rule and evidence boundary

- If a candidate rule is total and exact, freeze it for an unchanged
  out-of-sample curve cohort and begin the typed scalar-recursion proof.
- If it is covered-exact but partial, preserve its coverage locus and test an
  independently frozen completion rule; do not call it a decoder.
- Otherwise retain the calibrated result and move to the next same-characteristic
  collision (`28/32`, then `23/27`) without reading labels during selection.

All field sizes here are small controls. A generic fixed-level torsion
classifier would have expected polynomial cost in `log p`, but this protocol
does not establish generic construction, scalar recovery, subexponential
runtime or a speedup. [pcc:unverified]
