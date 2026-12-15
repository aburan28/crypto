# H117 quadratic trace-fiber relative-holonomy OOS protocol

Protocol ID: `H117-QUADRATIC-TRACE-FIBER-RELATIVE-HOLONOMY-OOS-001`

Status: frozen before writing or executing the producer and verifier, and
before evaluating any candidate bit against a scalar label. This is a bounded
coordinate-selector experiment on explicit quadratic extension-field orbits.
It is not an ECDLP algorithm or a complexity result. [pcc:unverified]

## Question

Let `E/F_p` be a short Weierstrass curve, let `F` be quadratic Frobenius, and
let `Q` be a nonzero rational point in an odd-prime-order subgroup. Consider
the quadratic trace fiber

```text
X_Q = {P in E(F_(p^2)) : P + F(P) = Q}.
```

The rational section `R=[2^-1 mod r]Q` lies in `X_Q`. Translation by `R`
identifies the complete fiber with the anti-fixed subgroup

```text
K^- = ker(1+F),                 P = R+T,
h_Q(P) = F(P)-P = -2T.         (T in K^-)
```

Thus the complete relative-holonomy multiset is target-independent. The
bounded question is narrower: can a frozen, coefficient-major coordinate
section `s(Q)` choose target-dependent `T`, and can the quadratic character of
the base-field x-coordinate of `h_Q(s(Q))` predict scalar parity on the
untouched formal-scalar OOS curves?

## Sources checked and overlap boundary

The shared `scripts/research-kb` wrapper was attempted on 2026-12-11 and
reported `no executable found`; the owner-private research ledger contains the
H116 return-cohomology and lift-tree records but no exact H117 trace-fiber
selector record. Repository history and primary sources were then checked:

- Jones--Rouse, [*Galois theory of iterated
  endomorphisms*](https://arxiv.org/abs/0706.2384), for affine Kummer
  representations and Frobenius translations on division fibers;
- Gorla--Massierer, [*Point compression for the trace zero subgroup over a
  small degree extension field*](https://arxiv.org/abs/1403.0126), and their
  [trace-zero variety treatment](https://arxiv.org/abs/1405.1059), for the
  standard trace-zero subgroup and explicit extension-field representations;
- the repository's full binary trace-zero-variety studies, which concern
  index-calculus representations over odd-degree binary extensions rather
  than this prime-field quadratic trace-fiber selector;
- the H116 selected division-torsor experiment, whose polynomial-basis integer
  order always selected its rational half and whose complete cocycle multiset
  was target-independent; and
- the H116 return-cohomology OOS result, which establishes [pcc:unverified] that the canonical
  Kummer return class vanishes on rational odd-order subgroups and explicitly
  orders a non-rational relative holonomy as its next distinct lead.

Trace-zero subgroups, quadratic twists, the displayed translation identity,
and coordinate sections are not claimed as new mathematics. The scoped new
work is the frozen coefficient-major section, exact relative-holonomy bit,
same-population controls, complete operation ledger, independent replay and
formal obstruction/bridge on the untouched four-curve OOS population. The
search receipt is not a novelty or priority claim. [pcc:unverified]

## Locked population

Bind these tracked inputs exactly:

```text
29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99  COHORT_V2.json
bf89357661d122371585a008cede2c521063d238292ff5c6defd1f33d526134d  FORMAL_SCALAR_OOS_RESULT.json
```

Reuse the four completed, different-`j` formal-scalar OOS models in file
order, without replacement:

```text
p=211, E: y^2=x^3+2x+24,  r=197, trace  15
p=241, E: y^2=x^3+2x+4,   r=257, trace -15
p=431, E: y^2=x^3+x+225,  r=397, trace  35
p=587, E: y^2=x^3+x+342,  r=547, trace  41
```

For each curve, enumerate `E(F_p)` directly, choose the least affine point in
lexicographic `(x,y)` order as `G`, and require `#E(F_p)=r` and `ord(G)=r`.
Evaluate every coordinate input `Q=[d]G`, `1 <= d < r`, giving exactly

```text
196 + 256 + 396 + 546 = 1,394 targets.
```

The evaluator accepts only `(p,A,B,r,G,x(Q),y(Q))`. The construction loop may
retain `d` solely in the scorer; `d` may not enter extension-field setup,
selection, holonomy, character evaluation or operation counts.

## Exact extension field and anti-fixed subgroup

Choose the least integer `nu >= 2` with Legendre symbol `(nu/p)=-1` and use

```text
F_(p^2) = F_p[u]/(u^2-nu),       F(a+b*u)=a-b*u.
```

Represent coefficients by their least residues `0..p-1`. Independently
enumerate

```text
K^- = {O} union {(x,b*u) : x,b in F_p,
                  nu*b^2 = x^3+A*x+B}.
```

Require `F(T)=-T` for every enumerated point, closure under addition, no
duplicates, and

```text
|K^-| = p+1+trace(E) = #E_twist(F_p).
```

For every target set `R=[(r+1)/2]Q`. Translation must give a bijection from
`K^-` to `X_Q`: every `P=R+T` must be distinct and satisfy `P+F(P)=Q`, and
every fiber must contain exactly one rational point, namely `R`. The remaining
`|K^-|-1` points are the explicit non-rational-orbit control.

## Frozen coordinate section and candidate bit

For an affine extension point write

```text
x(P)=x0+x1*u,        y(P)=y0+y1*u.
```

Order the points of `X_Q` lexicographically by the **coefficient-major** tuple

```text
(x0,x1,y0,y1).
```

Select the unique least tuple as `s(Q)`. This differs deliberately from the
integer encoding `x0+p*x1`, which makes every rational x-coordinate precede
every non-rational one and caused the earlier division-torsor selector to
collapse. No ordering may be changed after the source freeze.

Compute

```text
h(Q) = F(s(Q))-s(Q).
```

Require `F(h)=-h` and `h=-2(s(Q)-R)`. If `h` is affine, its x-coordinate is in
`F_p`. Define the total candidate bit

```text
b(Q)=1  if h is affine, x(h) != 0, and Legendre(x(h))=-1,
b(Q)=0  if h=O, x(h)=0, or Legendre(x(h))=+1.
```

Score both frozen polarities `b(Q)` and `1-b(Q)` against `d mod 2`. Report
coverage, matches, binary excess, `(2M-N)^2/N`, exact-rule count, per-curve
contingency tables, rational/non-rational selector counts and selected-point
coordinate digests. The primary tie break is polarity zero before polarity
one. No other character, tuple order, feature, exception or decoder may be
introduced after the run.

## Frozen controls

1. **Complete-fiber control.** Sort the complete multiset of encoded
   holonomies `F(P)-P` for each target. Its digest and its `b` histogram must be
   identical for every target on a curve. This checks the theorem that only
   the non-geometric section can introduce target dependence.
2. **Rational-section control.** Force `s_0(Q)=R`. Its holonomy is `O`, its bit
   is constant zero, and both polarities must match exactly `697/1,394` scalar
   labels, with half correct on every curve.
3. **Coordinate-rescaling control.** Apply the isomorphism
   `(x,y)->(lambda^2*x,lambda^3*y)` with `lambda=2`, giving
   `A'=lambda^4*A`, `B'=lambda^6*B`. Rebuild the entire section in the
   transformed model and report selector/bit agreement plus both parity
   scores. Because `x(h)` is scaled by a square, any bit change comes from the
   representation-dependent selector, not the character itself. This control
   cannot repair a primary failure.
4. **Cyclic placebo.** Within each curve rotate the primary candidate-bit
   vector by the nonzero, label-blind offset specified by the seed manifest.
   Preserve its marginal and score both polarities separately.
5. **Planted scorer.** A fixture whose supplied bit is `d mod 2` must be exact;
   it is not counted as a candidate rule.

## Frozen statistics and seeds

Use the accompanying
[`H117_QUADRATIC_TRACE_FIBER_RELATIVE_HOLONOMY_SEEDS.json`](H117_QUADRATIC_TRACE_FIBER_RELATIVE_HOLONOMY_SEEDS.json).
Run 4,096 deterministic within-curve scalar-parity shuffles for the primary
candidate, reselecting between its two polarities in each replicate. Report
exceedances of the observed primary statistic and `(1+exceedances)/4097`.
Apply the same shuffled labels to the rescaled and placebo controls, but report
their calibrations separately; they do not expand the primary rule family.

The seed receipt must list every curve/replicate child seed and every placebo
offset. Two producer runs must reproduce it byte for byte, and the verifier
must derive it independently from the frozen master seed.

## Producer, verifier, costs and mutations

Use a zero-dependency native Rust producer with explicit `F_p`, `F_(p^2)` and
point types. A separately structured Rust verifier must parse only the
retained result/ledger, reconstruct every curve and coordinate input, rebuild
`K^-` by an independent loop order, use repeated addition for the target
sequence, and recompute every selection, holonomy, score and seed stream.

Two producer runs and two verifier runs must agree byte for byte where
applicable. The verifier must reject at least these frozen mutations:

1. replace one selected tuple by the next tuple in its sorted fiber;
2. flip one candidate bit while preserving its stored holonomy; and
3. change one complete-fiber digest while preserving its histogram.

Record exact base-field and quadratic-field additions, multiplications and
inversions; point additions/doublings; scalar bits; point enumerations;
candidate comparisons; Legendre evaluations; and verifier repeated-addition
steps. Partition curve/fiber setup, input generation, coordinate-only query,
statistics and independent verification. Diagnostic wall time is not a
scientific comparison.

## Formal obligations

In a new imported Lean module, establish [pcc:unverified] in an additive commutative group with an
additive endomorphism `sigma`:

1. if `sigma(R)=R` and `P+sigma(P)=2R`, then `T=P-R` satisfies
   `sigma(T)=-T`;
2. under the same hypotheses,
   `sigma(P)-P=-2T`;
3. translation by `R` is a bijection between the trace fiber
   `{P | P+sigma(P)=2R}` and the anti-fixed subgroup
   `{T | sigma(T)=-T}`; and
4. consequently the complete relative-holonomy multiset is independent of
   `R`, while no theorem is asserted for the coordinate-minimum section.

The module must introduce no axiom, `sorry`, `native_decide` or standalone
theorem gate and must pass the existing proof auditor. This theorem is an
obstruction on intrinsic full-fiber information and a bridge identifying the
only target-dependent component under test.

## Decision rule and claim boundary

- If a primary polarity is total and exact, freeze a fresh curve cohort and a
  scalar-recursion obligation without modifying this selector.
- If it is not exact, retain the calibrated result. A stable rescaled or
  placebo result is descriptive and cannot substitute for primary exactness.
- Any failed fiber, rational-section, planted, replay or mutation control
  invalidates the run; do not fit a replacement.

Even an exact bounded bit would still require a model-canonical construction,
independent OOS replication, recursive correctness and complete asymptotic
accounting. This protocol establishes no scalar decoder, ECDLP recovery,
generic applicability, subexponential runtime, speedup or `PCC-*` claim.
[pcc:unverified]
