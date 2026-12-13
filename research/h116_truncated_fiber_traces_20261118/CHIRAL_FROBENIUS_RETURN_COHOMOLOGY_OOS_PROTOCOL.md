# H116 rational-subgroup Frobenius return-cohomology OOS protocol

Protocol ID: `H116-CHIRAL-FROBENIUS-RETURN-COHOMOLOGY-OOS-007`

Status: frozen before writing the producer or verifier and before evaluating
the candidate or controls below. This is a mechanism-level out-of-sample test,
not a fitted scalar rule. [pcc:unverified]

## Question

For a rational point `Q` in an odd-prime-order subgroup and every frozen
two-power level `m=2^s`, can the basis-independent Frobenius return class on
the division torsor `[m]^-1(Q)` ever retain target information?

Choose a geometric lift `beta` with `[m]beta=Q`. If Frobenius acts on the
`m`-torsion by `M`, its return displacement is

```text
c_Q(beta) = Frob(beta) - beta in E[m].
```

Changing the lift by `T in E[m]` changes `c_Q` by `(M-I)T`. The canonical
observable is therefore the class

```text
delta_m(Q) = [c_Q(beta)] in E[m] / (M-I)E[m].
```

Equivalently, `delta_m(Q)=0` exactly when the affine Frobenius action on the
division fiber has a fixed point. Over a finite field this is exactly the
existence of a rational `R` with `[m]R=Q`.

## Sources checked and overlap boundary

The shared `scripts/research-kb` wrapper was attempted on 2026-12-11 but
reported `no executable found`; the owner-private research ledger also had no
H116, return-phase, division-cocycle or Kummer record. The fallback review
checked:

- Jones--Rouse, [*Galois theory of iterated
  endomorphisms*](https://arxiv.org/abs/0706.2384), especially Proposition 3.1
  and the discussion around the connecting class `delta_n`: the affine
  representation is `(sigma(beta)-beta, sigma|E[m])`, and a Frobenius fixed
  point is equivalent to the translation lying in `im(M-I)`;
- the committed [return-phase
  protocol](CHIRAL_FROBENIUS_RETURN_PHASE_PROTOCOL.md), which already closes
  an individual four-child return map and enumerates `AGL(2,Z/4)`;
- the committed [selected division-torsor
  protocol](DIVISION_TORSOR_FROBENIUS_PROTOCOL.md), [result](DIVISION_TORSOR_FROBENIUS_EXPERIMENT.md)
  and Lean endpoints, which show that one coordinate-minimum half selector
  chooses a rational half and that translating the complete cocycle multiset
  by a fixed point is target-independent; and
- the replay-qualified [class-23/27
  protocol](CHIRAL_FROBENIUS_FIXED_SUBGROUP_23_27_PROTOCOL.md) and
  [result](CHIRAL_FROBENIUS_FIXED_SUBGROUP_23_27_EXPERIMENT.md), whose marked
  sixteen-point torsors have no Frobenius fixed point and supply an adjacent
  nontrivial-return-class control.

The connecting homomorphism and its vanishing on divisible points are standard
Kummer theory. The scoped new work is the all-target, all-frozen-two-power
restriction to the untouched prime-order OOS models, the exhaustive
even-order discriminating control, the coordinate-only evaluator/cost ledger,
and the integrated Lean obstruction. This search receipt is not a novelty or
priority claim. [pcc:unverified]

## Frozen theorem and prediction

Let `H=<G>` have odd prime order `r`, let `Q in H`, and let `m=2^s`. Since
`gcd(m,r)=1`, choose `u` with `m*u = 1 mod r` and set `R=[u]Q`. Then

```text
[m]R = Q,
Frob(R) = R,
c_Q(beta) = Frob(beta-R) - (beta-R).
```

Thus `c_Q(beta)` is a coboundary and `delta_m(Q)=0`, independently of the
chosen lift, torsion basis, target scalar and level. The frozen prediction is
that every admitted odd-order cell has exactly one rational division point
and zero canonical return class. [pcc:unverified]

Lean must prove the result in an additive commutative group from an explicit
modular-inverse certificate:

1. `m*u = 1+k*r` and `[r]Q=0` imply `[m]([u]Q)=Q`;
2. an additive Frobenius endomorphism fixing `Q` also fixes `[u]Q`; and
3. for every other division point `beta`, its return cocycle is a coboundary
   relative to the fixed rational division point.

The formal result belongs in the existing `H116ReturnPhase.lean` module. It
must introduce no axiom, `sorry`, `native_decide` or standalone theorem gate.

## Locked out-of-sample candidate population

Bind the following tracked inputs exactly:

```text
29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99  COHORT_V2.json
bf89357661d122371585a008cede2c521063d238292ff5c6defd1f33d526134d  FORMAL_SCALAR_OOS_RESULT.json
```

Reuse the four completed different-`j` formal-scalar OOS models, in file
order, without replacement:

```text
p=211, E: y^2=x^3+2x+24,  r=197
p=241, E: y^2=x^3+2x+4,   r=257
p=431, E: y^2=x^3+x+225,  r=397
p=587, E: y^2=x^3+x+342,  r=547
```

The retained `p=107` selection failure stays excluded; it may not be replaced.
For each completed model, enumerate `E(F_p)` directly, choose the least affine
point in lexicographic `(x,y)` order as `G`, and require `#E(F_p)=r`. Since `r`
is prime, `G` generates the group.

Evaluate every coordinate input `Q=[d]G`, `1 <= d < r`, at the eight fixed
levels

```text
s = 1,2,3,4,5,6,7,8;  m = 2^s.
```

This gives exactly

```text
(196+256+396+546)*8 = 11,152
```

candidate cells. The evaluator accepts only `(p,A,B,r,G,x(Q),y(Q),s)`; the
construction loop may retain `d` solely to score the frozen parity controls,
and the evaluator must neither receive nor recover `d`.

## Coordinate-only evaluator and exact checks

For each curve and level, compute `u=m^-1 mod r` without target labels. For an
input coordinate point `Q`, return `zero` only after constructing `R=[u]Q` and
checking `[m]R=Q`. Independently enumerate every `S in E(F_p)` and require
that exactly one satisfies `[m]S=Q`. Require the constructed point to be that
unique point.

Before scoring, require:

1. the discriminant is nonzero and all enumerated points satisfy the curve;
2. direct enumeration gives exactly the frozen prime order;
3. the least point has order `r`;
4. double-and-add scalar multiplication agrees with repeated addition on all
   setup and sampled mutation paths;
5. `m*u mod r=1` by both extended Euclid and Fermat inversion;
6. all 11,152 constructed preimages pass and all independent preimage counts
   equal one; and
7. serializing and reparsing each coordinate input leaves the result
   unchanged.

Score both maps from the singleton output alphabet `{zero}` to scalar parity.
Report coverage, matches and exactness. No other decoder, feature, polarity or
tie break may be introduced after the run.

## Exhaustive even-order control

As a label-blind discriminating control, scan every nonsingular short
Weierstrass model over

```text
p in [5,7,11,13], A=0..p-1, B=0..p-1
```

in that order. For every rational point `Q` including infinity and every
`s in [1,2,3,4]`, enumerate the exact count

```text
N(E,Q,s) = #{R in E(F_p) : [2^s]R=Q}.
```

Classify the canonical return class as zero iff `N>0`. Report the complete
histogram by `(p,s,N)`, and require at least one `N=0` and one `N>0` cell. This
uses the same Frobenius-fixed-point criterion as the candidate while retaining
groups on which multiplication by `2^s` need not be invertible. It is not a
scalar-label control and may not be optimized against any label.

Also reproduce the finite `AGL(2,Z/4)` fixtures for classes 23 and 27 from the
frozen predecessor and require zero affine fixed points for both. These
fixtures check the same nonzero-class endpoint without being counted as extra
elliptic-curve cells.

## Producer, independent verifier and mutations

Use a native Rust producer with explicit base-field and point types. A
separately structured native Rust verifier must parse only the retained JSON,
rebuild every curve and coordinate input, use repeated addition rather than
the producer's double-and-add path for its division counts, and recompute the
complete result. Two producer runs and two verifier runs must be byte-identical
where applicable.

The verifier must reject at least these frozen mutations:

1. change one candidate inverse from `u` to `u+1 mod r`;
2. change one candidate rational-preimage count from one to zero; and
3. flip one even-order control's zero/nonzero class while preserving its
   stored point count.

Record exact field additions, multiplications, inversions, point additions,
scalar bits, base-point enumerations and verifier repeated-addition steps.
Diagnostic wall time is not a scientific comparison.

## Decision rule and next lead

- If every candidate cell is zero with a unique rational preimage, both
  decoder maps are nonexact, and the exhaustive control contains and verifies
  both zero and nonzero classes, retain
  `RATIONAL_SUBGROUP_RETURN_CLASS_TRIVIAL`. This closes the direct canonical
  return-cocycle family on rational odd-order subgroups at every two-power
  level, not merely the eight measured levels.
- Any nonzero candidate class is retained and advances unchanged to a
  separately frozen extension-field realization and scalar-label test.
- A failed even-order or mutation control invalidates the run; do not fit a
  replacement.

Under the first outcome, the next distinct lead must leave the killed
rational-divisibility quotient. Freeze a relative holonomy on a non-rational
Frobenius orbit (or a simultaneous extension-field orbit invariant) whose
class is not changed to zero by selecting `[2^-s]Q` inside the rational
prime-order subgroup.

## Cost and claim boundary

Charge point enumeration, curve validation and inverse construction as setup;
charge the coordinate-input scalar multiplication and equality check per
query; report independent exhaustive checks separately. Because the frozen
candidate has a singleton output and no exact decoder, it has no end-to-end
ECDLP runtime to compare. No `PCC-*` claim, scalar recovery, generic algorithm,
subexponential runtime or speed improvement is asserted by this protocol.
[pcc:unverified]
