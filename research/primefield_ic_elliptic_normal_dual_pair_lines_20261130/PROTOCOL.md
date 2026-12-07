# Protocol 011: projective dual pair-line section locator

Frozen: 2026-11-30, before producer or verifier implementation and before any
target-dependent line, collision, witness, or cost result was computed. All
claims remain `[pcc:unverified]`.

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-DUAL-PAIR-LINES-011`

## Question

Protocol 004 located exact four-point decompositions by enumerating every
target-conditioned section in `P^3(F_p)`. Protocol 010 found no sparse native
character spectrum. This experiment instead dualizes the section incidence
problem.

On `E : y^2=x^3+a*x+b`, use the `L(5O)` section

```text
F(x,y) = a0 + a1*x + a2*x^2 - (b0 + b1*x)*y.
```

For target `T=(r,s)`, the equation `F(T)=0` eliminates `a0` as

```text
a0 = s*b0 + s*r*b1 - a1*r - a2*r^2.
```

Therefore a factor-base point `P=(x,y)` gives the homogeneous hyperplane

```text
H_P(theta) =
  (x-r)*a1 + (x^2-r^2)*a2 + (s-y)*b0 + (s*r-x*y)*b1 = 0,

theta = [a1:a2:b0:b1] in P^3(F_p).
```

Two independent point rows cut out a projective line with `p+1` section
parameters. The candidate algorithm canonicalizes equal pair-lines, unions
the point IDs that generated each line, enumerates its `p+1` projective
points, and hashes equal `theta`. Every collision with at least four incident
factor points is replayed by exact elliptic-curve addition. Equal hyperplane
rows are handled separately, so rank-one witness sets are not lost.

The registration note described an affine three-parameter chart. Before any
implementation or outcome, this protocol replaces it by the complete
projective space. Fixing `b1=1` would omit valid sections with `b1=0`; the
projective correction is mandatory and frozen here.

## Completeness boundary

For four distinct-abscissa points whose sum is `T`, the Protocol-004
Riemann--Roch bridge supplies a nonzero target-conditioned section vanishing
at all four points. If their four hyperplane rows have rank at least two, any
independent row pair defines a pair-line containing that section. The unioned
line mask and final exact incidence evaluation recover the four points. If
the rows have rank one, all four canonical rows coincide and the explicit
equal-row fallback replays their four-subsets. Rank above three for an exact
witness is a correctness failure.

This establishes finite locator completeness only when the bridge and the
enumerator checks pass. It does not make the search subquadratic: generating
all point pairs remains an explicit `Theta(B^2)` step.

## Closure and literature boundary

The repository knowledge wrapper was invoked for dual section incidence,
projective pair-line hashing, and elliptic-normal decomposition queries; no
executable is available in this workspace. Exact repository searches found:

- Protocol 004's exhaustive target-conditioned `L(5O)` section scan and its
  generic elliptic pair-sum control;
- the Prime31 Riemann--Roch graph chart, which reduces determinant-product
  constants but retains exhaustive pair search; and
- the geometric-decoder report's requirement for an explicit query map.

Fallback primary-source review covered Semaev, ePrint 2004/031, Diem, ePrint
2005/119, McGuire--Mueller, ePrint 2017/1262, and
Amadori--Pintore--Sala, ePrint 2017/609. These sources cover summation
polynomials, plane-curve index calculus, direct multiset/pair-sum methods, and
related decomposition systems. No exact experiment matching this
target-normalized projective hyperplane/pair-line hash was found. The search
gap is not a novelty, priority, or asymptotic-improvement claim; algebraically
the method remains a dual form of pair enumeration.

## Frozen panel

Retain all 22 Protocol-010 cells and the unchanged Protocol-004 target
derivation:

| panel | prime | curve `(a,b)` | `n` | target arms |
|---|---:|:---:|:---:|:---|
| legacy | 31 | `(5,10)` | 5, 10 | fresh, planted |
| legacy | 61 | `(6,29)` | 5, 10 | fresh, planted |
| legacy | 101 | `(8,15)` | 5, 10 | fresh, planted |
| OOS | 41 | `(1,1)` | 20, 40 | fresh, planted |
| OOS | 181 | `(1,1)` | 20 | fresh, planted |
| OOS | 241 | `(1,1)` | 20, 40 | fresh, planted |

All curves must be nonsingular. Factor-base points have nonzero abscissa
satisfying `x^n=1`; exact witnesses always use four distinct abscissas.
Planted targets must replay their source witness.

## Candidate algorithm

For each cell:

1. construct and projectively canonicalize every point hyperplane row;
2. for every distinct-abscissa point pair with independent rows, compute the
   canonical two-row RREF key of their shared projective line and OR their
   point-ID masks into that key;
3. enumerate each unique line's `p+1` canonical projective parameters and OR
   its mask into a parameter bucket;
4. for every bucket whose mask contains at least four distinct abscissas,
   evaluate every point row at that parameter and replay all distinct-
   abscissa four-subsets by exact group addition; and
5. replay four-subsets inside every equal-row group of size at least four.

The output witness set is a set: duplicate recovery through several sections
or lines is charged and reported but does not duplicate a relation.

## Frozen controls

### Generic elliptic pair-sum

The exact predecessor pair table is the witness ground truth. Report its
distinct-abscissa pair additions, table keys, complement probes, join trials,
witness count, and canonical hash. The candidate must match it exactly.

### Matched random projective hyperplanes

For every cell generate the same number of nonzero projective rows from the
master seed. Fresh controls use unique random rows. Planted controls first
derive a nonzero hidden projective parameter, generate four unique rows
vanishing on it, and condition every remaining row not to vanish there. Run
the same pair-line locator. Every planted control must recover the hidden
parameter with incidence at least four. Control rows never read curve
witnesses or scalar labels.

### Complete section-space count

Report `p^3+p^2+p+1`, the size of `P^3(F_p)`, as the exact work count of the
Protocol-004 complete section scan. This is a count comparison, not a timing
claim.

## Measurements

For every cell retain:

- distinct/equal rows, independent/dependent eligible pairs, unique lines,
  `line_count*(p+1)` line-point visits, unique parameter buckets, four-point
  collision buckets, and exact incidence evaluations;
- recovered witnesses, duplicate recoveries, rank-one fallback witnesses,
  witness count/hash, planted replay, and equality with pair-sum ground truth;
- random-control hidden-parameter recovery, collision parameters, and maximum
  incidence; and
- exact ratios of line-point visits to the complete `P^3` scan and to the
  generic distinct-abscissa pair count.

Run the producer twice and require byte-identical output. Timing is diagnostic
only and is not part of the decision.

## Independent verification and mutations

A separately structured verifier must reconstruct curves and targets, find
ground-truth witnesses by direct four-subset enumeration rather than a pair
table, rebuild every hyperplane and pair-line, regenerate both random-control
arms, and recompute all hashes, counts, ratios, and the frozen decision. It
must reject mutations to a target, point row, witness hash, unique-line count,
line-point visit count, random hidden parameter, planted-control recovery
flag, and decision.

## Lean obligations

Before target evaluation, Lean must kernel-check: eliminating `a0` gives the
displayed hyperplane; projective rescaling preserves vanishing; and every
`v+t*w` on a kernel line satisfies both defining hyperplanes when `v,w` do.
The RREF implementation, Riemann--Roch bridge, measured sets, and runtime stay
outside Lean as explicit obligations.

## Frozen decision rule

All custody, A/A, direct-witness equality, planted replay, random positive
control, and mutation checks are mandatory. Any failure gives
`INVALID_EXPERIMENT`.

`DUAL_PAIR_LINE_EXACT_COMPONENT` applies only if all 22 candidate witness sets
equal ground truth, all 11 planted elliptic witnesses and all 11 planted
random controls replay, every OOS cell has fewer line-point visits than
`|P^3(F_p)|`, and the median OOS visit ratio is at most `1/4`.

All other valid results give `DUAL_PAIR_LINE_NO_COMPONENT_ADVANCE`. Even
`EXACT_COMPONENT` is not an end-to-end advance if the charged locator is not
below the generic pair-sum control; that comparison is reported without
changing the label.

## Claim boundary

This protocol can certify a different exact finite decomposition component.
It cannot establish a generic-prime-field, subquadratic, subexponential, or
complete ECDLP algorithm: it still explicitly creates all factor-base pairs,
and relation collection, sparse linear algebra, descent, and scalar
verification remain outside scope.
