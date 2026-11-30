# Target-conditioned elliptic-normal section locator protocol

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-SECTION-004`

Status: frozen before implementation output or target scoring. Every proposed
or eventual result is `[pcc:unverified]` unless a signed PCC standing says
otherwise.

## Question

For a short Weierstrass curve

```text
E/F_p : y^2 = x^3 + a*x + b
```

and the signed factor base whose abscissas are the `n`-th roots of unity, can
a target-conditioned section of `L(5*O)` locate every distinct-abscissa
four-point decomposition using quotient-ring divisibility rather than scanning
the factor base for every section?  Does the elliptic section family behave
differently from a matched random linear system, and what exact work remains
after the quotient test?

This is a bounded component experiment.  It does not preregister a complete
ECDLP, an asymptotic improvement, or a PCC claim. [pcc:unverified]

## Literature and internal closure boundary

The shared research-KB MCP tool was not loaded.  Its repository wrapper
returned `research-kb: no executable found`; the lead-atlas helper was also
absent.  The fallback review read these exact sources:

- Semaev, [Summation polynomials and the discrete logarithm problem on
  elliptic curves](https://eprint.iacr.org/2004/031), for the coordinate-input
  summation-polynomial baseline;
- Fisher, [Invariants for the elliptic normal
  quintic](https://www.dpmms.cam.ac.uk/~taf1000/papers/invenq.pdf), especially
  the degree-five secant hypersurface, and [the covering-map
  sequel](https://arxiv.org/abs/1303.2550), for the degree-five projective
  model and its Jacobian map;
- Diem, [Index calculus in class groups of plane curves of small
  degree](https://eprint.iacr.org/2005/119), for effective Riemann--Roch and
  plane-model computation;
- Skorobogatov--Vladut, [On the decoding of algebraic-geometric
  codes](https://doi.org/10.1109/18.57204), for syndrome-based error locators;
- `research/m61_p25_ic_20261129/REPORT.md`, which already derives the
  elliptic-normal-quintic coplanarity formulation and records that a supplied
  quartic can be checked in `O(log n)` but its coefficient search remained
  open;
- the merged Prime31 RR9 graph-chart result in PR #4780, which reduces an
  exhaustive Grassmann predicate from 70 to 30 products without a
  nonenumerative locator;
- `research/prime31_ic_20261115/rr9/plucker_span_local_20261119/RESULT.md`,
  which closes fixed linear compression on its registered exterior-four
  representation but not nonlinear indexing; and
- `research/notes/ecc2k130/RESEARCH_ECC2K130_RR_SOLVER_PANEL.md`, where the
  measured Riemann--Roch encoding ultimately follows exhaustive pair-search
  order on its binary-field panel.

The new scoped contribution is the exact, executable composition of the
target-conditioned `L(5O)` kernel, elliptic norm, quotient-ring root-of-unity
test, and rational witness recovery on the frozen prime-field panel, with the
controls below.  The search did not locate this exact experiment; that is not
a novelty or priority proof.

## Frozen fixtures

The curves were selected without target labels: for each field, scan
`a,b=1,...,p-1` lexicographically, reject zero discriminant, maximize first
the capped root-base coverages `(min(c5,4)+min(c10,6))`, then total
`c5+c10`, then choose the least `(a,b)`.  The frozen result is:

| p | a | b | valid x in `mu_5` | valid x in `mu_10` |
|---:|---:|---:|---:|---:|
| 31 | 5 | 10 | 5 | 9 |
| 61 | 6 | 29 | 5 | 10 |
| 101 | 8 | 15 | 5 | 10 |

Every curve must be nonsingular.  The producer and verifier must reconstruct
this selection from the declared rule rather than trust the table.

For every `(p,n)` with `n in {5,10}`, use all affine points whose nonzero
abscissa satisfies `x^n=1`.  Keep both signs when `y != 0`, one point when
`y=0`.  Candidate decompositions require four distinct abscissas.

## Coordinate-only targets

The seed contract is `SEEDS.json`.  Each cell has two target arms:

1. `fresh`: derive affine curve points until the target abscissa is not in
   `mu_n`;
2. `planted`: derive four factor-base points with distinct abscissas, add
   them, and reject infinity or a target abscissa in `mu_n`.

Only the final affine coordinates are passed to every locator.  The planted
indices are retained solely for the verifier and must not enter candidate
enumeration, tie breaking, or stopping.

## Candidate algorithm

Write a section of `L(5O)` as

```text
F(x,y) = A0 + A1*x + A2*x^2 + (B0 + B1*x)*y.
```

For target `R=(r,s)`, require `F(-R)=0`, so

```text
A0 = -(A1*r + A2*r^2 - B0*s - B1*r*s).
```

The four free coefficients form `P^3(F_p)`.  Enumerate it completely in the
fixed first-nonzero-coordinate chart order; the exact count is
`p^3+p^2+p+1`.

For every section compute its norm

```text
H_F(x) = A(x)^2 - (x^3+a*x+b)*B(x)^2.
```

The target constraint gives `H_F(r)=0`.  Divide by `x-r`, require a monic
degree-four quotient `q_F`, and test

```text
x^n == 1 mod q_F.
```

by binary powering in the four-dimensional quotient ring.  A passing `q_F`
must be square-free and have exactly four roots in `mu_n`.  At each root,
recover the unique sign from `F(x,y)=0`; reject zero denominators, curve
failures, repeated abscissas, base-membership failures, or a group sum other
than `R`.  Retain the canonical sorted witness and section coefficients.

## Controls

1. **Direct section scan.**  Enumerate the identical `P^3` sections and test
   their evaluation on every signed base point.  Its canonical four-zero
   witness set must equal the quotient locator byte for byte.
2. **Coordinate-isomorphism control.**  Apply a frozen invertible `GL_4(F_p)`
   change to the kernel basis, enumerate the changed projective coordinates,
   and require the same canonical witnesses.
3. **Random-linear-system controls.**  Use the same number of rows as signed
   base points.  The fresh arm has deterministic uniform nonzero rows.  The
   planted arm has four deterministic rows orthogonal to a hidden projective
   coefficient and all remaining rows conditioned not to vanish there.
   Enumerate all projective coefficients, report all directions with exactly
   four zero rows, and require recovery of the planted direction.  No random
   row may be interpreted as a curve witness.
4. **Generic 2+2 control.**  Enumerate signed base-point pairs, match pair sums
   to the target, enforce four distinct abscissas, and require the exact same
   canonical witness set as the candidate.

The producer records field additions, multiplications, inversions, polynomial
products/reductions, group additions, rows tested, sections tested, rejected
charts, quotient passes, recovered witnesses, memory payload, and output
hashes separately for every arm.  Wall time is diagnostic only.

## Replay, verifier, and mutations

- Two complete producer runs must be byte-identical.
- A separately structured verifier reconstructs curves, bases, targets,
  generic 2+2 witnesses, every retained section certificate, projective
  counts, random planted directions, and summary hashes.
- The verifier must reject mutations of one field, target coordinate,
  projective count, witness point, candidate hash, random planted-recovery
  flag, and final decision.
- Empty solution sets and failed targets are retained; no seed replacement is
  permitted.

## Frozen interpretation

- `QUOTIENT_SECTION_ADVANCE`: all correctness/replay gates pass, quotient and
  direct candidate witness sets agree in all 12 cells, and the quotient arm
  uses fewer counted field multiplications per section than direct scan in
  every `n=10` cell.
- `SECTION_ENUMERATION_STOP`: correctness passes but the quotient arm must
  still visit all `p^3+p^2+p+1` projective sections in every cell.
- `INVALID`: any correctness, replay, target-custody, or mutation gate fails.

Both non-invalid labels may occur together: a cheaper exact predicate can be
a measured component advance while complete projective enumeration remains
the unresolved locator wall.  The report must preserve both facts and must
not fit a replacement after reading the targets.

## Proof obligations

The mathematical report must prove candidate soundness and completeness for
the declared distinct-abscissa domain from: [pcc:unverified]

1. the `|5O|` hyperplane/divisor correspondence;
2. enumeration of every projective section through `-R`;
3. the norm identity and the quotient divisibility test; and
4. explicit root, sign, base, and group-sum recovery.

Lean must check the generic norm identity and the polynomial divisibility
root implication.  The Riemann--Roch completeness bridge remains a stated
paper proof unless a matching formal library is available; the report may not
describe the whole algorithm as Lean-proved without it. [pcc:unverified]
