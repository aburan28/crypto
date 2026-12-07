# Product-tree/resultant four-point oracle: representation stop

Status: scoped analytic result, `[pcc:unverified]`.

## Question

Let `V` be a prime-field elliptic-curve factor base of size `B`, let
`A = Sigma_2(V)` be its signed pair spectrum, and put `D = |A|`. At the
`p^(2/5)` index-calculus balance, `B = p^(1/5)`, generically
`D = Theta(B^2)`, and relation collection asks `T = Theta(B^2)` residual
queries

```text
R in A + A ?
```

Can a subproduct/remainder tree or a resultant representation preprocess in
`B^(2+o(1))` work and space and answer each query in `B^o(1)` time, including
refusals?

## Answer at this representation scope

No. The two standard algebraic representations land on opposite sides of the
same missing factor:

| representation | preprocessing/space | one query | all `T` queries |
|---|---:|---:|---:|
| materialized four-sum eliminant | `Theta(D^2) = Theta(B^4)` | polylog after an evaluation data structure | already over budget by `Theta(B^2)` |
| pair-spectrum product/interpolant only | `D^(1+o(1))` | `D^(1+o(1))` modular composition plus gcd/resultant | `D^(2+o(1)) = B^(4+o(1))` |

Thus this route gives `p^(4/5+o(1))` at the fixed `B=p^(1/5)` balance, not
`p^(2/5+o(1))`. It does not supply a different subexponential `L`-function:
the obstruction is a positive power of `p`, not a hidden logarithmic factor.

This is a stop for explicit product/remainder-tree and dense-eliminant
representations. It is **not** an unconditional lower bound for arbitrary
nonlinear circuits or static data structures.

## Algebraic contract

Choose one oriented pair-spectrum branch with distinct abscissas; vertical,
target-pole, and opposite-sign branches are handled separately. Equivalently,
split a spectrum containing both `A` and `-A` into a constant number of
`y`-labelled graphs. This changes constants, not exponents. Precompute

```text
P(Z) = product over A in Sigma_2(V) of (Z - x(A)),
H(x(A)) = y(A).
```

Both `P` and the interpolation polynomial `H` have `Theta(D)` coefficients
and can be built in `D^(1+o(1))` field operations with product/remainder
trees. For a residual `R=(x_R,y_R)`, the abscissa of `R-A` is the rational
function

```text
phi_R(Z) = ((y_R - H(Z))/(x_R-Z))^2 - x_R - Z.
```

After clearing `(x_R-Z)^(2D)`, the condition that some `A in Sigma_2(V)` also
has `R-A in Sigma_2(V)` is

```text
gcd(P(Z), P(phi_R(Z))) != 1,
```

equivalently the corresponding resultant is zero, plus the explicitly split
pole branch. Computing the second argument modulo `P` is a degree-`D` modular
composition problem. Brent--Kung gives the classical matrix-multiplication
bound; Kedlaya--Umans gives `D^(1+o(1)) log^(1+o(1)) p` bit complexity over
arbitrary finite fields. Near-linear in `D` is still `B^(2+o(1))` per
residual, whereas the target permits only `B^o(1)`.

The standard subproduct-tree variant is no better: it explicitly emits `D`
remainders or evaluations, so its own output interface takes `Omega(D)` field
words per query.

## Why preprocessing the query away exceeds the budget

Let `E = A+A`. A univariate target eliminant or vanishing polynomial for
four-sum membership has degree `|E|`, so its standard dense representation
has `|E|+1` coefficient slots even if some coefficients vanish. Under the
stated generic collision hypothesis, valid here only as a hypothesis,

```text
|E| = Theta(D^2) = Theta(B^4),
```

because `B^4=o(p)` and no extra additive structure is supplied. A fast
polynomial-evaluation data structure can make a *later* evaluation query
polylogarithmic, but its input polynomial already has degree `Theta(B^4)`.
Materializing or preprocessing those coefficients costs `Theta(B^4)` field
words, twice the allowed exponent.

Special curves or factor bases could make `|E|` smaller or make this
polynomial circuit-compressible. That would be a new structural mechanism and
must be proved for the production family; product trees alone do not create
it.

## Relation to prior experiments

The bound explains, rather than reruns, the merged sequence:

- Protocol 013 removed a projective line scan but enumerated
  `Theta(B^3)` triples.
- Protocol 014 used pair-conditioned Dickson/resultant gcds but built one
  degree-`Theta(n)` problem for each of `Theta(B^2)` pairs; it cost 54.399x
  its residual control.
- Protocol 015 compressed every secant to an exact degree-two Cremona code,
  yet still constructed all `Theta(B^2)` pair codes and performed the same
  target-complement join; it cost 1.205672x the direct pair control.
- The earlier amortized analysis already identified the same modular-
  composition branch. The present closure corrects one detail: the
  Kedlaya--Umans near-linear modular-composition result applies over arbitrary
  finite fields, including large prime fields. This strengthens the upper
  bound but leaves the `Omega(D)` explicit-output barrier and the exponent
  conclusion unchanged.

No new numerical experiment is warranted: the preregistered stop condition
(`quadratic times degree` or explicit pair materialization) holds before any
parameter choice.

## What is and is not rigorous

Rigorous within the stated representation model:

1. the pair-spectrum representation has degree/length `D`;
2. the explicit four-sum eliminant has degree/length `Theta(D^2)` under the
   collision hypothesis;
3. standard remainder-tree queries output `D` field words;
4. the best cited general modular-composition upper bound is near-linear in
   `D`, not polylogarithmic;
5. substituting `D=T=Theta(B^2)` yields `B^(4+o(1))` total work.

Open and not claimed:

- an unconditional `Omega(D)` lower bound for a scalar yes/no query after
  `O(D)` preprocessing;
- a lower bound against compressed arithmetic circuits, randomized sketches,
  or a production-specific low-separation-rank identity;
- collision-freeness or incompressibility for every allowed factor-base
  family.

General static 3SUM-indexing lower bounds do not close these openings: the
known unrestricted query lower bound is only logarithmic. A proof claiming
more here would overstate current data-structure theory.

## Sources checked

Repository and research-control records:

- `EXP-IC-RESIDUAL-QUINTIC-20261130` and merged Protocol 013 result.
- `EXP-IC-PAIR-PENCIL-DICKSON-20261130` and merged Protocol 014 result.
- `EXP-IC-CREMONA-PAIR-CODE-20261130` and merged Protocol 015 result.
- `research/fp_ic_p25_20261129/leads/d_engine/P2-amortized-precomputation.md`.

The shared `research-kb` MCP and repository wrapper were unavailable in this
runtime. Primary sources were read directly:

- [Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves*](https://eprint.iacr.org/2004/031.pdf).
- [Brent and Kung, *Fast Algorithms for Manipulating Formal Power Series*](https://www.eecs.harvard.edu/~htk/publication/1978-jacm-brent-kung.pdf).
- [Kedlaya and Umans, *Fast Polynomial Factorization and Modular Composition*](https://dspace.mit.edu/entities/publication/fd268b79-5301-4239-8ce3-4b964b6b72d6).
- [Chung and Larsen, *Stronger 3SUM-Indexing Lower Bounds*](https://cs.au.dk/~larsen/papers/3SumIndexing.pdf).
- [Dinur and Golovnev, *Improved Time-Space Tradeoffs for 3SUM-Indexing*](https://drops.dagstuhl.de/storage/00lipics/lipics-vol374-icalp2026/html/LIPIcs.ICALP.2026.78/LIPIcs.ICALP.2026.78.html).

## Next distinct lead

The surviving algebraic direction is not another product tree. It is the
structured multiplication-algebra rank-drop proposal recorded after Protocol
015: seek a small block-circulant matrix whose nullity detects factor-base
zeros without materializing pair incidences, and stop immediately if Schur
minors expand to degree `Theta(B)` or the matrix has `Theta(B^2)` explicit
support.
