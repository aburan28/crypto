# Triangular inversion of the elliptic-normal norm map

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-TRIANGULAR-005`

Status: frozen before source implementation or target-bearing output. All
claims are `[pcc:unverified]`.

## Requested scope and evidence contract

| Requirement | Frozen evidence |
| --- | --- |
| Try a materially different locator | Invert the section norm coefficient map; do not enumerate `P^3(F_p)` |
| Measure it | Exact coefficient trials, quartics, field operations, witnesses, replay hashes |
| Include controls | Predecessor exhaustive sections, generic 2+2, and matched random monic quartics |
| Prove the algebraic step | Paper derivation plus executable coefficient-identity checks |
| Preserve limits | Charge quartic enumeration separately; make no complete/subexponential ECDLP claim |

## Prior work boundary

The research-KB MCP was not loaded and the repository wrapper returned
`research-kb: no executable found`. Fallback review used Protocol 004 and its
merged result, Semaev 2004/031, Fisher's elliptic-normal-quintic invariant and
covering-map papers, Diem 2005/119, and the prior M61/Prime31 Riemann--Roch
locator reports cited by Protocol 004. They cover summation polynomials,
elliptic-normal secants, effective Riemann--Roch computation, and exhaustive
section searches. This search did not locate the exact triangular inverse
below; that is not a novelty or priority proof.

## Frozen panel

Reuse without replacement the 12 Protocol-004 cells: curves
`(p,a,b)=(31,5,10),(61,6,29),(101,8,15)`, `n=5,10`, and the exact fresh and
planted target derivation from its seed contract. The factor base contains all
signed curve points whose abscissa is in `mu_n`; witnesses require four
distinct abscissas. Only target coordinates enter the solver.

## Candidate algorithm

For target `R=(r,s)`, a monic quartic candidate is

```text
q=x^4+q3*x^3+q2*x^2+q1*x+q0.
```

Set `K=-(x-r)q`. Normalize a nonzero section by `B1=1` and write

```text
A=a2*x^2+a1*x+a0,   B=x+b0,
N=A^2-(x^3+a*x+b)B^2.
```

Then `N=K` has leading coefficient `-1`, and coefficient comparison gives a
triangular inverse. For every `a2 in F_p`, derive

```text
b0 = (a2^2-K4)/2,
2*a2*a1 = K3+b0^2+a.
```

If `a2 != 0`, derive `a1` uniquely, derive `a0` from the degree-two equation
when `a2 != 0`, and verify every remaining coefficient exactly. Handle
`a2=0` by enumerating the roots of its residual quadratic equations, not by
falling back to projective-section enumeration. Also test the conjugate
normalization `B1=-1`; canonicalize projectively and deduplicate.

For each four-element subset of `mu_n`, form its monic root quartic `q` and
run the inverse. A retained section must satisfy `F(-R)=0`; recover signs at
the four roots and explicitly check curve membership, factor-base membership,
distinct abscissas, and group sum `R`.

## Controls

1. Reconstruct the Protocol-004 exhaustive-section witness hashes exactly.
2. Recompute generic 2+2 witness hashes independently.
3. Apply a deterministic invertible change of the free section coordinates;
   its recovered witness set must remain identical.
4. For every cell, generate the same number of deterministic uniform monic
   random quartics as root-subset quartics. Run the identical triangular
   inverse and report representation hits and coefficient trials; do not treat
   random hits as curve witnesses.
5. Two complete runs must be byte-identical. A separate verifier reconstructs
   targets, quartics, equations, certificates, costs, and summary hashes and
   rejects mutations of a target, quartic, coefficient, witness, trial count,
   random-control hash, and decision.

## Frozen decisions

- `TRIANGULAR_INVERSION_ADVANCE`: all exactness gates pass and every cell uses
  fewer inverse coefficient trials than `p^3+p^2+p+1` exhaustive sections.
- `QUARTIC_ENUMERATION_STOP`: correctness passes but candidate generation
  visits all `binom(n,4)` root quartics; this remains `Theta(B^4)` when the
  root set grows as factor-base size `B`.
- `INVALID`: any custody, exactness, replay, verifier, or mutation gate fails.

The two non-invalid labels may coexist. Per-quartic inversion progress is not
an end-to-end relation-locator exponent result.

## Proof obligations

The report must derive every coefficient equation, prove that normalization
loses no section with `B1 != 0`, prove soundness by full coefficient and point
replay, and prove completeness only for the declared `B1 != 0`, distinct-root
domain. Sections with `B1=0` are counted and reported as an explicit uncovered
chart unless a separate frozen branch is added before execution.
[pcc:unverified]
