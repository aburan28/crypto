# Direct remainder-ideal solver protocol

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-REMAINDER-006`

Status: frozen before implementation output or target scoring. [pcc:unverified]

## Question

After normalizing `B1=1` and imposing `F(-R)=0`, can the four equations

```text
x^n - 1 mod q_F(x) = 0
```

be solved as a zero-dimensional ideal in the three remaining section
coefficients, without enumerating either `P^3(F_p)` or the `binom(n,4)` root
quartics? Measure the complete elimination and root-recovery work and compare
the geometry with a degree-matched random polynomial system.
[pcc:unverified]

## Sources and implementation boundary

The research KB remains unavailable (`research-kb: no executable found`). The
fallback corpus is Protocols 004--005, Semaev 2004/031, Fisher's
elliptic-normal-quintic papers, Diem 2005/119, and the repository's F4/msolve
comparison notes. No installed `msolve`, Sage, Singular, GP, or Magma
executable was found; SymPy 1.14.0 is available. The exact construction below
was not found in that search, which is not a novelty proof.

## Frozen cells and equations

Reuse all 12 Protocol-004 target cells without seed replacement. Write

```text
A=a2*x^2+a1*x+a0, B=x+b0,
a0=s*(r+b0)-a1*r-a2*r^2.
```

Compute `N=A^2-(x^3+a*x+b)B^2`. Exact division of `-N` by `x-r` gives the
monic quartic `q_F`; a nonzero remainder is invalid. Compute `x^n-1 mod q_F`
symbolically in `F_p[a1,a2,b0][x]`. Its four coefficients generate the frozen
remainder ideal.

## Candidate solver

Compute a reduced lexicographic Groebner basis in variable order
`a1 > a2 > b0`. Require:

1. a nonconstant eliminant in `b0` alone;
2. after each `b0` root, a nonconstant eliminant in `a2` alone; and
3. after each `(b0,a2)` root, a nonconstant eliminant in `a1` alone.

Find each univariate root by a complete scan of `F_p`, charge every evaluation,
and verify all four original remainder equations. No scan of coefficient pairs
or triples and no root-quartic enumeration is permitted. Recover section zeros,
signed factor-base points, and group sums exactly as in Protocol 005.

## Controls and measurements

- Exact witness hashes must equal Protocol 005 and generic 2+2 in every cell.
- Report input equation degrees/terms, Groebner basis degrees/terms, eliminant
  degrees, root evaluations, candidate triples, checked sections, and wall
  time separately from point recovery.
- Apply a deterministic invertible affine coefficient change and require the
  same witnesses.
- Generate four degree-matched random polynomials with the same individual
  supports and coefficient domain; run the identical Groebner/root pipeline.
  Report zero-dimensional/shape success, basis size, eliminant degrees, roots,
  and failures without interpreting random roots as curve witnesses.
- Run A/A byte replay, a separately structured verifier, and seven mutations:
  target, equation coefficient, basis polynomial, eliminant degree, witness,
  random-system receipt, and decision.

## Frozen interpretation

- `REMAINDER_IDEAL_ADVANCE`: all 12 cells recover exact witnesses, every
  candidate uses staged univariate scans, and total root evaluations are fewer
  than Protocol 005 inverse trials.
- `SHAPE_POSITION_PARTIAL`: exactness holds only on a declared subset because
  a lex basis lacks a required staged eliminant; retain every failed cell.
- `ELIMINATION_STOP`: exactness passes but construction or recovery enumerates
  coefficient pairs/triples, root quartics, or costs at least Protocol 005.
- `INVALID`: any exactness, custody, replay, verifier, or mutation gate fails.

This bounded component experiment does not preregister a growing-family
complexity claim or a complete ECDLP. [pcc:unverified]
