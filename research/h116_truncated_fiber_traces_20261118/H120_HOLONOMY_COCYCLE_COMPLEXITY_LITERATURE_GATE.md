# H120 holonomy-cocycle complexity literature and overlap gate

Status: recorded after registration commit `0ed7fd8a07`, before a fresh panel
scan, H120 candidate implementation, protocol freeze or outcome computation.
This gate narrows prior art and the mathematical obligations.  It makes no
novelty, scalar-recovery or complexity claim. [pcc:unverified]

## Proposed mechanism

For a prime-order base group `E(F_p)=<G>` of order `r`, project the complete
relative holonomy from H119 to a canonically generated order-`ell` subgroup of
the quadratic twist, where `ell != r` is a small prime divisor of the
anti-fixed order.  Write the resulting coordinate-derived sequence as

```text
z_d in F_ell,  z_0 = 0,  z_d = index_ell(h([d]G)) for 1 <= d < r.
```

H117--H119 imply the experimental validity condition
`z_(r-d)=-z_d`.  A nonzero sequence has exact prime period `r`.  Since
`X^r-1` is square-free over `F_ell`, every nonconstant spectral orbit has size

```text
e = ord_r(ell).
```

Consequently its cyclic linear complexity `L` is a positive multiple of `e`.
If `L` is small and a valid recurrence is known, an `L`-term window beginning
at an unknown target `Q=[d]G` is a shifted recurrence state.  Projection to a
nonzero irreducible spectral factor gives `c*zeta^d` in `F_(ell^e)`, with
`zeta` of order `r`.  Calibration removes `c`; a finite-field DLP recovers
`d`.

This is only a conditional reduction.  H120 must separately charge and test:

1. coordinate evaluation of all `L` shifted targets;
2. recovery or certification of the recurrence without an `Theta(r)` table;
3. spectral projection and finite-field construction; and
4. the order-`r` finite-field DLP, which may merely relocate the original
   generic work.

The bounded experiment will measure exact complete-cycle complexity,
prefix-trained held-out prediction and the equivalent cyclic Hankel rank.  A
small complexity statistic alone is not an ECDLP algorithm.

## Primary literature boundary

- Mérai and Winterhof, *On the linear complexity profile of some sequences
  derived from elliptic curves*, Designs, Codes and Cryptography 77 (2015),
  DOI [`10.1007/s10623-015-0140-0`](https://doi.org/10.1007/s10623-015-0140-0),
  [arXiv:1509.06909v2](https://arxiv.org/abs/1509.06909).  For rational
  functions `f` on an elliptic curve, it studies `f(nG)` and gives lower
  bounds on the linear-complexity profile using pole degrees.  Its Theorem 1
  gives an explicit lower bound on Edwards curves.
- Hess and Shparlinski, *On the Linear Complexity and Multidimensional
  Distribution of Congruential Generators over Elliptic Curves*, Designs,
  Codes and Cryptography 35 (2005), DOI
  [`10.1007/s10623-003-6153-0`](https://doi.org/10.1007/s10623-003-6153-0).
  This is the earlier rational-function `f(nG)` line cited by Mérai--Winterhof.
- Niederreiter, *Linear complexity and related complexity measures for
  sequences*, INDOCRYPT 2003, LNCS 2904, supplies the standard sequence
  complexity interpretation.  Berlekamp--Massey recurrence recovery is
  standard and is not claimed as new.
- Pohlig and Hellman's 1978 finite-field discrete-log algorithm, repository receipt
  `S-POHLIG-HELLMAN-1978`, covers the small order-`ell` index computation.
  H120 does not claim novelty for that projection.

The rational-function lower bounds do **not** directly settle H120.  The H117
selector is the lexicographically least point in an entire non-rational trace
fiber, not a fixed rational function of `Q`; the measured output is then a
twist-torsion index.  Conversely, this distinction supplies no efficiency:
the current selector is exhaustive, so its complete query cost must remain in
the result.

## Repository and private-ledger overlap

- H117--H119 establish the trace-fiber/anti-fixed equivalence, the negation
  law and the complete-index construction.  H119 explicitly leaves a
  multi-target cocycle or finite-difference statistic as its distinct
  successor and forbids refitting its pointwise labels.
- `examples/semaev_oracle_replacements.rs` already uses a prefix/holdout
  Berlekamp--Massey falsifier for a different Semaev-oracle sequence.  H120
  reuses the standard validation pattern, not its mechanism or conclusion.
- The owner-private ledger contained 336 records at this gate.  The closest
  exact overlap is
  `EXP-K163-TRACEZERO-FINITE-DIFFERENCE-20261211`, which records a telescoping
  that a map from a prime cyclic group into a target with no matching
  `r`-torsion cannot have a terminating ordinary finite-difference tower
  unless constant.  H120 instead has codomain `F_ell`, measures arbitrary
  cyclic linear recurrences, and uses `ell | #K^-`; it will retain the
  telescoping statement as a closed obstruction, not duplicate it.
- Searches of the three repository default branches found standard
  Berlekamp--Massey/Krylov implementations but no recorded experiment that
  projects a quadratic trace-fiber holonomy index and attempts the spectral
  shift transfer above.  A bounded search is not an absence or priority proof.

The shared `research-kb` wrapper remains unavailable in this runtime
(`research-kb: no executable found`).  This gate therefore uses the committed
repository corpus, primary-source metadata/full text and the owner-private
ledger as the documented fallback.

## Consequences for the frozen design

H120 must:

- select a fresh panel structurally without requiring the entire anti-fixed
  order to be smooth;
- use the least eligible square-free small factor `ell` and project directly
  to its unique order-`ell` subgroup;
- compare exact `L/e`, held-out prediction and cyclic Hankel rank against
  negation-pair-preserving permutation/sign nulls;
- retain zero/rational, planted-recurrence and independent-rank controls;
- state setup/query/spectral/DLP costs separately; and
- formalize at least the coprime finite-difference obstruction and the
  conditional spectral bridge premises without asserting that the concrete
  selector satisfies a low recurrence.

No result at this gate establishes a generic prime-field ECDLP algorithm,
subexponential runtime or security reduction. [pcc:unverified]
