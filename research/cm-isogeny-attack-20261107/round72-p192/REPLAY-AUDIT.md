# Round-72 direct-extraction replay audit

**Date:** 2026-11-29  
**Status:** before-execution implementation audit; no scientific run is claimed. [pcc:unverified]

This note records the independent replay of the frozen Round-72 scope and the
current state of the two adjacent obligations. It is deliberately an audit,
not a promotion of a solver or a P-192 break.

## Exact extraction identity

The solver receives `G`, `Q`, the group order `r`, a non-rational source point
`P`, a target `U`, and public labels `(a,b)` satisfying

```text
U = [a]G + [b]Q.
```

At a retained zero index `j`, the signed point-pair check is

```text
x(P + [j]G) = x(P + U + [j]Q).
```

The `2P`-non-rational guard rejects the opposite-point branch. The surviving
identity is `[j](G-Q)=U`. Writing `Q=[k]G` gives

```text
j(1-k) = a + b k,
k = (j-a) / (j+b) mod r,
```

with the explicit pole guard `j+b != 0`. For `U=G`, `(a,b)=(1,0)` and the
formula becomes `k=1-j^-1`. The cases `Q=O`, `Q=G`, zero denominator, no hit,
multiple signed witnesses, and both-sign witnesses remain distinct outcomes.

## What the current Round-71 code does not retain

The legacy surface/product path contracts all baby evaluations into one value,
folds centers and tails into an `outside` factor, and the P-192 replay counts
zero factors without retaining their absolute indices. It therefore cannot be
used as the Round-72 solver unchanged. A qualifying implementation must retain
the baby integer, giant center, chunk range, and leaf identity, then rescan only
the selected chunk and test both `center + baby` and `center - baby` against the
actual signed point pairs. An `O(r)` coverage bitmap or full point table is not
allowed in the solver.

## Controls frozen by the scope

- Small fields: exhaustive `k=0..r-1` on `F_11/r=7`, `F_17/r=19`, and
  `F_211/r=199`, with both the inherited square-root layout and the
  cube-balanced layout.
- Every nontrivial `k`: `U=O` and `U=2(G-Q)` must localize but reject at the
  zero denominator.
- Rational `P`, wrong signed choice, mutated expected index, and mutated final
  scalar must reject.
- P-192: fixed prefix `0..26`, `b=4`, three complete blocks; all 24 planted
  Round-63 witnesses must localize and reject extraction, while nine frozen
  `U=G` targets for `s in {2,3,4,5,8,13,17,22,26}` must recover and verify.

## Adjacent obligations

The Round-71 audit found that `isogeny_algos` supplies useful P-192 field and
univariate multipoint primitives, but no arbitrary-pair bivariate MME backend.
Adding an `Fp2` long-convolution path would still leave the paired bivariate
evaluation problem open; Kronecker packing is not a substitute for a paired
oracle. For the degree-311 edge, the generic coordinatewise homomorphism square
is automatic, but no explicit cheap return path or speedup-bearing composition
turns it into the order-five carrier action or a DLP-state quotient. Those are
recorded as open obligations, not inferred speedups.

## Evidence boundary

This audit ran only source inspection, history/PR search, and algebraic
reconstruction. No solver execution, benchmark, checkpoint upload, leaderboard
entry, or full-order P-192 search was performed. The next executable step is a
fresh native Rust control implementing the indexed zero retention above, with
the independent full-index reference kept outside the solver.
