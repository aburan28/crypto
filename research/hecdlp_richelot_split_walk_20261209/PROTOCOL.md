# Protocol v1 — Richelot walk inside split genus-2 classes

Frozen before the walk. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_richelot_split_walk_20261209`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. This is a walk *inside* Honda–Tate classes
already classified as split by
`research/hecdlp_bad_isogeny_class_20261209/` (PR #7600). It is not a
discrete-log solver and not a Jac-versus-rho ranking.

## Question

The census found split odd-quintic classes with **no** even-sextic member of
the same `(t,s)` (`14, 20, 30, 43` classes at `p=5,7,11,13`). Those classes
are still `F_p`-isogenous to `E1 × E2`. This walk asks whether an
`F_p`-rational Richelot `(2,2)` chain from such a quintic reaches a kernel
with `Δ = 0`, which exhibits the product polarisation (and, when the
involution is `F_p`-rational, Weierstrass models of `E1` and `E2`).

A miss inside the frozen bound does **not** contradict Honda–Tate split: the
isogeny to a product may have odd degree, or the `(2,2)` graph of
`F_p`-rational kernels may be disconnected. It only says the even-sextic
box plus bounded `F_p`-Richelot did not make the factors visible.

## Formulae (fixed)

`C: y² = f`, `f` squarefree of degree 5 or 6. A quadratic splitting is
`f = G1 G2 G3` over `F_p` with `deg Gi ≤ 2` (degree 1 for the point at
infinity of a quintic). `Δ = det(g_{ij})`. Codomain:

- `Δ ≠ 0`: Jacobian of `y² = Δ^{-1} [G2,G3][G3,G1][G1,G2]`,
  `[Gi,Gj] = Gi' Gj − Gi Gj'` (Richelot; Smith thesis ch. 8). If the
  `F_p` point count of the image disagrees, retry the quadratic twist
  `ν f` (`ν` a fixed nonsquare). Image counts must equal the source
  (`H-L`).
- `Δ = 0`: `Jac(C)/K ≅ E1 × E2` (product polarisation). When the
  involution swapping the roots of every `Gi` is `F_p`-rational, the
  cubics are recovered as in `isogeny_algos::genus2::split` and their
  traces must match the source Weil polynomial (`H-E`).

## Hypotheses

- **H-L.** Every smooth Richelot image has the source `(t,s)`. Any
  mismatch is a stop.
- **H-E.** When `Δ = 0` and the involution is `F_p`-rational, the two
  cubics' traces equal the source split traces. A mismatch is a stop.
- **H-walk.** Every no-witness split class at these `p` has an `F_p`-Richelot
  path of length `≤ 8` from the lex-first quintic to a `Δ = 0` kernel.
  A miss is recorded as a bounded miss, not as “the class is simple”.
- **H-AA.** Lex-first (arm A) and lex-last (arm B) starts in the same class
  agree on hit/miss. A disagreement means the `F_p`-rational `(2,2)` graph
  of that class is disconnected at this bound.
- **H-neg.** A simple-class quintic never hits `Δ = 0` within the bound.
- **H-pos.** At least one even-sextic at `p=11` has an `F_p`-rational
  splitting with `Δ = 0` (the known even involution, when the cubic splits).

## Bounds (frozen)

`max_depth = 8`, `max_nodes = 4000` per start. Holdout: largest `(t,s)`
no-witness split class at `p=13`; the bounds were not chosen from it.

## What this does not say

Not a HECDLP algorithm, not a cost, not genus 3, not a close of
`problems/smith-kernel-isogeny-class-walk.md` (Smith squares stay
non-invariants). P2 stays the live g=3 lead.

## Sources checked (KB)

KB unavailable (`scripts/research-kb` has no executable; no MCP).
Fallback: PR #7600 census `RESULTS.md`; `isogeny_algos/src/genus2.rs`;
`ecdb/src/import/richelot.rs`; `problems/smith-kernel-isogeny-class-walk.md`.
