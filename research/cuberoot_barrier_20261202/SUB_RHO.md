# Beating rho: what it would take

Date: 2026-12-04. Pollard's rho is `O(sqrt(r)) = r^{0.5}`. "Beat rho" means
any classical algorithm with total exponent `< 0.5` on general prime-field
curves. This note states the threshold and the campaign's evidence.

## Index calculus

With `|FB| = r^{1/m}` and relation time `T = r^{tau}`, the total exponent is

    1/m + tau.

To beat rho (`< 0.5`):

    tau < 0.5 - 1/m.

| m | required relation exponent `tau` | campaign construction |
|---|---:|---|
| 4 | `< 0.25` | ~1.94–2.25 |
| 6 | `< 0.333` | ~2.0–2.25 |
| 12 | `< 0.417` | ~2.1–2.25 |

The `b/4` floor is `tau >= 0.25`. At `m = 6`, a construction at the floor
(`tau = 0.25`) gives total `r^{0.417}`, a genuine sub-rho algorithm. At
`m = 4`, the floor gives `r^{0.5}`, a tie; at `m = 12`, the floor gives
`r^{0.333}` (cube-root). So the entire sub-rho question is:

> build an index-calculus relation network with `tau < 0.5 - 1/m` — the b/4
> floor is enough at `m >= 6`, but every measured encoding is ~`2b`.

## Non-index-calculus routes

- **Multi-target without advice:** the optimal table/walk tradeoff has total
  at least `2 sqrt(r)`; no sub-rho corner.
- **Advice:** sub-rho time with `r^{0.55}`-scale advice is a time–advice
  tradeoff, not an algorithm.
- **BDD / decision diagrams:** the translation matrix has rank `2^{b/2}`; a
  BDD of width `W` has rank at most `W`, so `W >= 2^{b/2}`. The BDD route
  cannot beat `0.5b` (and hence rho).
- **Generic-group lower bound:** `sqrt(r)` operations are optimal in the
  generic model; beating rho requires using the curve's algebraic structure.

## Status

No sub-rho classical algorithm for general prime-field ECDLP is known. The
campaign's constructions are `~1.94b`–`2.25b`, far above the `tau < 0.5`
threshold; the `b/4` floor is the only bound in the right range, and no
encoding reaches it. This is a construction gap, not an accounting
impossibility: a relation network at `tau < 0.5 - 1/m` would beat rho, and
none is known. The `tw >= b/2` conjecture, if true, would rule out sub-rho
for these networks; it remains open (the valid partial result is the
terminal-separator bound).

## What would reopen it

A relation encoding at treewidth `< 0.5b - 1/m` (e.g., a group-law circuit at
`0.4b` for `m = 12`, or the `0.25b` floor at `m = 6`), or a non-index-calculus
algebraic anchor that avoids the `S + r/S` tradeoff.
