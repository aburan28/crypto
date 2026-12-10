# Protocol v1 — Richelot over `F_{p^2}` on no-`Δ=0` split classes

Frozen before the walk. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_fp2_2torsion_20261209`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. Follow-up to the Honda–Tate census
(PR #7600), the `F_p`-Richelot walk (PR #7619), and HLP glue (PR #7623).
Not a discrete-log solver and not a Jac-versus-rho ranking.

## Question

A Honda–Tate split class is `F_p`-isogenous to `E1 × E2` even when it has
no even-sextic member and no `F_p`-rational `Δ = 0` quintic. The
`F_p`-Richelot walk missed because typical models have no `F_p`-rational
quadratic splitting. HLP glue of 3-split Weierstrass models never hit
those classes; every accepted glue was an even-sextic translate.

This walk asks whether a quadratic splitting **over `F_{p^2}`** exhibits
the product polarisation:

- a `(2,2)` kernel with `Δ = 0` defined over `F_{p^2}`;
- whether that kernel is Galois-stable (hence an `F_p`-rational kernel
  whose `Gi` are not each `F_p`-rational);
- whether `isogeny_algos::genus2::split` then returns cubics that
  descend to `F_p` with traces matching the source Weil polynomial.

A miss inside this bound does **not** unsplit the class. The isogeny to a
product may have odd degree, or the 2-torsion may need `F_{p^4}`.

## Formulae (fixed)

`C: y² = f` over `F_p`, `f` squarefree of degree 5 (odd quintic) or 6
(H-pos even-sextic control). Embed `f` in `F_{p^2} = F_p[θ]/(θ² − ν)`,
`ν` the census nonsquare. A quadratic splitting is `f = G1 G2 G3` over
`F_{p^2}` with `deg Gi ≤ 2` (degree 1 for the point at infinity of a
quintic). `Δ = det(g_{ij})`. Frobenius on `a + bθ` is `a − bθ`. The
kernel is Galois-stable when the set of monic `{G1,G2,G3}` is closed
under that map.

`Δ = 0`: `Jac(C)/K ≅ E1 × E2` over the field of the `Gi`. When the
involution swapping the roots of every `Gi` is rational over that field,
the cubics are recovered as in `isogeny_algos::genus2::split`. If both
cubics have `F_p` coefficients, their `F_p` traces must match the source
split traces (`H-E`).

## Hypotheses

- **H-fp2.** Every no-`Δ=0` no-even-sextic split class at these `p` has
  an `F_{p^2}` quadratic splitting with `Δ = 0` on the lex-first quintic.
  A miss is a bounded miss, not “the class is simple”.
- **H-gal.** At least one such `Δ = 0` kernel per hit class is
  Galois-stable.
- **H-E.** When a Galois-stable `Δ = 0` kernel yields `F_p` cubics, the
  traces equal the source split traces. A mismatch is a stop.
- **H-AA.** Lex-first (arm A) and lex-last (arm B) starts in the same
  class agree on whether that class has an `F_{p^2}` `Δ = 0` kernel.
- **H-neg.** A simple-class quintic at `p=5` has no Galois-stable
  `Δ = 0` kernel over `F_{p^2}`.
- **H-pos.** At least one even-sextic at `p=11` has a Galois-stable
  `Δ = 0` splitting over `F_{p^2}` (it already has one over `F_p`).

## Bounds (frozen)

Exhaustive `F_{p^2}` roots and monic quadratic factors; every matching of
`F_{p^2}`-rational Weierstrass points. Holdout: largest `(t,s)`
no-`Δ=0` no-even-sextic split class at `p=13`; the procedure was not
chosen from it.

**Extra scan** (not used to choose the method): every squarefree odd
quintic in a target class, not only lex-first/last. Counts how many
classes contain some model with an `F_{p^2}` `Δ = 0` kernel.

## What this does not say

Not a HECDLP algorithm, not a cost, not genus 3, not a close of
`problems/smith-kernel-isogeny-class-walk.md`. P2 stays the live g=3
lead. A Galois-stable product kernel over `F_{p^2}` is not by itself a
map of `Jac(F_p)` onto `E(F_p) × E(F_p)`.

## Sources checked (KB)

KB unavailable (`scripts/research-kb` has no executable; no MCP).
Fallback: `research/hecdlp_glue_split_class_20261209/RESULTS.md`;
`research/hecdlp_richelot_split_walk_20261209/RESULTS.md`;
`isogeny_algos/src/genus2.rs` (Richelot, `split`, `Zp2`);
`problems/smith-kernel-isogeny-class-walk.md`.
