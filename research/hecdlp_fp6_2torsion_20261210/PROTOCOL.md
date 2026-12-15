# Protocol v1 — Richelot over `F_{p^6}` on no-`Δ=0` split classes

Frozen before the walk. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_fp6_2torsion_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. Follow-up to the Honda–Tate census
(PR #7600), the `F_p`-Richelot walk (PR #7619), HLP glue (PR #7623), and
the `F_{p^2}` 2-torsion walk (PR #7633). Not a discrete-log solver and
not a Jac-versus-rho ranking.

## Question

PR #7633 found that the no-`Δ=0` no-even-sextic split odd quintics are
type `2+3` over `F_{p^2}`: two affine `F_{p^2}` roots and an irreducible
cubic remainder. Three `F_{p^2}`-rational `Gi` never appear, so the
product isogeny is not an `F_{p^2}`-rational `(2,2)`.

An irreducible cubic over `F_p` stays irreducible over `F_{p^2}`
(`3 ∤ 2`) and splits in `F_{p^3}`. The Weierstrass points therefore
live in the compositum `F_{p^6} = F_{p^2} F_{p^3}`. This walk asks
whether a quadratic splitting **over `F_{p^6}`** exhibits the product
polarisation:

- a `(2,2)` kernel with `Δ = 0` defined over `F_{p^6}`;
- whether that kernel is Galois-stable under `x ↦ x^p` (an `F_p`-rational
  kernel whose `Gi` need not each be `F_p`-rational);
- whether, when the `Gi` descend to `F_{p^2}`, `split_cubics` returns
  cubics that descend to `F_p` with traces matching the source Weil
  polynomial (`H-E`).

Construction: `F_{p^2} = F_p[θ]/(θ² − ν)`, then
`K = F_{p^2}[α]/(g)` for the monic irreducible cubic remainder `g`.
The cubic roots are `α, α^{p²}, α^{p⁴}` by powering; no search of
`F_{p^6}` as a set. A miss inside this bound does **not** unsplit the
class. The isogeny to a product may have odd degree.

## Formulae (fixed)

`C: y² = f` over `F_p`, `f` squarefree of degree 5 (odd quintic) or 6
(H-pos even-sextic control). Embed `f` in `K`. A quadratic splitting is
`f = G1 G2 G3` over `K` with `deg Gi ≤ 2`. `Δ = det(g_{ij})`. Frobenius
on `K` is `x ↦ x^p`. The kernel is Galois-stable when the set of monic
`{G1,G2,G3}` is closed under that map.

`Δ = 0`: `Jac(C)/K ≅ E1 × E2` over the field of the `Gi`. Cubics are
recovered only when every `Gi` has `F_{p^2}` coefficients, via the
existing `F_{p^2}` `split` (PR #7633). If both cubics have `F_p`
coefficients, their traces must match the source split traces (`H-E`).

## Hypotheses

- **H-fp6.** Every no-`Δ=0` no-even-sextic split class at these `p` has
  an `F_{p^6}` quadratic splitting with `Δ = 0` on the lex-first quintic.
  A miss is a bounded miss, not “the class is simple”.
- **H-gal.** At least one such `Δ = 0` kernel per hit class is
  Galois-stable under `x ↦ x^p`.
- **H-E.** When a Galois-stable `Δ = 0` kernel yields `F_p` cubics, the
  traces equal the source split traces. A mismatch is a stop.
- **H-AA.** Lex-first (arm A) and lex-last (arm B) starts in the same
  class agree on whether that class has an `F_{p^6}` `Δ = 0` kernel.
- **H-neg.** A simple-class quintic at `p=5` has no Galois-stable
  `Δ = 0` kernel over `F_{p^6}`.
- **H-pos.** At least one even-sextic at `p=11` has a Galois-stable
  `Δ = 0` splitting over `F_{p^6}` (it already has one over `F_p`).

## Bounds (frozen)

Type `2+3` models: the three extra roots are the `F_{p^2}`-Frobenius
orbit of `α`, not an enumeration of `F_{p^6}`. Holdout: largest `(t,s)`
no-`Δ=0` no-even-sextic split class at `p=13`; the procedure was not
chosen from it.

**Extra scan** (not used to choose the method): every squarefree odd
quintic in a target class, not only lex-first/last. Counts how many
classes contain some model with an `F_{p^6}` `Δ = 0` kernel.

## What this does not say

Not a HECDLP algorithm, not a cost, not genus 3, not a close of
`problems/smith-kernel-isogeny-class-walk.md`. P2 stays the live g=3
lead. A Galois-stable product kernel over `F_{p^6}` is not by itself a
map of `Jac(F_p)` onto `E(F_p) × E(F_p)`.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: `research/hecdlp_fp2_2torsion_20261209/RESULTS.md` (PR #7633);
`research/hecdlp_glue_split_class_20261209/RESULTS.md`;
`research/hecdlp_richelot_split_walk_20261209/RESULTS.md`;
`isogeny_algos/src/genus2.rs` (Richelot, `split`, `Zp2`);
`problems/smith-kernel-isogeny-class-walk.md`.
