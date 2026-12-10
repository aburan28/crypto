# Protocol v1 — HLP glue of `E1 × E2` into split genus-2 classes

Frozen before the run. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_glue_split_class_20261209`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. This is a constructive `(2,2)` from a
product of elliptic curves into Honda–Tate classes already classified as
split by `research/hecdlp_bad_isogeny_class_20261209/` (PR #7600) and
shown, for most odd-quintic models, to lack an `F_p`-rational `Δ=0`
Richelot kernel by `research/hecdlp_richelot_split_walk_20261209/`
(PR #7619). It is not a discrete-log solver and not a Jac-versus-rho ranking.

## Question

The Richelot walk found that almost every split odd quintic without an
even-sextic `(t,s)` witness has **no** `F_p`-rational quadratic splitting,
so no first `(2,2)` step exists on that locus. Honda–Tate still says the
abelian surface is `F_p`-isogenous to some `E1 × E2`. This run asks the
reverse constructive question:

Does Howe–Leprévost–Poonen gluing of two elliptic curves that have
**full `F_p`-rational 2-torsion** (three distinct Weierstrass roots)
produce a genus-2 model whose Weil polynomial equals the `(t,s)` of a
no-`Δ=0` split class?

A hit exhibits an explicit `F_p`-rational `(2,2)` from a product into
that class, typically as a sextic, which the odd-quintic locus need not
contain. A miss inside this 2-torsion restriction does **not** unsplit
the class: the product isogeny may have odd degree, or the factors may
lack rational 2-torsion.

## Formulae (fixed)

`E1: y² = (x−a1)(x−a2)(x−a3)`, `E2: y² = (x−b1)(x−b2)(x−b3)` over
`F_p`, distinct roots. Glue is `isogeny_algos::genus2::glue` (Howe–
Leprévost–Poonen 2000, Castryck–Decru 2022 normalisation **without**
the published factor `−1`, which is a quadratic twist relative to these
models; the repository tests that `L(C) = L(E1) L(E2)` at `p ≡ 1,3
(mod 4)`). Degenerate glue (`None`) is a skip, not a miss of the class.

Weil polynomials use the census Newton map `(N1,N2) → (t,s,#J)` and the
walk crate's `n_inf` / `F_{p²}` count. Image `(t,s)` must equal the
product of the two elliptic traces (`H-L`).

## Hypotheses

- **H-L.** Every non-degenerate squarefree glue has `Split {t1,t2}`
  matching the two cubics' traces (sorted). Any mismatch is a stop.
- **H-neg.** A simple-class `(t,s)` at `p=5` (lex-first simple quintic)
  is never the Weil polynomial of a glue. A hit is a stop.
- **H-pos.** At `p=11`, at least one glue lands on an even-sextic split
  `(t,s)` (the known product polarisation, when both factors have
  rational 2-torsion).
- **H-glue.** Every no-`Δ=0` split quintic class that also has no
  even-sextic `(t,s)` witness is hit by at least one glue. A miss is
  recorded as a miss under the rational-2-torsion restriction, not as
  “the class is simple”.
- **H-AA.** Arm A (triples in increasing lex order) and arm B
  (decreasing lex) produce the same set of hit `(t,s)` per `p`.

## Bounds (frozen)

Exhaustive: every unordered triple of distinct `F_p` roots, every pair
of triples, all six identifications `a_i ↔ b_{σ(i)}`. No depth cap.
Holdout: largest `(t,s)` among no-`Δ=0` no-even-sextic split classes at
`p=13`; the enumeration was not restricted using it.

No-`Δ=0` classes are those split odd-quintic `(t,s)` in which **no**
squarefree monic quintic has an `F_p`-rational quadratic splitting with
Richelot `Δ=0` (walk crate detector). Even-sextic keys are the census
box `y² = x⁶ + A x⁴ + B x² + C`.

## What this does not say

Not a HECDLP algorithm, not a cost, not genus 3, not a close of
`problems/smith-kernel-isogeny-class-walk.md`. P2 stays the live g=3
lead. Glue with only rational 2-torsion does not exhaust odd-degree
`F_p`-isogenies.

## Sources checked (KB)

KB unavailable (`scripts/research-kb` has no executable; no MCP).
Fallback: PR #7600 census `RESULTS.md`; PR #7619 `RESULTS.md` and
`PROTOCOL.md`; `isogeny_algos/src/genus2.rs` (`glue`, tests
`gluing_matches_product_l_polynomial`); Howe–Leprévost–Poonen 2000;
Castryck–Decru 2022 normalisation note in that file.
