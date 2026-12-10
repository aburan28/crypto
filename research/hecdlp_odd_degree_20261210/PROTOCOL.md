# Protocol v1 — `F_p` 3-torsion on no-`Δ=0` split classes

Frozen before the census. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_odd_degree_20261210`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13}` only. No operational
curve, wallet, or third-party key. Follow-up to the Honda–Tate census
(PR #7600), the `F_p`-Richelot walk (PR #7619), HLP glue (PR #7623), the
`F_{p^2}` 2-torsion walk (PR #7633), and the `F_{p^6}` walk (PR #7641).
Not a discrete-log solver and not a Jac-versus-rho ranking.

## Question

Honda–Tate still names the no-`Δ=0` no-even-sextic split odd quintics as
`F_p`-isogenous to a product `E1 × E2`. Prior walks found no
Galois-stable `(2,2)` kernel over `F_p`, `F_{p^2}`, or `F_{p^6}`, and
glue produced only even-sextic translates. A `(2,2)` has degree 4, which
is coprime to 3, so it would identify `Jac[3](F_p)` with
`(E1 × E2)[3](F_p)` as groups of `F_p`-points.

This census asks the odd-degree question on the same target classes:

- does `#Jac[3](F_p)` equal `#E1[3](F_p) · #E2[3](F_p)` for lex-first
  Weierstrass models of traces `t1, t2` (`H-3eq`)?
- is `#Jac[3](F_p)` among the products of 3-torsion counts over all
  `F_p`-models of those traces (`H-any`)?
- does `Jac[3](F_p)` have `F_3`-rank at least 2, a necessary condition
  for an `F_p`-rational `(3,3)` kernel (`H-rank2`)?

A mismatch on `H-3eq` with `H-any` false means every `F_p`-isogeny from
that Jacobian to a product of those traces has degree divisible by 3.
A miss of `H-rank2` means there is no `F_p`-rational 2-dimensional
subgroup of `Jac[3]`, so no `F_p`-rational `(3,3)` kernel. Neither miss
unsplits the Honda–Tate class. Cosset–Robert evaluation of a `(3,3)`
is not in this bound.

## Formulae (fixed)

`C: y² = f` over `F_p`, `f` squarefree of degree 5 (odd quintic) or 6
(H-pos even-sextic). Reduced Mumford divisors: monic `u` with
`deg u ≤ 2`, `deg v < deg u`, `u` divides `v² − f`. Cantor composition
and reduction as in `research/hecdlp_pure_ic_r3_g2_20261209/src/curve.rs`
(generic 3-gcd path when `gcd(u1,u2)` is nonconstant). `[3]D = 0` means
the reduced sum `D+D+D` is the identity.

`#Jac(F_p)` is the Weil count `w.jac`. Enumerating every reduced divisor
must match that count (`H-enum`); a mismatch is a stop.

For a split class, `kind = Split { t1, t2 }`. Short Weierstrass models
`y² = x³ + A x + B` with nonzero discriminant `-16(4A³+27B²)` and
`elliptic_trace = ti` supply `#Ei[3](F_p)`: the identity plus affine
points with `[3]P = O`. Lex-first `(A,B)` is the primary representative.
The product set is every `#E1[3] · #E2[3]` over models of those traces.

`F_3`-rank of `Jac[3](F_p)` is `log3(#Jac[3])`. The count must be in
`{1,3,9,27,81}`; any other value is a stop.

## Hypotheses

- **H-3eq.** On every no-`Δ=0` no-even-sextic split class, the lex-first
  quintic has `#Jac[3](F_p) = #E1[3](F_p) · #E2[3](F_p)` for lex-first
  elliptics of traces `t1, t2`.
- **H-any.** The same `#Jac[3](F_p)` lies in the product set of all
  `F_p`-models of those traces.
- **H-rank2.** That `#Jac[3](F_p)` has `F_3`-rank `≥ 2`.
- **H-enum.** Enumerated `#Jac(F_p)` equals `w.jac` on every model
  scanned. A mismatch is a stop.
- **H-AA.** Lex-first (arm A) and lex-last (arm B) agree on
  `(#Jac[3], rank, H-3eq, H-any)` per class.
- **H-neg.** A simple-class quintic at `p=5` enumerates `#Jac` correctly
  and is not compared to a product.
- **H-pos.** At least one odd quintic at `p=11` whose `(t,s)` lies in
  `even_sextic_keys` has `H-any` true (that class has an `F_p`-rational
  degree-4 `(2,2)` via an even-sextic model, coprime to 3). Direct
  Cantor on the even-sextic model is outside this bound (two points at
  infinity).

## Bounds (frozen)

Lex-first and lex-last odd quintics of each target class; extra scan of
every squarefree odd quintic in a target class (not used to choose the
method). Holdout: largest `(t,s)` target class at `p=13`; the procedure
was not chosen from it. No Cosset–Robert image, no Weil pairing, no
isotropy test, no `(5,5)`.

## What this does not say

Not a HECDLP algorithm, not a cost, not genus 3, not a close of
`problems/smith-kernel-isogeny-class-walk.md`. A rank-2 group is not an
isotropic kernel. Honda–Tate split still holds on a mismatch.
