# `F_{p^2}` Richelot on no-`Δ=0` split genus-2 classes

Study `hecdlp_fp2_2torsion_20261209`. Protocol v1. `[pcc:unverified]`.

## Claim (scope)

On the toy primes `p=5,7,11,13`, a complete quadratic splitting over
`F_{p^2}` **never** appears on a Honda–Tate split odd quintic that has
neither an even-sextic `(t,s)` witness nor an `F_p` `Δ=0` model. Hits
are `0/12`, `0/20`, `0/30`, `0/42` on lex-first and lex-last starts, and
`0` models in the extra scan of every quintic in those classes. Typical
factorisation is two `F_{p^2}`-linear factors plus an irreducible cubic.
H-E, H-neg, H-pos, H-AA, and a byte-identical replay of
`receipts/fp2.json` hold.

The target classes remain split in the Honda–Tate sense. The product
isogeny is not this `F_{p^2}`-rational `(2,2)`.

## Graph

`figures/fp2_hits.svg` — target class counts (tan) versus `F_{p^2}`
`Δ=0` hits (blue) and Galois-stable hits (green). Hits are identically
zero on the targets. The `p=11` even-sextic control still has a
Galois-stable `Δ=0` kernel.

## Controls

Recorded in `RESULTS.md`. Receipt
`854f04405c06f86184da91dfc204ef4c3f51023715a0bc533a5dbc1cddd717e1`.

## Limits

Not a solver. Not genus 3. Smith squares remain non-invariants. Next:
odd-degree `F_p`-isogenies, or 2-torsion over `F_{p^6}`.

[pcc:unverified]
