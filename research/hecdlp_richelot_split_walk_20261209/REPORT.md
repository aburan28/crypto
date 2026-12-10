# Richelot walk inside split genus-2 classes

Study `hecdlp_richelot_split_walk_20261209`. Protocol v1. `[pcc:unverified]`.

## Claim (scope)

On the toy primes `p=5,7,11,13`, an `F_p`-rational Richelot walk from
lex-first/last odd quintics in Honda–Tate **split** classes that have no
even-sextic `(t,s)` witness almost never reaches a `Δ=0` product kernel.
The obstruction is the first step: those starts typically have no
`F_p`-rational quadratic splitting of `f`. An extra exhaustive scan of every
odd quintic in those classes finds a `Δ=0` kernel in only **3** classes
(`2` at `p=5`, `1` at `p=13`, `0` at `p=7,11`).

The classes remain split in the Honda–Tate sense. The product isogeny is
not exhibited by bounded `F_p`-Richelot on this odd-quintic locus.

## Graph

`figures/walk_hits.svg` — no-witness class counts (tan) versus arm-A hits
(blue). Hits are a thin subset.

## Controls

H-L, H-E, H-neg, H-pos, and byte-identical replay of `receipts/walk.json`
are recorded in `RESULTS.md`.

## Limits

Not a solver. Not genus 3. Smith squares remain non-invariants. Next:
odd-degree maps or gluing from known `E1 × E2` into these classes.

[pcc:unverified]
