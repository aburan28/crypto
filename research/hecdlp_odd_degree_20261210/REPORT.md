# Report — `F_p` 3-torsion on no-`Δ=0` split genus-2 classes

Study `hecdlp_odd_degree_20261210`. Protocol v1. `[pcc:unverified]`.

## What was asked

After PR #7641, the no-`Δ=0` no-even-sextic split odd quintics still
have Honda–Tate type `E1 × E2`, but no Galois-stable `(2,2)` kernel
over `F_p`, `F_{p^2}`, or `F_{p^6}`. This census compares
`#Jac[3](F_p)` on those models with `#E1[3](F_p)·#E2[3](F_p)` and
records the `F_3`-rank of `Jac[3](F_p)`.

Authorized toy primes `p ∈ {5,7,11,13}` only.

## Outcome

H-enum, H-neg, and H-pos hold. H-3eq, H-any, and H-rank2 are false.

Arm A (lex-first): H-3eq hits `10/12, 15/20, 25/30, 33/42`; H-rank2
hits `0/12, 0/20, 1/30, 2/42`. Almost every target model has
`Jac[3](F_p)` of rank 0 or 1, so no `F_p`-rational `(3,3)` kernel.
Receipt `receipts/odd.json`
(`f372547d4741f2c417653ca82f9649ec00b7fc2d8b781da16256e43253d28e26`).

The target classes remain split in the Honda–Tate sense. The product
isogeny, on these models, is not an `F_p`-rational `(2,2)` (PR #7641)
or `(3,3)` from the 3-torsion counted here.

## Visual

`figures/odd_hits.svg` — target class counts (tan) versus H-3eq (blue)
and H-rank2 (green). `REPORT.pdf` carries the same table.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: fp6 `RESULTS.md` (PR #7641), fp2 (PR #7633), glue (PR #7623),
walk (PR #7619), census (PR #7600),
`research/g2plus_leads_20261116/L06_odd_ell_isogeny_census/` (odd-`ℓ`
criterion on random g=2, not this split panel),
`research/hecdlp_pure_ic_r3_g2_20261209/src/curve.rs` (Cantor),
`isogeny_algos/src/genus2.rs` (Richelot only),
`problems/smith-kernel-isogeny-class-walk.md` (left open).

[pcc:unverified]
