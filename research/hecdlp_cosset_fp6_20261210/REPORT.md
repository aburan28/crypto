# Report — Cosset–Robert `(3,3)` over `F_{p^6}`

Study `hecdlp_cosset_fp6_20261210`. Protocol v1. `[pcc:unverified]`.

## What was asked

PR #7649 found `#Jac[2](F_p)=2` on every named isotropic model, so
Cosset–Robert over `F_p` is blocked. PR #7651 predicted the 2-torsion
field is `F_{p^6}`. PR #7657 showed `25 ∤ #Jac(F_{p^4})` on `p=11`
`(3,4)`. This census asks whether the level-2 theta gate opens over
`F_{p^6}` and whether the order-9 kernel is Galois-stable for descent
of a `(3,3)` image.

## Outcome

H-enum, H-pos, H-neg, H-formula, H-theta2, H-kernel, and H-gal hold.
Every named model (isotropic and symplectic) has 15 `F_{p^6}` Richelot
splittings: `#Jac[2](F_{p^6})=16`. The `F_p` gate stays closed
(`jac2_fp=2`). H-img was not attempted: odd `(ℓ,ℓ)` in dimension 2 is
unimplemented (`isogeny_algos/docs/SURVEY.md`).

Receipt `receipts/cosset_fp6.json`
(`409e16db082651d11fe4cc8298b918769ecf9f132427dec1f596ab8a1b6225d1`).

Honda–Tate split still holds.

## Visual

`figures/cosset_fp6.svg` — `n_split` (green at 15); dashed line at 15.
`REPORT.pdf` carries the same table.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: PR #7649 RESULTS, PR #7651 type `2+3` / `k=6`, PR #7641
`F_{p^6}` Richelot, `isogeny_algos/docs/SURVEY.md`.

[pcc:unverified]
