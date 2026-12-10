# Report — `Jac[5](F_{p^2})` on `p=11` `(3,4)`

Study `hecdlp_jac5_fp2_20261210`. Protocol v1. `[pcc:unverified]`.

## What was asked

PR #7654 recorded `Jac[5](F_p)` of order 5 (rank 1) on isotropic
`p=11` `(3,4)`. This census asks whether `Jac[5](F_{p^2})` has
`F_5`-rank 2 (an `F_{p^2}`-rational `(5,5)` kernel). Authorized toy
primes; named models only.

## Outcome

H-enum, H-pos, H-neg, and H-mu5 hold. H-val25 is false (`25 ∤ 14580`).
H-rank2 is false: `#Jac[5](F_{p^2})=5` (rank 1). H-iso is vacuously
true at rank ≤ 1. H-kernel is false. H-img was not attempted.

The holdout `p=13` `(5,26)` is the only named model with
`5 ∤ #Jac(F_{p^2})`; it has `#Jac[5]=1`. The other three controls
gain a cyclic order-5 subgroup over `F_{p^2}` (rank 1, not 2).

Receipt `receipts/jac5_fp2.json`
(`c560d321c125c8aaa81a48ca11dfa5188e6e2d2c1a07f3c6346fc17a1d9d543a`).

Honda–Tate split still holds. Odd `(5,5)` evaluation is not in this
bound.

## Visual

`figures/jac5_fp2.svg` — `#Jac[5](F_{p^2})` (blue); dashed green line
at 25. `REPORT.pdf` carries the same table.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: PR #7654 RESULTS, `isogeny_algos/docs/SURVEY.md`,
Honda–Tate `#E(F_{p^2}) = p^2+1-(t^2-2p)`.

[pcc:unverified]
