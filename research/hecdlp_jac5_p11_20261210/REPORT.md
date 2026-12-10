# Report — `Jac[5](F_p)` on `p=11` `(3,4)`

Study `hecdlp_jac5_p11_20261210`. Protocol v1. `[pcc:unverified]`.

## What was asked

PR #7651 recorded `5 | #Jac=90` on isotropic `p=11` `(3,4)`. This
census asks whether `Jac[5](F_p)` has `F_5`-rank 2 and trivial Weil
pairing (a rational `(5,5)` kernel). Authorized toy primes; named
models only.

## Outcome

H-enum, H-pos, H-neg, and H-mu5 hold. H-rank2 is false: `#Jac[5]=5`
(rank 1). H-iso is vacuously true at rank ≤ 1. H-kernel is false.
H-img was not attempted.

Named controls with `5 ∤ #Jac` have `#Jac[5]=1`.

Receipt `receipts/jac5.json`
(`f1d4ef6b44f2103b929b132dfd09653c7de277c473779de6188cd34364bda69c`).

Honda–Tate split still holds. Odd `(5,5)` evaluation is not in this
bound.

## Visual

`figures/jac5.svg` — `#Jac[3]` (tan) and `#Jac[5]` (blue); dashed green
line at 25. `REPORT.pdf` carries the same table.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: PR #7651 RESULTS, `isogeny_algos/docs/SURVEY.md`,
PR #7648 Weil pairing for `Jac[3]`.

[pcc:unverified]
