# Report — `#Jac(F_{p^4})` 5-valuation on `p=11` `(3,4)`

Study `hecdlp_jac5_fp4_20261210`. Protocol v1. `[pcc:unverified]`.

## What was asked

PR #7656 recorded `Jac[5](F_{p^2})` of order 5 (rank 1) on isotropic
`p=11` `(3,4)`, with `25 ∤ 14580`. This census asks whether
`25` divides `#Jac(F_{p^4})` (necessary for an `F_{p^4}`-rational
`(5,5)` kernel). Enumeration is out of bound; the producer uses the
Honda–Tate trace recurrence. Authorized toy primes; named models only.

## Outcome

H-enum, H-pos, H-neg, and H-mu5 hold. H-val25 is false
(`#Jac(F_{p^4})=216133920`, `v_5=1`). H-rank2 is false. H-iso is
vacuously true at rank ≤ 1. H-kernel is false. H-img was not attempted.

The holdout `p=13` `(5,26)` is 5-free at `k=4`. Two other `p=13`
controls have `v_5=2` from `25 \| #E2(F_{p^4})`; that is not the
target and is not an enumerated kernel.

Receipt `receipts/jac5_fp4.json`
(`7fc1d883381b98167db7c10b70d5913ec95ae9ebf92fef4b3d66e9a4d0fb71c8`).

Honda–Tate split still holds. Odd `(5,5)` evaluation is not in this
bound.

## Visual

`figures/jac5_fp4.svg` — `v_5(#Jac(F_{p^4}))` (blue if `< 2`, green if
`≥ 2`); dashed green line at `v_5=2`. `REPORT.pdf` carries the same
table.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: PR #7656 RESULTS, Honda–Tate `#E(F_{p^k})=p^k+1-a_k` with
`a_0=2`, `a_1=t`, `a_k = t a_{k-1} − p a_{k-2}`.

[pcc:unverified]
