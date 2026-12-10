# Report — Cosset–Robert `(3,3)` gate on isotropic `Jac[3]` models

Study `hecdlp_cosset_33_20261210`. Protocol v1. `[pcc:unverified]`.

## What was asked

PR #7648 recorded isotropic `Jac[3](F_p)` of order 9 on `p=11`
`(t,s)=(−3,4)` and `(3,4)`, and `p=13` `(1,6)`, with symplectic
controls `p=13` `(−1,14)` and `(5,26)`. This census asks whether those
isotropic models have `#Jac[2](F_p)=16` (the rational level-2 theta
structure Cosset–Robert / Bruin–Flynn–Testa need over `F_p`). Authorized
toy primes `p ∈ {5,7,11,13}` only; named models only.

## Outcome

H-enum, H-kernel, H-neg, and H-pos hold. H-theta2 is false. H-img was
not attempted.

Every isotropic target and both symplectic controls have `#Jac[2](F_p)=2`
(`F_2`-rank 1). The `F_p`-rational theta-null route is closed on these
models. Honda–Tate split still holds.

Receipt `receipts/cosset.json`
(`36a5429b5515c8b8bf2264ad1f84e72a2b73b3bb117655756f7e9220e431bfd1`).

Obstruction recorded in
`problems/cosset-robert-theta2-split-quintics.md`.

## Visual

`figures/cosset_gate.svg` — `#Jac[3]` (tan) versus `#Jac[2]` (blue)
per named model; the dashed green line is `#Jac[2]=16`. `REPORT.pdf`
carries the same table.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: isotropy `RESULTS.md` (PR #7648),
`isogeny_algos/docs/SURVEY.md`,
`problems/smith-kernel-isogeny-class-walk.md` (left open).

[pcc:unverified]
