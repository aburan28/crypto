# Report — 2-torsion field of isotropic `Jac[3]` models

Study `hecdlp_theta2_ext_20261210`. Protocol v1. `[pcc:unverified]`.

## What was asked

PR #7649 recorded `#Jac[2](F_p)=2` on the isotropic models, so
Cosset–Robert over `F_p` is blocked. This census asks the 2-torsion
field degree `k` of those odd quintics, whether a level-2 theta
structure is predicted over `F_{p^2}` or only over `F_{p^k}`, and
whether `5` divides `#Jac(F_p)` on the panel. Authorized toy primes;
named models only.

## Outcome

H-enum, H-kernel, H-neg, H-pos, H-formula, and H-k hold. H-fp2 is
false. H-5 holds on one isotropic target. H-img was not attempted.

Every named model (three isotropic, two symplectic controls) is type
`2+3` with `k=6`. Predicted `#Jac[2]` is 2, 4, 8, 16 at
`F_p`, `F_{p^2}`, `F_{p^3}`, `F_{p^6}`. The `d=1` prediction matches
the enumerated `jac2=2`. `p=11` `(3,4)` has `#Jac=90`, so `5 | #Jac`.

Receipt `receipts/theta2_ext.json`
(`3cb06d6e9e31a722f7743837e4e514dfe9980028d3c73280be2f2c5e165d32b9`).

Honda–Tate split still holds. Cosset–Robert evaluation is not in this
bound.

## Visual

`figures/theta2_ext.svg` — predicted `#Jac[2]` at `F_p` (tan),
`F_{p^2}` (blue), `F_{p^k}` (orange); dashed green line at 16.
`REPORT.pdf` carries the same table.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: Cosset `RESULTS.md` (PR #7649),
`isogeny_algos/docs/SURVEY.md`,
`problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
