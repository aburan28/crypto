# Report — Weil isotropy of `Jac[3](F_p)` on rank-2 split models

Study `hecdlp_33_rank2_20261210`. Protocol v1. `[pcc:unverified]`.

## What was asked

PR #7645 recorded three lex-first no-`Δ=0` split odd quintics with
`F_3`-rank of `Jac[3](F_p)` equal to 2: `p=11`, `(t,s)=(-3,4)`;
`p=13`, `(-1,14)` and `(5,26)`. This census asks whether that plane is
isotropic for the Weil pairing `e_3` (a candidate `F_p`-rational
`(3,3)` kernel) or symplectic (not a kernel). Authorized toy primes
`p ∈ {5,7,11,13}` only.

## Outcome

H-enum, H-neg, H-pos, and H-gal hold. H-iso is false on the lex-first
panel. H-AA is false at `p=11`.

Arm A (lex-first): rank-2 hits `0/12, 0/20, 1/30, 2/42`; isotropic
rank-2 hits `0/12, 0/20, 1/30, 0/42`. The two `p=13` lex-first rank-2
models have non-trivial `e_3` (16 and 18 of 24 independent pairs).
They are not `F_p`-rational `(3,3)` kernels. The `p=11` rank-2 model
is isotropic because `μ_3 ∩ F_{11} = {1}`.

Receipt `receipts/iso.json`
(`e52933cb0d2097b228138a6f11f3d55b4bf17c0717600953b12b2cc1451bf22e`).

Honda–Tate split still holds. Cosset–Robert evaluation is not in this
bound. An extra scan finds one non-lex-first isotropic rank-2 model in
class `p=13`, `(t,s)=(1,6)` (lex-first of that class is rank 1).

## Visual

`figures/iso_hits.svg` — target class counts (tan) versus rank ≥ 2
(blue) and isotropic `e_3` (green). `REPORT.pdf` carries the same
table.

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: odd-degree `RESULTS.md` (PR #7645),
`problems/smith-kernel-isogeny-class-walk.md` (left open),
L06 odd-`ℓ` census.

[pcc:unverified]
