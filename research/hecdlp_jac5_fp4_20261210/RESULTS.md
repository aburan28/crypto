# Results — `#Jac(F_{p^4})` 5-valuation on `p=11` `(3,4)`

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/jac5_fp4.json`
(`7fc1d883381b98167db7c10b70d5913ec95ae9ebf92fef4b3d66e9a4d0fb71c8`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-enum `k=1` Weil `#Jac(F_p)` and `k=2` PR #7656 `#Jac(F_{p^2})` | holds on every named model |
| H-pos target `5 \| #Jac(F_{p^4})` and `μ_5 ⊂ F_{p^4}` | holds (`216133920 = 5 · 43226784`) |
| H-neg named controls with `5 ∤ #Jac(F_{p^4})` stay 5-free | holds (only `p=13` `(5,26)`) |
| H-val25 target `25 \| #Jac(F_{p^4})` | false (`v_5 = 1`) |
| H-rank2 target admits `F_5`-rank 2 over `F_{p^4}` | false (necessary condition fails; not enumerated) |
| H-iso target isotropic for `e_5` | true (vacuous: rank ≤ 1) |
| H-kernel rank 2 and isotropic | false |
| H-mu5 `5 \| (p^4−1)` on the target | holds |
| H-img `(5,5)` image is `E1 × E2` | not attempted |

## Frozen census (arm A)

| p | (t,s) | role | t1,t2 | #Jac(F_p) | #Jac(F_{p^2}) | #Jac(F_{p^4}) | v_5(E1) | v_5(E2) | v_5(Jac) | 25\|#Jac |
|---:|:--|:--|---:|---:|---:|---:|---:|---:|---:|:--|
| 11 | (3, 4) | isotropic-target | 6, −3 | 90 | 14580 | **216133920** | 0 | 1 | **1** | no |
| 11 | (−3, 4) | isotropic-control | 3, −6 | 162 | 14580 | 216133920 | 1 | 0 | 1 | no |
| 13 | (1, 6) | isotropic-control | 5, −4 | 162 | 30780 | 832291200 | 0 | 2 | 2 | yes |
| 13 | (−1, 14) | symplectic-control | 3, −4 | 198 | 33660 | 823996800 | 0 | 2 | 2 | yes |
| 13 | (5, 26) | symplectic-control | 5, 0 | 126 | 33516 | 815645376 | 0 | 0 | 0 | no |

Cells are exhaustive; the PRNG is unused. Recurrence `#Jac(F_p)` and
`#Jac(F_{p^2})` match Weil / PR #7656 on every row. Target
`#E1(F_{p^4})=14688`, `#E2(F_{p^4})=14715`.

A miss of H-val25 means there is no `F_{p^4}`-rational `(5,5)` kernel
on this target: `25 ∤ #Jac(F_{p^4})`, so `F_5`-rank ≤ 1. Honda–Tate
split is not contradicted. Two `p=13` controls have `v_5=2` from
`25 \| #E2(F_{p^4})`; that is a group-order possibility, not an
enumerated kernel, and not the named target.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not construct a `(5,5)` or `(3,3)` image.
- Does not enumerate `Jac[5]` over `F_{p^4}` (`q^3` is out of bound).
- Vacuous H-iso is not a kernel.
- `v_5=2` on two `p=13` controls is not a confirmed rank-2 kernel.

## Next discriminating step

Cosset–Robert `(3,3)` over `F_{p^6}` with Galois descent of the image,
on the named isotropic models (2-torsion field is `F_{p^6}`, type
`2+3`). Named obstruction:
`problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
