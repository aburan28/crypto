# Results — `Jac[5](F_p)` on `p=11` `(3,4)`

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/jac5.json`
(`f1d4ef6b44f2103b929b132dfd09653c7de277c473779de6188cd34364bda69c`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-enum enumerated `#Jac(F_p)` equals Weil `w.jac` | holds on every named model |
| H-pos target `5 | #Jac` and `#Jac[5] ≥ 5`, `μ_5 ⊂ F_p` | holds (`jac5=5`, `5 | 10`) |
| H-neg named controls with `5 ∤ #Jac` have `#Jac[5]=1` | holds on all four |
| H-rank2 target `#Jac[5]=25` | false (`jac5=5`, rank 1) |
| H-iso target isotropic for `e_5` | true (vacuous: rank ≤ 1) |
| H-kernel rank 2 and isotropic | false |
| H-mu5 `5 | (p−1)` on the target | holds |
| H-img `(5,5)` image is `E1 × E2` | not attempted |

## Frozen census (arm A)

| p | (t,s) | role | #Jac | jac3 | jac5 | rank5 | iso5 | 5\|#Jac |
|---:|:--|:--|---:|---:|---:|---:|:--|:--|
| 11 | (3, 4) | isotropic-target | 90 | 9 | **5** | 1 | vacuous | yes |
| 11 | (−3, 4) | isotropic-control | 162 | 9 | 1 | 0 | vacuous | no |
| 13 | (1, 6) | isotropic-control | 162 | 9 | 1 | 0 | vacuous | no |
| 13 | (−1, 14) | symplectic-control | 198 | 9 | 1 | 0 | vacuous | no |
| 13 | (5, 26) | symplectic-control | 126 | 9 | 1 | 0 | vacuous | no |

Cells are exhaustive; the PRNG is unused.

A miss of H-rank2 means there is no `F_p`-rational `(5,5)` kernel on
this target: `Jac[5](F_p)` is cyclic of order 5. Honda–Tate split is
not contradicted.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not construct a `(5,5)` or `(3,3)` image.
- Does not enumerate `Jac[5]` over `F_{p^2}` or `F_{p^4}`.
- Vacuous H-iso is not a kernel.

## Next discriminating step

`Jac[5]` rank over `F_{p^2}` on `p=11` `(3,4)` (`#Jac(F_{p^2})` is
enumerable at this size), or Cosset–Robert `(3,3)` over `F_{p^6}`
with Galois descent of the image. Named obstruction:
`problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
