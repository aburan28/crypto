# Results — Cosset–Robert `(3,3)` over `F_{p^6}`

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/cosset_fp6.json`
(`409e16db082651d11fe4cc8298b918769ecf9f132427dec1f596ab8a1b6225d1`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-enum Weil `#Jac(F_p)` equals enumerated `#Jac` | holds on every named model |
| H-pos isotropic targets `Jac[3](F_p)` order 9, rank 2, isotropic | holds |
| H-neg symplectic controls rank 2 and not isotropic | holds |
| H-formula `jac2_pred(6)=16` and `jac2_pred(1)=#Jac[2](F_p)` | holds (all type `2+3`, `k=6`) |
| H-theta2 15 `F_{p^6}` Richelot splittings on isotropic targets | holds |
| H-kernel `F_p`-rational isotropic kernel of order 9 | holds |
| H-gal that kernel is Galois-stable | holds (`F_p`-rational) |
| H-img `(3,3)` image is `E1 × E2` | not attempted |

## Frozen census (arm A)

| p | (t,s) | role | #Jac | jac3 | iso | jac2(F_p) | k | pred 16 | n_split | theta2 |
|---:|:--|:--|---:|---:|:--|---:|---:|:--|---:|:--|
| 11 | (−3, 4) | isotropic-target | 162 | 9 | yes | 2 | 6 | yes | **15** | yes |
| 11 | (3, 4) | isotropic-target | 90 | 9 | yes | 2 | 6 | yes | **15** | yes |
| 13 | (1, 6) | isotropic-target | 162 | 9 | yes | 2 | 6 | yes | **15** | yes |
| 13 | (−1, 14) | symplectic-control | 198 | 9 | no | 2 | 6 | yes | 15 | yes |
| 13 | (5, 26) | symplectic-control | 126 | 9 | no | 2 | 6 | yes | 15 | yes |

Cells are exhaustive; the PRNG is unused. The `F_p` Cosset gate from
PR #7649 stays closed (`#Jac[2](F_p)=2`). Over `F_{p^6}` the level-2
theta gate **opens**: 15 Richelot splittings, predicted `#Jac[2]=16`.
The order-9 isotropic kernel is already `F_p`-rational. Odd `(ℓ,ℓ)`
formulae remain unimplemented, so H-img was not attempted.

Honda–Tate split is not contradicted.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not construct a `(3,3)` image or a Gal-descended product
  polarisation.
- Does not check Gal-equivariance of a chosen theta basis over
  `F_{p^6}` (PR #7641 found no Gal-stable `Δ=0` `(2,2)` kernel).
- Opening the theta2 gate is not a discrete-log solver.

## Next discriminating step

An executable Cosset–Robert / Bruin–Flynn–Testa `(3,3)` over `F_{p^6}`
on one named isotropic model, with the image checked to be `E1 × E2`
or `Jac(C′)`, and whether that image descends to `F_p`. Named
obstruction: `problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
