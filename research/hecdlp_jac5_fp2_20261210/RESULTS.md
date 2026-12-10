# Results — `Jac[5](F_{p^2})` on `p=11` `(3,4)`

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/jac5_fp2.json`
(`c560d321c125c8aaa81a48ca11dfa5188e6e2d2c1a07f3c6346fc17a1d9d543a`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-enum enumerated `#Jac(F_{p^2})` equals Honda–Tate product | holds on every named model |
| H-pos target `5 | #Jac(F_{p^2})` and `#Jac[5] ≥ 5`, `μ_5 ⊂ F_{p^2}` | holds (`jac5=5`, `5 | 120`) |
| H-neg named controls with `5 ∤ #Jac(F_{p^2})` have `#Jac[5]=1` | holds (only `p=13` `(5,26)`) |
| H-val25 target `25 | #Jac(F_{p^2})` | false (`14580 = 5 · 2916`) |
| H-rank2 target `#Jac[5]=25` | false (`jac5=5`, rank 1) |
| H-iso target isotropic for `e_5` | true (vacuous: rank ≤ 1) |
| H-kernel rank 2 and isotropic | false |
| H-mu5 `5 | (p^2−1)` on the target | holds |
| H-img `(5,5)` image is `E1 × E2` | not attempted |

## Frozen census (arm A)

| p | (t,s) | role | t1,t2 | #Jac(F_p) | #Jac(F_{p^2}) | jac5 | rank5 | 25\|#Jac | 5\|#Jac |
|---:|:--|:--|---:|---:|---:|---:|---:|:--|:--|
| 11 | (3, 4) | isotropic-target | 6, −3 | 90 | **14580** | **5** | 1 | no | yes |
| 11 | (−3, 4) | isotropic-control | 3, −6 | 162 | 14580 | 5 | 1 | no | yes |
| 13 | (1, 6) | isotropic-control | 5, −4 | 162 | 30780 | 5 | 1 | no | yes |
| 13 | (−1, 14) | symplectic-control | 3, −4 | 198 | 33660 | 5 | 1 | no | yes |
| 13 | (5, 26) | symplectic-control | 5, 0 | 126 | 33516 | 1 | 0 | no | no |

Cells are exhaustive; the PRNG is unused. Enumerated `#Jac(F_{p^2})`
matches the Honda–Tate product on every row.

A miss of H-rank2 means there is no `F_{p^2}`-rational `(5,5)` kernel
on this target: `Jac[5](F_{p^2})` is cyclic of order 5. Honda–Tate
split is not contradicted.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not construct a `(5,5)` or `(3,3)` image.
- Does not enumerate `Jac[5]` over `F_{p^4}` (`q^3` is out of bound).
- Vacuous H-iso is not a kernel.

## Next discriminating step

`#Jac(F_{p^4})` 5-valuation from Weil traces on `p=11` `(3,4)` (not
enumerable at this `q`), or Cosset–Robert `(3,3)` over `F_{p^6}` with
Galois descent of the image. Named obstruction:
`problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
