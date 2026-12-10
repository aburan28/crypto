# Results — 2-torsion field of isotropic `Jac[3]` models

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/theta2_ext.json`
(`3cb06d6e9e31a722f7743837e4e514dfe9980028d3c73280be2f2c5e165d32b9`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-enum enumerated `#Jac(F_p)` equals Weil `w.jac` | holds on every named model |
| H-kernel isotropic `Jac[3](F_p)` of rank 2 | holds on all three targets |
| H-pos lex-first `p=11`, `(−3,4)` isotropic of order 9 | holds |
| H-neg `p=13` `(−1,14)` and `(5,26)` remain symplectic | holds |
| H-formula `jac2_pred(1) = jac2_of` | holds on all five models |
| H-fp2 predicted `#Jac[2](F_{p^2})=16` | false (predicted 4 on every row) |
| H-k `k>1` and `jac2_pred(k)=16` | holds (`k=6` on every row) |
| H-5 `5` divides `#Jac(F_p)` on some isotropic target | holds (`p=11` `(3,4)`, `#Jac=90`) |
| H-img `(3,3)` image is `E1 × E2` | not attempted |

## Frozen census (arm A)

| p | (t,s) | role | type | k | #Jac | jac2 | pred `F_p` | `F_{p^2}` | `F_{p^3}` | `F_{p^6}` | 5\|#Jac |
|---:|:--|:--|:--|---:|---:|---:|---:|---:|---:|---:|:--|
| 11 | (−3, 4) | isotropic | 2+3 | 6 | 162 | 2 | 2 | 4 | 8 | 16 | no |
| 11 | (3, 4) | isotropic | 2+3 | 6 | 90 | 2 | 2 | 4 | 8 | 16 | yes |
| 13 | (1, 6) | isotropic | 2+3 | 6 | 162 | 2 | 2 | 4 | 8 | 16 | no |
| 13 | (−1, 14) | control | 2+3 | 6 | 198 | 2 | 2 | 4 | 8 | 16 | no |
| 13 | (5, 26) | control | 2+3 | 6 | 126 | 2 | 2 | 4 | 8 | 16 | no |

`t(d) = Σ gcd(n_i, d)`; `jac2_pred(d) = 2^{t(d)−1}`. Cells are exhaustive;
the PRNG is unused.

A miss of H-fp2 means there is no level-2 theta structure over `F_{p^2}`.
H-k says the structure is predicted over `F_{p^6}`, matching the
2-torsion field of a `2+3` quintic. Cosset–Robert formulae over that
extension remain unimplemented. Honda–Tate split is not contradicted.

H-5 on `p=11` `(3,4)` is an `F_p`-rational 5-torsion existence check
(`5 | 90`), not a `(5,5)` kernel and not an image.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not construct a `(3,3)` or `(5,5)` image.
- Does not enumerate `Jac[2](F_{p^6})` (the `d=k` figure is the
  factor-count formula, checked at `d=1` against `jac2_of`).
- Does not claim the Honda–Tate product isogeny is absent.

## Next discriminating step

`F_p`-rational `Jac[5]` rank / isotropy on `p=11` `(3,4)` (`#Jac=90`),
or an executable Cosset–Robert `(3,3)` over `F_{p^6}` with Galois
descent of the image. Named obstruction:
`problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
