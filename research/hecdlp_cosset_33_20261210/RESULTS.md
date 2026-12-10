# Results — Cosset–Robert `(3,3)` gate on isotropic `Jac[3]` models

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/cosset.json`
(`36a5429b5515c8b8bf2264ad1f84e72a2b73b3bb117655756f7e9220e431bfd1`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-enum enumerated `#Jac(F_p)` equals Weil `w.jac` | holds on every named model |
| H-kernel isotropic `Jac[3](F_p)` of rank 2 (replay of PR #7648) | holds on all three targets |
| H-pos lex-first `p=11`, `(−3,4)` isotropic of order 9 | holds |
| H-neg `p=13` `(−1,14)` and `(5,26)` remain symplectic | holds; not passed to an image evaluation |
| H-theta2 `#Jac[2](F_p)=16` on every isotropic target | false (`jac2=2` on all three) |
| H-img `(3,3)` image is `E1 × E2` | not attempted (`h_img_attempted: false`) |

## Frozen gate (arm A)

| p | (t,s) | role | #Jac | #Jac[3] | r3 | iso | #Jac[2] | r2 | theta2 |
|---:|:--|:--|---:|---:|---:|:--|---:|---:|:--|
| 11 | (−3, 4) | isotropic | 162 | 9 | 2 | yes | 2 | 1 | no |
| 11 | (3, 4) | isotropic | 90 | 9 | 2 | yes | 2 | 1 | no |
| 13 | (1, 6) | isotropic | 162 | 9 | 2 | yes | 2 | 1 | no |
| 13 | (−1, 14) | symplectic-control | 198 | 9 | 2 | no | 2 | 1 | no |
| 13 | (5, 26) | symplectic-control | 126 | 9 | 2 | no | 2 | 1 | no |

`#Jac[2]` is in `{1,2,4,8,16}` on every row (stop condition never
fired). Cells are exhaustive on the named models; the PRNG is unused.

A miss of H-theta2 means the `F_p`-rational Cosset–Robert / BFT route
that starts from a level-2 theta structure is closed on these models.
It does not say a `(3,3)` over an extension is absent, and it does not
contradict Honda–Tate.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not close `problems/smith-kernel-isogeny-class-walk.md`.
- Does not construct a `(3,3)` image.
- Does not claim the Honda–Tate product isogeny is absent.

## Next discriminating step

Theta structure over the extension where `Jac[2]` splits, then Galois
descent of a `(3,3)` image; or an `F_p`-rational `(5,5)` kernel on the
symplectic `p=13` lex-first rank-2 models. Named obstruction:
`problems/cosset-robert-theta2-split-quintics.md`.

[pcc:unverified]
