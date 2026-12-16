# Results — Weil isotropy of `Jac[3](F_p)` on rank-2 split models

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/iso.json`
(`e52933cb0d2097b228138a6f11f3d55b4bf17c0717600953b12b2cc1451bf22e`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-enum enumerated `#Jac(F_p)` equals Weil `w.jac` | holds on every scanned model (stop condition never fired) |
| H-neg rank-1 lex-first at `p=5` is isotropic of order 3 | holds |
| H-pos lex-first `p=11`, `(-3,4)` is isotropic (Galois) | holds |
| H-gal `3 ∤ (p−1)` forces isotropy | holds at `p=5,11` |
| H-AA arm A vs arm B on rank-2 isotropy | holds at `p=5,7,13`; false at `p=11` (lex-last of `(-3,4)` is not rank 2) |
| H-iso every lex-first rank-2 model isotropic | false (`p=13` misses) |

## Frozen census (arm A = lex-first quintic)

Target = split odd-quintic class with **no** even-sextic `(t,s)` and **no**
`F_p` `Δ=0` quintic (`12, 20, 30, 42`).

| p | target | rank2 | iso | miss | extra rank2 / iso | extra models | μ₃ in F_p | H-iso |
|---:|---:|---:|---:|---:|:--|---:|:--|:--|
| 5 | 12 | 0 | 0 | 0 | 0 / 0 | 320 | no | true (vacuous) |
| 7 | 20 | 0 | 0 | 0 | 2 / 0 | 1806 | yes | true (vacuous) |
| 11 | 30 | 1 | 1 | 0 | 2 / 2 | 16500 | no | true |
| 13 | 42 | 2 | 0 | 2 | 8 / 1 | 35412 | yes | false |

Lex-first rank-2 classes:

| p | (t,s) | #Jac | #Jac[3] | defined independent pairs | non-1 pairs | isotropic |
|---:|:--|---:|---:|---:|---:|:--|
| 11 | (−3, 4) | 162 | 9 | 12 | 12 (raw Miller; Galois forces `e_3=1`) | yes |
| 13 | (−1, 14) | 198 | 9 | 24 | 16 | no |
| 13 | (5, 26) | 126 | 9 | 24 | 18 | no |

Extra scan (squarefree odd quintics in target classes):

- `p=7` rank-2 classes `(1,−6)`, `(3,10)` — none isotropic.
- `p=11` rank-2 classes `(−3,4)`, `(3,4)` — both isotropic (Galois). Lex-first of `(3,4)` is rank 1.
- `p=13` rank-2 classes `(−5,12)`, `(−3,22)`, `(−1,−4)`, `(−1,14)`, `(1,6)`, `(3,−2)`, `(3,16)`, `(5,26)`. Extra isotropic: `(1,6)` only. Lex-first of `(1,6)` is rank 1.

Holdout `p=13`, `(t,s)=(11,54)` is rank 0 on the lex-first model
(enumeration was not restricted using it).

A miss of H-iso on a rank-2 model means `Jac[3](F_p)` is not an
`F_p`-rational maximal isotropic subgroup, so it is not an
`F_p`-rational `(3,3)` kernel. Combined with PR #7641 (no Galois-stable
`(2,2)`) and PR #7645 (rank 2 rare), the Honda–Tate product isogeny on
these lex-first models is not an `F_p`-rational `(2,2)` or `(3,3)`
from the torsion counted here.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not close `problems/smith-kernel-isogeny-class-walk.md`.
- Does not construct a Cosset–Robert image, even on the `p=11` hit.
- Does not claim the Honda–Tate product isogeny is absent.
- Extra isotropic model `p=13`, `(1,6)` is not a lex-first H-iso hit.

## Next discriminating step

Cosset–Robert / Smith `(3,3)` evaluation on models where isotropy
holds (`p=11` lex-first `(−3,4)`, extra `(3,4)`; extra `p=13` `(1,6)`),
or an `F_p`-rational `(5,5)` kernel on the symplectic `p=13` lex-first
rank-2 models, from a no-`Δ=0` split class to an explicit `E1 × E2`.

[pcc:unverified]
