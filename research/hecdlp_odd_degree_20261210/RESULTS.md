# Results — `F_p` 3-torsion on no-`Δ=0` split classes

Protocol v1, seeds in `seeds.json`. Producer run; receipt
`receipts/odd.json`
(`f372547d4741f2c417653ca82f9649ec00b7fc2d8b781da16256e43253d28e26`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-enum enumerated `#Jac(F_p)` equals Weil `w.jac` | holds on every scanned model (stop condition never fired) |
| H-neg simple quintic at `p=5` enumerates `#Jac` | holds |
| H-pos odd quintic in an even-sextic class at `p=11` has `H-any` | holds |
| H-AA arm A vs arm B | holds at `p=5`; false at `p=7`, `p=11`, `p=13` |

## Frozen census (arm A = lex-first quintic)

Target = split odd-quintic class with **no** even-sextic `(t,s)` and **no**
`F_p` `Δ=0` quintic (`12, 20, 30, 42`).

| p | target | H-3eq | H-any | H-rank2 | miss H-3eq | extra H-3eq / models | extra rank2 |
|---:|---:|---:|---:|---:|---:|:--|---:|
| 5 | 12 | 10 | 10 | 0 | 2 | 10 / 320 | 0 |
| 7 | 20 | 15 | 16 | 0 | 5 | 17 / 1806 | 2 |
| 11 | 30 | 25 | 25 | 1 | 5 | 26 / 16500 | 2 |
| 13 | 42 | 33 | 36 | 2 | 9 | 38 / 35412 | 8 |

H-3eq, H-any, and H-rank2 are **false**. Arm A `F_3`-rank of `Jac[3](F_p)`:

| p | rank 0 | rank 1 | rank 2 |
|---:|---:|---:|---:|
| 5 | 6 | 6 | 0 |
| 7 | 9 | 11 | 0 |
| 11 | 12 | 17 | 1 |
| 13 | 20 | 20 | 2 |

Lex-first rank-2 classes: `p=11` `(t,s)=(-3,4)`; `p=13` `(-1,14)` and
`(5,26)`. Extra scan finds rank-2 models in 0, 2, 2, 8 classes at
`p=5,7,11,13`. Rank 2 is model-dependent (H-AA false at `p=7,11,13`).

A miss of H-rank2 means there is no `F_p`-rational 2-dimensional
subgroup of `Jac[3]`, so no `F_p`-rational `(3,3)` kernel on that
model. Combined with PR #7641 (no Galois-stable `(2,2)`), the
Honda–Tate product isogeny on these classes is not an `F_p`-rational
`(2,2)` or `(3,3)` from the 2-torsion / 3-torsion counted here.

H-3eq misses (lex `#Jac[3]` ≠ lex `#E1[3]·#E2[3]`) occur at every `p`.
Some of those still lie in the product set (`H-any`): 1 class at `p=7`,
3 at `p=13`. The rest are not the 3-torsion of any `F_p` product of
those traces; every `F_p`-isogeny to such a product has degree
divisible by 3.

Holdout `p=13`, `(t,s)=(11,54)` is an H-3eq miss on the lex-first
model (enumeration was not restricted using it).

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not close `problems/smith-kernel-isogeny-class-walk.md`.
- Rank 2 is not an isotropic kernel and is not a Cosset–Robert image.
- Does not claim the Honda–Tate product isogeny is absent.

## Next discriminating step

Cosset–Robert / Smith `(3,3)` on the few rank-2 models, or an
`F_p`-rational `(5,5)` kernel, from a no-`Δ=0` split class to an
explicit `E1 × E2`.

[pcc:unverified]
