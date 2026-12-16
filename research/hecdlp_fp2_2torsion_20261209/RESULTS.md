# Results — Richelot over `F_{p^2}` on no-`Δ=0` split classes

Protocol v1, seeds in `seeds.json`. Producer run; second process byte-matched
`receipts/fp2.json`
(`854f04405c06f86184da91dfc204ef4c3f51023715a0bc533a5dbc1cddd717e1`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-E `F_p` cubics from Galois-stable `Δ=0` | 0 mismatches (no such cubics on targets) |
| H-neg simple quintic at `p=5` has no Galois-stable `Δ=0` | holds |
| H-pos even-sextic Galois-stable `Δ=0` at `p=11` | holds |
| H-AA arm A vs arm B hit sets | equal at every `p` |
| Replay | `fp2.json` byte-identical on a second process |

## Frozen walk (arm A = lex-first quintic, arm B = lex-last)

Target = split odd-quintic class with **no** even-sextic `(t,s)` and **no**
`F_p` `Δ=0` quintic (`12, 20, 30, 42`).

| p | target | `F_{p^2}` `Δ=0` | Galois-stable | `F_p` cubics | miss | no splitting | extra `Δ=0` classes / models |
|---:|---:|---:|---:|---:|---:|---:|:--|
| 5 | 12 | 0 | 0 | 0 | 12 | 12 | 0 / 0 |
| 7 | 20 | 0 | 0 | 0 | 20 | 20 | 0 / 0 |
| 11 | 30 | 0 | 0 | 0 | 30 | 30 | 0 / 0 |
| 13 | 42 | 0 | 0 | 0 | 42 | 42 | 0 / 0 |

H-fp2 is **false**. Lex-first and lex-last models have no complete
`F_{p^2}` quadratic splitting (`f = G1 G2 G3` with `deg Gi ≤ 2`). The
extra scan of every quintic in those classes also found `0` models with
an `F_{p^2}` `Δ=0` kernel.

A representative `p=5` target `(t,s)=(-5,14)` has two affine `F_{p^2}`
roots and an irreducible cubic remainder (type `2+3`): the `F_p`-quadratic
splits over `F_{p^2}`, the cubic does not, so three `F_{p^2}`-rational
quadratics never appear.

Holdout `p=13`, `(t,s)=(11,54)` is a miss (enumeration was not restricted
using it).

A miss does not unsplit the classes. It says the product isogeny is not
an `F_{p^2}`-rational `(2,2)` on these models. The even-sextic positive
control still has a Galois-stable `Δ=0` kernel, as on `F_p`.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not close `problems/smith-kernel-isogeny-class-walk.md`.
- Does not claim the product isogeny is absent: only that Richelot from
  `F_{p^2}`-rational 2-torsion did not exhibit it on the target classes.
  The cubic factor's roots live in a degree-3 extension of `F_{p^2}`.

## Next discriminating step

An odd-degree `F_p`-isogeny, or a `(2,2)` whose kernel uses 2-torsion
over `F_{p^6}` (roots of the residual cubic), from a no-`Δ=0` split
class to an explicit `E1 × E2`.

[pcc:unverified]
