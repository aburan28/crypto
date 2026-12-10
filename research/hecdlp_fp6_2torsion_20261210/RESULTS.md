# Results — Richelot over `F_{p^6}` on no-`Δ=0` split classes

Protocol v1, seeds in `seeds.json`. Producer run; second process byte-matched
`receipts/fp6.json`
(`49e98fec83e5ca19cf00b2adbd8d4735c53fffc6a0b600d480cd8d295378a2a2`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-E `F_p` cubics from Galois-stable `Δ=0` | 0 mismatches (no Galois-stable `Δ=0` on targets) |
| H-neg simple quintic at `p=5` has no Galois-stable `Δ=0` | holds |
| H-pos even-sextic Galois-stable `Δ=0` at `p=11` | holds |
| H-AA arm A vs arm B hit sets | false at `p=7` and `p=13` (model-dependent `Δ=0`) |
| Replay | `fp6.json` byte-identical on a second process |

## Frozen walk (arm A = lex-first quintic, arm B = lex-last)

Target = split odd-quintic class with **no** even-sextic `(t,s)` and **no**
`F_p` `Δ=0` quintic (`12, 20, 30, 42`). Every lex-first target model is
type `2+3` over `F_{p^2}`.

| p | target | `F_{p^6}` `Δ=0` | Galois-stable | `F_p` cubics | miss | type `2+3` | extra `Δ=0` classes / models |
|---:|---:|---:|---:|---:|---:|---:|:--|
| 5 | 12 | 0 | 0 | 0 | 12 | 12 | 0 / 0 |
| 7 | 20 | 1 | 0 | 0 | 19 | 20 | 4 / 84 |
| 11 | 30 | 0 | 0 | 0 | 30 | 30 | 0 / 0 |
| 13 | 42 | 0 | 0 | 0 | 42 | 42 | 6 / 468 |

H-fp6 is **false**. Lex-first models have a `Δ=0` kernel only at `p=7`
on class `(t,s)=(-1,-6)`, and that kernel is **not** Galois-stable.
Extra scan finds more `Δ=0` models (`84` at `p=7`, `468` at `p=13`) in
`4` and `6` classes, still `0` Galois-stable. Arm B disagrees with arm
A at `p=7` (`(3,10)` vs `(-1,-6)`) and at `p=13` (arm B hits `(3,16)`).

A `Δ=0` kernel over `F_{p^6}` therefore occurs, but only as a
model-dependent, Galois-unstable splitting: it does not descend to an
`F_p`-rational `(2,2)` on these classes.

Holdout `p=13`, `(t,s)=(11,54)` is a miss on the lex-first model
(enumeration was not restricted using it).

A miss does not unsplit the classes. It says the product isogeny is not
a Galois-stable `(2,2)` from `F_{p^6}`-rational 2-torsion on these
models. The even-sextic positive control still has a Galois-stable
`Δ=0` kernel.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not close `problems/smith-kernel-isogeny-class-walk.md`.
- Does not claim the product isogeny is absent: only that a Galois-stable
  Richelot kernel from 2-torsion over `F_p`, `F_{p^2}`, and `F_{p^6}`
  did not exhibit it on the target classes.

## Next discriminating step

An odd-degree `F_p`-isogeny from a no-`Δ=0` split class to an explicit
`E1 × E2`.

[pcc:unverified]
