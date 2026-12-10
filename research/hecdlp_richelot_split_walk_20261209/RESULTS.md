# Results — Richelot walk inside split genus-2 classes

Protocol v1, seeds in `seeds.json`. Producer walk; second run byte-matched
`receipts/walk.json` (`e8d2d8680a085e272d423fe9ebdf0a99095c8a989e046e78694dad664e0b8929`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-L image `(t,s)` equals source | 0 mismatches at `p=5,7,11,13` |
| H-E recovered cubics vs source traces | 0 mismatches (when cubics exist) |
| H-neg simple quintic at `p=5` | miss (never `Δ=0`) |
| H-pos even-sextic `Δ=0` at `p=11` | 13 of 80 scanned models |
| Replay | `walk.json` byte-identical on a second process |

## Frozen walk (lex-first = A, lex-last = B)

No-witness counts match the census remainders (`14, 20, 30, 43`).

| p | no-witness classes | hit A | hit B | A/A disagree | start with 0 `F_p` splittings (A) |
|---:|---:|---:|---:|---:|---:|
| 5 | 14 | 2 | 1 | 1 | 12 |
| 7 | 20 | 0 | 0 | 0 | 20 |
| 11 | 30 | 0 | 0 | 0 | 30 |
| 13 | 43 | 1 | 1 | 0 | 42 |

Every miss has `nodes = 1` and `start_splittings = 0`: the start quintic has
**no** `F_p`-rational quadratic splitting, so no Richelot step exists over
`F_p`. Hits are depth 0: the start already carries a `Δ=0` kernel.

H-walk (every no-witness class reached `Δ=0` from the lex-first quintic within
depth 8) is **false** at these primes. That does not unsplit the classes.

A/A disagrees once: `p=5`, `(t,s)=(0,-6)` — lex-first has one `Δ=0` kernel,
lex-last has none. Factorisation of `f` is a model property, not a Honda–Tate
invariant, so two quintics in one class need not share an `F_p`-kernel.

Holdout `p=13`, `(t,s)=(12,62)` is a hit on both arms (bounds were not tuned
on it).

## Extra scan (post-protocol, bounds unchanged)

Every odd quintic in each no-witness class, asking only whether some model
already has a `Δ=0` kernel:

| p | classes with a `Δ=0` quintic | such models |
|---:|---:|---:|
| 5 | 2 | 15 |
| 7 | 0 | 0 |
| 11 | 0 | 0 |
| 13 | 1 | 39 |

Same three classes as the lex-first hits. The other `12+20+30+42` no-witness
split classes contain **no** odd quintic with an `F_p`-rational product
kernel. Their Honda–Tate product isogeny is not a rational `(2,2)` visible
on this odd-quintic locus.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not close `problems/smith-kernel-isogeny-class-walk.md`.
- Does not claim the product isogeny is absent: only that bounded
  `F_p`-Richelot on odd quintics did not exhibit it, except on three classes.

## Next discriminating step

An odd-degree `F_p`-isogeny (or a walk through even-sextic models that are
*not* in the `(A,B,C)` box, or a quadratic extension of the 2-torsion) from
a no-`Δ=0` split class to an explicit `E1 × E2`. Gluing
(`isogeny_algos::genus2::glue`) in the reverse direction is the other
constructive check.

[pcc:unverified]
