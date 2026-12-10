# Results — HLP glue into no-`Δ=0` split classes

Protocol v1, seeds in `seeds.json`. Producer run; second process byte-matched
`receipts/glue.json`
(`210196813706017ef6921937d874a238c38b644feff54023747e72e84803444a`).
`[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H-L glued `(t,s)` traces equal the two cubics | 0 mismatches at `p=5,7,11,13` |
| H-neg simple quintic `(t,s)` at `p=5` | unhit |
| H-pos even-sextic `(t,s)` hit at `p=11` | yes (`6` even-sextic keys) |
| H-AA arm A vs arm B hit sets | equal at every `p` |
| Replay | `glue.json` byte-identical on a second process |

## Frozen glue (arm A = lex-increasing triples, arm B = decreasing)

Target = split odd-quintic class with **no** even-sextic `(t,s)` and **no**
`Δ=0` quintic. Counts match the census remainders minus the three `Δ=0`
classes from PR #7619 (`12, 20, 30, 42`).

| p | target | glue hits on target | miss | even-sextic keys hit | unique models | accepted glues |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 12 | 0 | 12 | 2 | 16 | 400 |
| 7 | 20 | 0 | 20 | 5 | 40 | 5880 |
| 11 | 30 | 0 | 30 | 6 | 1200 | 145200 |
| 13 | 42 | 0 | 42 | 9 | 880 | 446160 |

H-glue (every target class is hit) is **false** at these primes. Every
accepted glue has `has_even_sextic_translate` true: the HLP image of two
`F_p`-rational full-2-torsion elliptic curves lands in the even-sextic
box (up to `x`-translate), not on the no-`Δ=0` odd-quintic locus.

Holdout `p=13`, `(t,s)=(11,54)` is a miss (enumeration was not restricted
using it).

A miss does not unsplit the classes. It says the product isogeny is not
an `F_p`-rational `(2,2)` coming from HLP glue of 3-split Weierstrass
models.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3. P2 remains the live g=3 isogeny lead.
- Does not close `problems/smith-kernel-isogeny-class-walk.md`.
- Does not claim the product isogeny is absent: only that HLP glue from
  `F_p`-rational 2-torsion did not exhibit it on the target classes.

## Next discriminating step

An odd-degree `F_p`-isogeny, or HLP/Richelot using 2-torsion over
`F_{p^2}` rather than `F_p`, from a no-`Δ=0` split class to an explicit
`E1 × E2`.

[pcc:unverified]
