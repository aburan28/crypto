# Results — genus-2 split isogeny classes

Protocol v1, seeds in `seeds.json`. Producer census; second run byte-matched
`receipts/census.json`. `[pcc:unverified]`. Toy primes only.

## Controls

| check | outcome |
|:--|:--|
| H1 even-sextic vs `E1 × E2` traces and `#J = #E1 #E2` | 0 mismatches at `p = 5..31` |
| H2 split bit constant on each `(t,s)` class | 0 mixed classes (exhaustive quintics and all samples) |
| Newton integrality failures | 0 |
| A/A `\|rateA − rateB\|` | max `0.0155` at `p=19`, under the frozen `0.05` |
| Replay | `census.json` byte-identical on a second process |

H1 and H2 passed, so the split test is treated as a class invariant of the
recorded Weil polynomials at these primes, and the even-sextic family is
treated as an explicit `(2,2)` witness for every smooth member.

## Even-sextic family (all smooth members split)

Every accepted even-sextic is split. Singular / `C=0` / non-squarefree
models are skipped, not counted as simple.

| p | accepted | split models | split `(t,s)` classes |
|---:|---:|---:|---:|
| 5 | 84 | 84 | 18 |
| 7 | 258 | 258 | 31 |
| 11 | 1110 | 1110 | 48 |
| 13 | 1884 | 1884 | 56 |
| 17 | 4368 | 4368 | 74 |
| 19 | 6174 | 6174 | 81 |
| 23 | 11154 | 11154 | 99 |
| 29 | 22764 | 22764 | 118 |
| 31 | 27930 | 27930 | 138 |

## Odd quintics, exhaustive

| p | accepted | split models | split rate | classes | split classes | simple classes |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 2500 | 705 | 0.282 | 81 | 23 | 58 |
| 7 | 14406 | 3570 | 0.248 | 138 | 33 | 105 |
| 11 | 146410 | 33275 | 0.227 | 282 | 56 | 226 |
| 13 | 342732 | 74997 | 0.219 | 364 | 70 | 294 |

About one fifth of odd-quintic *models* at `p=13` lie in a split class.
Split *classes* are `70/364 ≈ 0.192` of the Honda–Tate keys that occur.

## Intersection: odd models whose class has an even-sextic witness

| p | quintic split classes | even-sextic split classes | shared `(t,s)` |
|---:|---:|---:|---:|
| 5 | 23 | 18 | 9 |
| 7 | 33 | 31 | 13 |
| 11 | 56 | 48 | 26 |
| 13 | 70 | 56 | 27 |

Shared keys are the **bad classes with an explicit `(2,2)` model**: an odd
quintic and an even-sextic with the same Weil polynomial, so the same
`F_p`-isogeny class of abelian surfaces, and the even-sextic exhibits
`Jac ~ E1 × E2` by H1.

The remainder of the quintic split classes (`14, 20, 30, 43` at
`p=5,7,11,13`) are still split (still bad) but have **no** even-sextic
member in the exhaustive `(A,B,C)` box. Those need a different model
(Richelot, or another `(2,2)` presentation) before the elliptic factors
are visible as Weierstrass curves of this family.

Even-sextic-only keys (`9, 18, 22, 29`) are split classes realized by
even-sextics and not by any odd quintic at that `p`.

## Sampled quintics (`n=2000` / arm)

| p | rate A | rate B | \|A−B\| |
|---:|---:|---:|---:|
| 17 | 0.1830 | 0.1840 | 0.0010 |
| 19 | 0.1825 | 0.1980 | 0.0155 |
| 23 | 0.1890 | 0.1830 | 0.0060 |
| 29 | 0.1655 | 0.1685 | 0.0030 |
| 31 | 0.1650 | 0.1750 | 0.0100 |

Holdout `p=31`, `n=200`, unused for any threshold: split `38/200 = 0.190`.
Sampling noise at `n=200` is larger than the two-arm gaps; it is not a
class finding.

## What this does not say

- Not a HECDLP algorithm, not a cost, not a Jac-versus-rho ranking.
- Not genus 3: prime-order g=3 Jacobians cannot split (O1). P2 remains
  the live g=3 isogeny lead.
- Does not close `problems/smith-kernel-isogeny-class-walk.md`.
- Split at these toy primes is a classification of Weil polynomials.
  Cryptographic genus-2 constructions already exclude split surfaces;
  this census measures how common they are among random odd quintics at
  tiny `p`.

## Next discriminating step

An explicit Richelot chain from one split odd quintic *without* a shared
even-sextic key to some model in its `(t,s)` class that makes `E1` and
`E2` visible. That is a walk *inside* a class already known to be split;
it cannot turn a simple class into a split one.

[pcc:unverified]
