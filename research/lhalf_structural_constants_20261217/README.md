# Concrete constants of the `L[1/2]` ECDLP construction, and the crossover with rho

Question (owner, 2026-12-17, continuing PR #8519): a concrete constant for
`D* = 2^{O(sqrt n)}` in the time bound `T = D* Y^alpha n^{d/2}` of Kiltz,
*ECDLP in L[1/2, 2] Time* (hexagon `2612.03048v1`, text supplied by the
owner). Round one left `log2 D* = kappa sqrt n` as the largest unknown. This
note reads the constants off the construction. Nothing here is a theorem;
every statement is an unverified assertion `[pcc:unverified]`.

## 1. The numbers, exactly

The embedding is fixed: `g0 = dim A = 4`, `N = 4`, `b = N^{g0} = 256`.

| Constant | Statement read | Value | `log2` |
|:--|:--|--:|--:|
| `delta` | "`delta = g0! N^{g0}`" (Section 4) | `4! * 4^4` = 6 144 | 12.58 |
| `a*` | "a coordinate monomial separately of degree `a* = 49`" (5.2) | 49 | 5.61 |
| `Jmax` | "`Jmax = N (delta + a* + g0 + 5)`" (5.4) | `4 * 6202` = 24 808 | 14.60 |
| grid prime bound | "`m0 > g0! Jmax^{g0}`" (5.4) | `24 * 24808^4` = 9 090 300 805 683 707 904 | 62.98 |
| rank, two-sum tensor | "`(2N)^{2 g0}`" (5.3) | `8^8` = 16 777 216 | 24 |
| rank, triple-sum tensor | "`N^{3 g0} det((a* + 1) I3 + 11^T)^{g0}`" (5.3) | `4^12 * 132500^4` | 92.06 |
| `L0` | "`L0 = N m0^2`" (10.2), at the bound | `4 m0^2` | 128.0 |
| theta constants | "`lambda in (Z / L0 Z)^{g0}`" (10.2) | `L0^4` | 512 |
| auxiliary torsion algebra | "rank `m^2 - 1`" and "at most `(m^2 - 1)^2`" (23.4), `m = r m0` | about `m0^4` | 252 |

`det((a*+1) I3 + 11^T) = det(50 I + J) = 50^2 * 53 = 132 500`; the test
re-derives it from the matrix. Every number that fits in 128 bits is exact.

## 2. How they enter `D*`, by reading

The paper writes `D* = 2^{O(sqrt n)}` because these are constants. They are
large. Three floors, in increasing order of what they assume:

| Reading | What it assumes | `log2 D*` at least |
|:--|:--|--:|
| `TensorRank` | the entries of the addition tensors are among the indeterminates of the interpolation ("The indeterminates are ... the two addition tensors", 6.2; "at most `D*` monomials ... in `B, omega, xi`", Section 9), one monomial per entry | 92 |
| `MonomialsDegreeTwo` | the same, and monomials of degree at most two: `v (v+1) / 2` | 183 |
| `Torsion` | only the auxiliary torsion algebra of 23.4, whose rank `(m^2 - 1)^2` multiplies every arithmetic step over it | 252 |

Not priced here: the number of *entries* of the tensors (rank times the
number of forms expressed, at least `2^24 * 2^32` for the two-sum tensor),
the `L0^4 = 2^512` theta constants of Section 10 as indeterminates, and the
degree bound `D1` of Section 9, which exceeds two at every `n`. Each of
these raises the floor.

## 3. The crossover with rho

log2 of the bound is at least `log2 D*` plus the leading term
`alpha n / d + d log2(2 + n/d + log2 n)` minimized over `d`. The least `n`
at which it is below `n / 2`, on a grid of 16 bits:

| floor on `log2 D*` | `alpha = 2` (as published) | `alpha = 1` (tables of length `O(dB)`, PR #8519) |
|:--|--:|--:|
| 0, leading term only | 160 | 80 |
| 92 | 480 | 384 |
| 183 | 736 | 624 |
| 252 | 928 | 800 |

At 256 bits, `alpha = 2`: the bound is at least `2^194` under the smallest
floor and `2^354` under the torsion floor, against rho's `2^128`.

## 4. What this says, and what it does not

- **The constant that matters is not in the `L[1/2]` term.** Round one
  (#8519) found the leading term below rho from about 320 bits as published,
  and from 112 with both levers. With the smallest fixed constant counted it
  is 480, and with the auxiliary torsion algebra 928. The levers of round one
  move that by 80 to 128 bits; the fixed constants move it by 320 to 768.
- **Where the size comes from.** The grid prime (5.4) is `m0 > g0! Jmax^{g0}`
  with `Jmax` linear in `delta = g0! N^{g0}`: the fourth power of a number
  near `2.5 * 10^4`. The tensor ranks are `N^{3 g0}` times a determinant
  that is polynomial in `a*`. Both grow from three choices: `g0 = 4`, `N = 4`,
  `a* = 49`.
- **Levers, in order of the floor they set.**
  1. The grid prime: `a* = 49` enters `Jmax` additatively but `delta` and the
     fourth power dominate. Can `m0` be smaller than `g0! Jmax^{g0}`? That is
     the condition of Lemma 4.2 for injectivity on the grid: `m0 > g0! j^{g0}`
     with `j` the power of `L`. Nothing smaller is shown in the paper.
  2. The auxiliary torsion: Section 23.4 needs `E[m]` with `m = r m0`. A
     construction that avoids forming the rank-`(m^2-1)^2` algebra would
     remove the `2^252`.
  3. The interpolation over `B, omega, xi`: the entries of the tensors are
     not free parameters of the instance; they are fixed by the curve. An
     interpolation that treats them as such would remove the `2^92` and far
     more.
- **Not shown.** That the readings are the ones the authors intend; that no
  step avoids these constants; any of this for the Zhang paper, which was not
  re-read for it. The reading `TensorRank` takes one monomial per entry, the
  smallest possible.

## Files

`src/lib.rs`: [`ledger`] (the constants, exact), [`Reading`] (the three
floors), [`leading`] (the leading term), [`crossover`]. `cargo test`: 4
tests; clippy and rustfmt clean; rustc 1.99.1, Apple M4 Pro.
[`ledger`]: src/lib.rs
[`Reading`]: src/lib.rs
[`leading`]: src/lib.rs
[`crossover`]: src/lib.rs

## Sources checked

- Kiltz (2026), Sections 4, 5, 6, 9, 10 and 23.4 and (5.4), from the text
  supplied by the owner on 2026-12-17; the quotations are verbatim from it.
- This repository: #8519 and
  `research/lhalf_common_weight_truncation_20261217/README.md` (round one).
- Sources checked (KB): unavailable in this runtime (MCP server not loaded;
  catalog refreshed 2026-11-20).
