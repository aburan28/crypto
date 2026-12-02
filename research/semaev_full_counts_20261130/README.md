# Full-variable Semaev counts: native confirmation for n = 3, 4 (2026-12-01)

**Kind.** correctness run of a new example; no timing claim. **Card.**
`backlog/XP-20261130-semaev-full-counts`. **Code.** `examples/semaev_full_counts.rs` at this
commit. **Curve.** `y² = x³ + 3x + 5` over `F_1009` (generic). **Question.** What are the
monomial counts of the **unsectioned** `S_3`, `S_4`, `S_5` and of their elementary-symmetric
encodings, computed by the repository's own tools? The registry had only scratch values
(13 / 439 / 54,777 in `x`; 5 / 43 / 1,100 in `e`) and FHJRV Table 2 reports 5 / 36 / 940 for
an object nobody has matched.

## Method

- `S_n` is evaluated as `summation(&[x_1..x_{n-1}], x_n)` on the tensor grid `{0..d}^n`,
  `d = 2^{n-2}`, and interpolated (`MPoly::interpolate_grid`).
- The `e`-encoding is recovered by collocation: every `e`-monomial has weighted degree
  `Σ i·α_i ≤ deg S_n`; the coefficients solve one linear system over `F_p` built from
  evaluations at random points with distinct coordinates. The recovered form is checked on 20
  fresh points.
- For n = 5 the 17^5 grid is replaced by nine target slices `S_5(x1..x4; z)` (computed in
  parallel shards) and one interpolation of every coefficient in `z`.

## Results `[NATIVE-RUN]`

| n | per-variable degree | x-monomials | per-variable degrees | max total degree | e-monomials | e-check |
|--:|--:|--:|:--|--:|--:|:--|
| 3 | 2 | **13** | [2, 2, 2] | 4 | **5** | passes on 20 fresh points |
| 4 | 4 | **439** | [4, 4, 4, 4] | 12 | **43** | passes on 20 fresh points |
| 5 | 8 | **54,777** at p = 2³¹−1 | [8, 8, 8, 8, 8] | 32 | **1,100** at p = 2³¹−1 | passes on 20 fresh points |

At n = 5 the exact-scratch-prime run gives **54,777 x-monomials** at p = 2³¹−1, matching the
scratch value, and the assembled polynomial agrees with the curve at **20/20** random points
at every prime tested (`--support-only` check). At smaller primes some coefficients vanish:
54,757 at p = 1009 (−20) and 54,717 at p = 10,007 (−60). The e-count is 1,100 at p = 10,007
and 1,097 at p = 1009 (−3). The p = 2³¹−1 e-collocation has since completed with **1,100**
(`records_n5_p2p31m1.json`, e-check passes). The native generic counts are 54,777 and 1,100.

**Control on FHJRV's 36.** The Legendre family y² = x(x−1)(x−λ), depressed to short
Weierstrass, gives 439/43 for λ = 3, 5, 7, 11 — the same as a generic curve — so the Legendre
form does not explain the 36. λ = 2 degenerates to b = 0 and gives 225/20 (a special-curve
effect). The 36 and 940 rows remain unexplained by any object tested.

The n = 3 and n = 4 values are exactly the scratch values quoted in the survey, now produced
by a checked-in tool. For n = 4 that settles the `43` against FHJRV's `36` **for this object**:
the standard short-Weierstrass `S_4` over `F_p` with generic coefficients has 43 e-monomials.
Whether FHJRV's "Semaev polynomials" are the same object (their twisted Legendre form) is a
separate question this run does not answer; the count mismatch is real, not a bug.

## Files

`run.txt` (n = 3, 4 stdout), `records_n5.json` (n = 5, when the assemble finishes),
`slices/slice_{0..8}.json` (the nine target slices) and `slices/log.txt`. `command.txt` records
the exact commands and the commit.

## The FHJRV 5 / 36 / 940 row, explained (2026-12-02)

The HAL full text of FHJRV Table 2 reads: `Semaev polynomial: 5 36 940 –` for n = 3, 4, 5. The
object is the same symmetrised polynomial, but **in the curve's original (Legendre) coordinates**:
if the short-Weierstrass model is obtained by `x = X − s`, then
`S_n^{orig}(x_1..x_n) = S_n^{depressed}(x_1 − s, …, x_n − s)`, and the elementary-symmetric
encoding is **not translation-invariant**. Measured at p = 10,007, λ = 2, 3, 5, 7, 11:

| n | Legendre coordinates (shift s = (1+λ)/3): x / e | depressed short Weierstrass: x / e |
|--:|:--|:--|
| 3 | 11 / **5** | 13 / 5 |
| 4 | 345 / **36** | 439 / 43 |
| 5 | 46,377 / **940** | 54,777 / 1,100 |

So the 36 and 940 are not a different polynomial, nor a bug: they are the same `S_n` in the
curve's original coordinates, where 7 (resp. about 160) e-monomials have identically zero
coefficients. Every count claim must name the coordinate representative.

## The P_{φ,n} row, first cells (2026-12-02)

`--phi` builds `P_{φ,n}` = numerator of `S_n(φ^{-1}(X_i))` in the G2 invariants
`(s_1..s_{n-1}, e_n)` (FHJRV Prop. 8 for `φ`; `S_n` in Legendre coordinates). Native
collocation:

| n | P_{φ,n} terms (native) | FHJRV Table 2 | candidates | note |
|--:|--:|--:|--:|:--|
| 3 | **5** | 5 | 9 | e-check passes |
| 4 | **13** | 13 | 80 | e-check passes |
| 5 | **182** | 182 | 1,753 | e-check passes |
| 6 | not attempted | 4,125 | 136,028 | candidate space too large for the collocation as written |

So the visible P row is reproduced at n = 3, 4, 5. The Q row (3 / 6 / 32 / 396) needs the
G4 invariant map `(σ_1..σ_{n-2}, w_0, w_1)` and is not implemented.

## Limits

One prime and one curve; counts are p-independent for large p but can drop at small p or
special curves (a scratch observation, uncertified). The e-collocation uses one random point
set; the 20-point check is a consistency test, not a proof. n = 5 is still running at the time
of writing; its expected values from scratch are 54,777 and 1,100.
