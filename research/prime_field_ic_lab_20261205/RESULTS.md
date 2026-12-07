# prime-field-ic-big — measurements

Native arbitrary-precision harness. All runs on generated j=0 curves with prime
group order (no standard-curve specialisation), counted point additions, current
machine load ~12.

**2026 subexponential claim:** see `SUBEXP_STATUS.md`. The construction exists in
the literature (Akshima et al. 2026; Liu–Zhang–Ren 2026) but is conditional on
OpenAI’s Boolean-tensor contraction, whose extracted constants put the crossover
beyond any writable input; the Lean formalization leaves the solver uninterpreted.

## Known-order generator

`--gen-j0 BITS` searches `p = 7 mod 12` near `2^BITS`, writes `4p = A^2 + 3B^2`,
and accepts only `N = p+1±A` prime. It then finds a point on `y^2 = x^3 + b`
and validates `p` prime, non-singular, `G` on curve, `[N]G = O`, `N` prime.

| bits | p (hex) | b | n (hex) | gen time |
|--:|:--|--:|:--|--:|
| 20 | FFEE3 | E | 1006DB | 0.21 s |
| 28 | FFFFECB | 3 | FFF7FED | 0.03 s |
| 36 | FFFFFFCC7 | C | FFFF8A019 | 0.16 s |
| 44 | FFFFFFFFF8B | 3 | FFFFF8D38A1 | 0.04 s |

## Pollard-rho baseline

Floyd walk, 16-way partition, step points `R_j = a_j G + b_j Q` with
full-width SplitMix64 coefficients, target `Q = [d]G`, 5 salts, median steps.
Wall time includes the affine group law.

| bits | log2 n | median steps | min | max | seconds (5 reps) | found |
|--:|--:|--:|--:|--:|--:|:--:|
| 20 | 21 | 2,264 | 776 | 3,614 | 0.027 | 5/5 |
| 24 | 24 | 6,852 | 2,622 | 12,640 | 0.082 | 5/5 |
| 28 | 28 | 44,760 | 3,920 | 48,126 | 0.363 | 5/5 |
| 32 | 32 | 93,960 | 49,004 | 280,680 | 1.605 | 5/5 |
| 36 | 36 | 429,508 | 219,684 | 944,832 | 6.608 | 5/5 |
| 40 | 40 | 2,137,514 | 1,085,736 | 4,967,986 | 29.868 | 5/5 |
| 44 | 44 | 10,258,352 | 3,092,582 | 14,760,392 | 126.883 | 5/5 |

**Fit:** `log2 steps = alpha · log2 n + c`, **alpha = 0.5160**, **R² = 0.9944**
over 7 sizes. This is the rho reference the IC candidates must beat. [pcc:unverified]

48 bits: generation and validation succeed, but 5 rho reps exceed 280 s
(expected ~4·10^7 steps); no row recorded yet.

## Walk calibration (why the first baseline was wrong)

The first walk used 16 step points with small coefficients
(`a_j = 2j+1`, `b_j = 3j+1`). Its collision factor grew with size and fitted
**alpha ≈ 0.66** over 20–32 bits — a low-dimensional walk, not rho. Replacing
the coefficients with full-width SplitMix64 values restored the expected
sqrt(n) birthday behaviour and the 0.516 fit above. Any earlier 0.6+ "rho"
number from this harness should be discarded.

## Next candidate

Pair-table MITM on the same generated curves: factor base `B ≈ n^{1/3}`,
`B(B+1)/2` pair sums in Jacobian coordinates, target probes, linear algebra over
`F_n`, and a verified descent. Fit its total counted work against the rho rows [pcc:unverified]
above; a win requires alpha < 0.5 on ≥4 sizes with every log verified. [pcc:unverified]

## BSGS baseline

`--bsgs BITS`: baby table `jG`, `j = 1..m` with `m = ceil(sqrt(n))`, giant steps
`Q - i·mG` keyed by the exact point, target `Q = dG`. Work = baby adds + one
`mG` scalar mul + giant adds. (Two bugs found and fixed: the table was keyed by
`x` only, so `P` and `-P` collided; and the baby index was off by one.)

| bits | m | baby | giant | work | s = work/√n | found |
|--:|--:|--:|--:|--:|--:|:--:|
| 20 | 1,026 | 1,026 | 243 | 1,291 | 1.260 | yes |
| 24 | 4,097 | 4,097 | 1,199 | 5,322 | 1.300 | yes |
| 28 | 16,384 | 16,384 | 14,575 | 30,989 | 1.892 | yes |
| 32 | 65,537 | 65,537 | 40,502 | 106,073 | 1.619 | yes |

**Fit:** alpha = **0.5407**, R² = 0.9958 over 4 sizes. The giant-step count is
one sample per size, which is the source of the 0.54 vs 0.50 wobble.

## Novel candidate: low-Hamming-weight base + SMT decomposition

Factor base `F = {P : wt(x(P)) <= w}`, relation `P1 + P2 = R` encoded as
`S_3(x1,x2,xR)=0` over `F_p` with bit-vector arithmetic, solved by z3. [pcc:unverified]

| bits | w | result |
|--:|--:|:--|
| 16 | 1 | `unsat` (45.7 s) |
| 16 | 2 | `unknown` at 60 s |
| 20 | 1 | `unsat` (26.6 s) |
| 20 | 2 | `unknown` at 60 s |

**Verdict: solver wall, not a scaling result.** The nonlinear modular equation
plus the Hamming-weight constraint is beyond z3’s bit-vector engine at these
sizes; no relation was produced. This candidate is not measurable as written.

## Novel base: low-Hamming-weight x-coordinates + pair table

`--ic-hw BITS W`: the factor base is the first `B = 2^(BITS/3)` points whose
x-coordinate has Hamming weight <= W (W=3 for this panel), with the ordinary
pair-table/LA/descent loop. This is a new smoothness notion, not the hashed
base of the 2026 paper.

| bits | B | rank | verified | work | s = work/√n | [pcc:unverified]
|--:|--:|--:|:--:|--:|--:|
| 20 | 64 | 64/64 | 64/64 | 118,834 | 115.95 |
| 22 | 128 | 128/128 | 128/128 | 306,190 | 149.58 |
| 24 | 256 | 256/256 | 256/256 | 936,464 | 228.68 |
| 26 | 256 | 256/256 | 256/256 | 1,865,997 | 227.81 |

**Fit:** **alpha = 0.6768**, **R² = 0.9922**. No win, and statistically [pcc:unverified]
indistinguishable from the ordinary base (0.6889): changing which points are in
the base shifts the constant slightly, not the exponent. The decomposition
method, not the base, is the bottleneck.

## Novel contraction: ROBDD of the low-weight relation

`bdd_proto.py` builds the exact truth table of
`(x1,x2) -> wt(x)<=w & on-curve & S_3(x1,x2,xR)=0` and reduces it bottom-up to
a ROBDD. At b=10, w=2, a target with one decomposition: 1,048,576 truth-table
entries reduce to **20 unique BDD nodes** (build 0.06 s). The BDD itself is
small, but the construction cost is `2^(2b)` entries: at b=20 that is `2^40`,
already far worse than rho's `2^10` evaluations. The truth-table ROBDD route is
therefore closed; a symbolic BDD builder for the arithmetic circuit is required,
and multiplication BDDs are expected to blow up.

## Novel object: level-2 theta bilinear addition

Hypothesis: with `theta(P) = (1, sqrt(x), sqrt(x-1), sqrt(x-2))` on
`y^2 = x(x-1)(x-2)`, addition is bilinear, so an m-sum is a bond-dimension-4
tensor contraction instead of a degree-`2^(m-1)` polynomial.

Test: over `F_103`, fitted a 4x4x4 tensor `B` to 29 random triples
`(P,Q,P+Q)` by solving `B_k(P,Q) = theta_k(P+Q) * B_0(P,Q)` for all k.
**Nullity 0**: no bilinear map exists in this coordinate model. The naive
square-root theta vector is not the correct level-2 theta model (it is the
wrong line bundle/normalization). The theta-tensor route is not validated by
this test.

## Novel object: Frobenius–Stickelberger Wronskian circuit

For `m` points, let
`v(P) = (1, x(P), 2y(P), ℘''(P), ..., ℘^(m-2)(P)) ∈ F_p^m`
(with `℘'' = 6x^2 + 2a`, higher derivatives from the curve ODE). The
Frobenius–Stickelberger determinant identity says

`P1 + ... + Pm = O  <=>  det(v(P1), ..., v(Pm)) = 0.`

Verified over `F_1000003`, `y^2 = x^3 + 7`, for m = 3, 4, 5: **20/20** random [pcc:unverified]
tuples with sum O have determinant 0; random non-O tuples have determinant
nonzero. This is a new summation identity: the m-sum condition is an
**alternating multilinear circuit condition**, not a degree-`2^(m-1)` polynomial.

For a target `R`, the relation `P1+...+P_{m-1}=R` is
`det(v(P1),...,v(P_{m-1}), v(-R)) = 0`, i.e. `v(-R)` lies in the span of
`m-1` base jets.

**Cost.** Brute force over base subsets is `B^(m-1)` per target; with
`B = n^(1/m)` this is worse than rho. An ideal `poly(B)` circuit finder would
give `n^(2/m) * poly(B)` total, subexponential for `m ~ sqrt(log n)`. The gap is
exactly the **sparse linear-circuit / matroid k-circuit** problem: given `B`
vectors in `F_p^m` and `w`, find `m-1` whose span contains `w`.

Determinantal sieving (Eiben–Koana–Wahlström, TheoretiCS 2025) gives
`2^k poly` algorithms for terms whose support is a **basis** or **spans** a
linear matroid, over characteristic 2; it does not directly find a
**circuit containing a prescribed element**, which is the object here. The
general k-circuit problem is the hard sparse-representation / minimum-distance
regime. Whether the rational-normal-curve jet matroid is special enough for a
polynomial decoder is the open question this object exposes.

**Prony/BM test (2026-12-03).** Over `F_1009`, 60 base points, Berlekamp–Massey
linear complexity of the jet sequences `x`, `2y`, `℘''`, `℘'''` is **30/60 for
every coordinate**, exactly the random-sequence value (mean 30 over 10 random
sequences). There is no short recurrence, so the jet code is random-like and
minimum-weight circuit decoding is as hard as random syndrome decoding. The
standard Frobenius/Prony route is closed.

**Non-standard divisor test.** Shifting every jet by a random point `T`
(functions with a pole at `T` instead of `O`) gives, for two random shifts,
`BM(x) = 30/60` and `BM(2y) = 30/60` — again the random value. The
non-standard-divisor door is closed as well.

## Novel object: Veronese (degree-2) bilinear addition

Embed `P` as `f(P) = (1, x, y, x^2, xy, y^2) ∈ F_p^6`. Fitting a 6x6x6 tensor
`B` to `B(f(P), f(Q)) ∝ f(P+Q)` over `F_1009`:

- **40/40** random additions verify projectively (nullity 16 of the fit).
- But the tensor is **not commutative** (0/20) and **not associative** (0/20).
- Intersecting the fit with the symmetry equations `B_{kij}=B_{kji}` gives
  **nullity 0**: no symmetric bilinear tensor exists.

So the group law is **projectively** bilinear on the Veronese embedding, but the
proportionality scalar is a non-constant 2-cocycle. It does not define an
associative algebra, so the hoped-for `T^m` factorization (and `poly(B, log m)`
decomposition count) fails. The cocycle is the obstruction; a linear
representation would make E a linear algebraic group, which it is not.

## Candidate: native pair-table MITM (u64, generated j=0 curves)

`--ic-mitm BITS`: base = first `B = 2^(BITS/3)` points by x; pair table
`x(P_i+P_j)`; walk `kG` and hit the table; relations `log P_i + log P_j = ±k`;
dense Gauss over `F_n`; every base log verified; target `Q=2G` descended through [pcc:unverified]
the same table. Work = pair adds + probe adds + LA field ops + descent adds.

| bits | B | n | pair adds | probes | LA ops | rank | verified | descent | work | s = work/√n | [pcc:unverified]
|--:|--:|--:|--:|--:|--:|--:|:--:|:--:|--:|--:|
| 20 | 64 | 1,050,331 | 2,080 | 78,576 | 30,744 | 64/64 | 64/64 | 658 | 112,058 | 109.34 |
| 22 | 128 | 4,190,167 | 8,256 | 162,486 | 134,259 | 128/128 | 128/128 | 356 | 305,357 | 149.17 |
| 24 | 256 | 16,769,119 | 32,896 | 333,816 | 544,000 | 256/256 | 256/256 | 839 | 911,551 | 222.60 |
| 26 | 256 | 67,094,497 | 32,896 | 1,307,638 | 534,204 | 256/256 | 256/256 | 785 | 1,875,523 | 228.97 |

**Fit:** `log2 work = alpha · log2 n + c`, **alpha = 0.6889**, **R² = 0.9933**
over 4 verified sizes. **Verdict: no win.** This is the expected pair-table [pcc:unverified]
exponent near 2/3, and the IC work is 70–140× the rho step count at equal `n`.
At 28 bits (`B=512`, 5B relations) rank reached 511/512 and the descent was not
run; the trend is already outside the win criterion, so 28 was not forced. [pcc:unverified]

## Candidate: native 3-sum k-sum (u64, generated j=0 curves)

`--ic-ksum BITS`: same pair table, but each walk point `R=kG` also tests
`R − P_l` for every base point `P_l`. A hit gives
`log P_i + log P_j + log P_l = k`; signs are restricted to the matching one so
the row is exact. Work = pair adds + `B` probes per trial + LA + descent probes.

| bits | B | n | pair adds | probes | LA ops | rank | verified | work | s = work/√n | [pcc:unverified]
|--:|--:|--:|--:|--:|--:|--:|:--:|--:|--:|
| 20 | 64 | 1,050,331 | 2,080 | 4,095 | 128,558 | 64/64 | 64/64 | 394,257 | 384.70 |
| 22 | 128 | 4,190,167 | 8,256 | 4,048 | 753,165 | 128/128 | 128/128 | 1,279,983 | 625.30 |
| 24 | 256 | 16,769,119 | 32,896 | 4,017 | 3,789,938 | 256/256 | 256/256 | 4,852,500 | 1,184.98 |
| 26 | 256 | 67,094,497 | 32,896 | 16,786 | 4,418,905 | 256/256 | 256/256 | 8,750,082 | 1,068.24 |

**Fit:** **alpha = 0.7672**, **R² = 0.9780** over 4 verified sizes. [pcc:unverified]
**Verdict: no win, and worse than the pair table.** The `B` probes per trial [pcc:unverified]
and the denser LA rows cost more than the extra relation yield buys.

## Candidate: Semaev S_3 exhaustive root search

`--ic-semaev BITS`: for each walk point `R=kG` and each base point `P_i`, solve
the quadratic `S_3(x_i, x_R, X) = 0` over `F_p` (with
`S_3 = (x1-x2)^2 X^2 - 2((x1+x2)x1x2 + 2b)X + (x1x2)^2 - 4b(x1+x2)` for
`a=0`), and accept a root only when it is a base abscissa `x_l` and
`P_i + R + P_l = O`. Relation: `log P_i + log P_l = -k`. Work charges 10 units
per quadratic root attempt (field muls + one sqrt) plus LA and probes; this is a
declared unit, not a group addition.

| bits | B | trials | root solves | rank | verified | work | s = work/√n | [pcc:unverified]
|--:|--:|--:|--:|--:|:--:|--:|--:|
| 20 | 64 | 110,521 | 14,146,552 | 64/64 | 64/64 | 141,844,035 | 138,403.8 |
| 21 | 128 | 138,086 | 35,349,738 | 128/128 | 128/128 | 354,792,515 | 245,175.3 |
| 22 | 128 | 268,110 | 68,635,888 | 128/128 | 128/128 | 687,964,052 | 336,085.7 |
| 23 | 128 | 493,470 | 126,328,234 | 128/128 | 128/128 | 1,266,260,033 | 437,345.3 |

**Fit:** **alpha = 1.0439**, **R² = 0.9901** over 4 verified sizes. [pcc:unverified]
**Verdict: no win.** The `B` quadratic solves per trial dominate; this is the [pcc:unverified]
exhaustive Semaev oracle, not an F4/Gröbner solve. The F4 arm remains unbuilt
(`ic bench`'s `pkm-semaev` F4 was censored at 20 bits in 150 s).

### F4/Gröbner wall (2026-12-03)

`pkm-semaev:m=3,engine=exhaustive` over `prime-abscissa:below=32` completes in
1.6 s: `s = 5398.89`, verified. The same instance with `engine=f4` never returns [pcc:unverified]
a JSON report in 80–150 s for any registered solver tried — `inherited-f4`,
`matrix-f4`, `matrix-f5` — at B=16 or B=32. This is a solver/degree wall, not a
harness bug: the exhaustive control on the identical factor base succeeds.

**What this establishes.** The native harness now has the full loop — known-order
curve, base, pair table, relations, linear algebra, verified logs, descent, and [pcc:unverified]
a fit — and it reproduces the literature's pair-table behaviour rather than a
harness artifact. Any sub-rho claim now has to beat alpha 0.5160 (rho) with a [pcc:unverified]
candidate whose own loop is this instrumented.
