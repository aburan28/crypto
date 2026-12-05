# F2: orbit-base ladder against the multiplier control (m = 4 pair spectrum, counted additions)

Every number below is [pcc:unverified]. Development check on a shared 4-core host (no isolation, no EKS), single thread, one run. Not a validation-gate row, not a leaderboard row, not a claim. Nothing committed. Every number comes from `rows.jsonl.gz` through `analyze.py` (`analysis_output.txt`).

Files: `src/main.rs` (instrument), `Cargo.toml`, `rows.jsonl.gz` (279 rows; `rows.jsonl.sha256` is the SHA-256 of the uncompressed file, 6cf0f7b8...55ff3, 210,583 bytes; `gunzip -k rows.jsonl.gz` is optional, `analyze.py` reads either), `analyze.py`, `analysis_output.txt`, `run.log`.
Build: `cargo build --release -j 1`. Run: `./target/release/f2 rows.jsonl 10 16,18,20,22,24,26,28,30` (43.4 s wall, 42.6 s user, about 0.7 CPU-minutes of the 40 allowed; no cell dropped).

## Instrument as built (x34 conventions kept)
Affine short-Weierstrass arithmetic over F_p (u64), y^2 = x^3 + b. Seeds are the first 64 bits (big-endian) of SHA-256 of fixed strings: curve stream `fp_ic_p25:F2:<k>:curve`, target t stream `fp_ic_p25:F2:<k>:target<t>`, with k the prime size in bits; the A/A cell reuses the 2^20 strings, the negative control uses `fp_ic_p25:F2:20:neg<t>`. (SHA-256 checked against Python hashlib on two strings.) Prime: the curve stream draws an offset below 2^(k-4) under 2^k and descends to the first p = 1 mod 3; up to 40 random b are tried per prime (a prime has only six twist orders, so most primes have no prime-order twist: the search moves to the next prime), order by BSGS in the Hasse interval intersected over random points, then n prime, n != p, n = 1 mod 3 and [lambda]G = (zeta x, y) fixes lambda (the matching root of l^2 + l + 1 mod n; its at most two scalar multiplications are counted in arm B's setup). B = round(1.5 n^(1/3)) rounded to the nearest multiple of 6. Targets: d from the target stream, residuals R = aG + bQ from the same stream, so all three arms see identical (d, a, b) sequences. Residual and target construction are not counted, as in x34.

Arms (same B, same curve, same targets):
- A plain: B smallest x with a point; pair table over i < j, four sign combinations each computed as one literal addition (x34, 2B(B-1) setup additions); probe every table point e: one counted addition R - e and one lookup of its x; hit verified by the y check. One unknown per x.
- B orbit: B/6 representatives chosen as smallest x with a point whose orbit key X = x^3 is new; images {(zeta^k x, +-y)}, six per orbit; pair table = P_i + u P_j for i < j and u in mu_6 (the other 35 of 36 unit pairs are in the same Aut-orbit, so the table is canonical per orbit: 3 B0 (B0-1) additions, no waste), keyed by the orbit key X = x^3 mod p. Probe: for each stored class and each of its six images w, one counted addition R - wS and one lookup of X(R - wS); the unit v with R - wS = v S_f is read off (zeta power by three comparisons, sign by y), so each hit is a row R = wS_e + vS_f with coefficients in Z[omega] reduced mod n through lambda. One unknown per orbit (B/6 columns). Coordinate scalings (6 per stored class) and the cube are not group additions; they are counted separately (`scalings`, `canon_ops`) and priced below.
- C multiplier: B/6 smallest x as generators, {+-P, +-2P, +-3P} (the 2P and 3P additions, 2 per generator, are counted in setup), pair table over i < j with all 36 sign/multiplier combinations as literal additions (x34 literal convention: negation not exploited), probe as in A. One unknown per generator.
Row admission, stop rule and solve check as x34: whole queries until admitted distinct rows >= ceil(1.05 U) + 10 and at least two queries (U = unknowns), dense elimination mod n on [c | -b | a], one more query and a repeat if the d-column has no pivot, d read off the pivot, solved only if d equals the planted scalar and [d]G = Q. There were no retries. Counted additions to solve = setup + probe additions of whole queries (verification additions and linear-algebra ring multiplications are separate fields, shown below).

## Table: mean counted additions to solve, 10 targets per prime and arm (x34 literal convention)
| bits | p | n | B | A plain | B orbit | C mult | A/B | A/C | C/B |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 16 | 64153 | 63649 | 60 | 21,240 | 5,798 | 8,120 | 3.66 | 2.62 | 1.40 |
| 18 | 248701 | 248401 | 96 | 54,720 | 12,438 | 17,312 | 4.40 | 3.16 | 1.39 |
| 20 | 997963 | 997357 | 150 | 134,100 | 27,750 | 38,930 | 4.83 | 3.45 | 1.40 |
| 22 | 4126861 | 4122973 | 240 | 344,160 | 60,867 | 84,320 | 5.65 | 4.08 | 1.39 |
| 24 | 16276957 | 16283227 | 378 | 855,036 | 152,404 | 218,081 | 5.61 | 3.92 | 1.43 |
| 26 (ext.) | 64749733 | 64757677 | 600 | 2,156,400 | 386,134 | 534,800 | 5.59 | 4.03 | 1.39 |
| 28 (ext.) | 259773139 | 259773949 | 960 | 5,523,840 | 992,235 | 1,374,080 | 5.57 | 4.02 | 1.39 |
| 30 (ext.) | 1064643457 | 1064698153 | 1530 | 14,036,220 | 2,526,118 | 3,498,090 | 5.56 | 4.01 | 1.39 |

Ratios are ratios of the panel means. All 240 ladder solves verified (`solved: true`, 80 per arm). Unknowns: A B, B and C B/6. Queries per target: A always 2; B 2 to 4 (always 2 from 2^22), C 2 to 5 (2 to 3 at 2^24, 2 from 2^26). From 2^22 on (except C at 2^24) every target needs exactly 2 queries, so the cost is a fixed polynomial in B and the ratios are constants fixed by the setup/probe split: per query the probes are 2B^2 for A and B^2/2 for both B and C (identical probe cost in B and C), setup 2B^2 (A), B^2/12 (B), B^2/2 (C). At two queries that gives A/B -> 5.54, A/C -> 4.0, C/B -> 1.385, as observed. The orbit saving over the multiplier control at equal B is therefore the table-build saving only; it is not a probe saving.
Per-target C/B ranges (literal): [0.96, 1.89] at 2^16, [0.95, 2.30] at 2^18, [0.95, 1.85] at 2^20, [1.39, 1.39] at 2^22, [1.38, 1.85] at 2^24: noise from the 2 to 5 query counts at small n.
Equal-B design note: B is the spec's common size, not each arm's optimum (the Q1 toy used each arm's best B0), so A/B here (3.7 to 5.6) is not comparable to the toy's 3.3.
Linear algebra (not added to the additions): ring multiplications per target at 2^24: A 1.83e7, B 3.74e4, C 4.48e4 (the B/6 and 6^2 gain, as in the Q1 ledger); at 2^30: 9.9e8, 1.6e6, 1.7e6.

## Sensitivities to the pricing convention (same rows)
| convention | A/B at 2^16 ... 2^24 | C/B at 2^16 ... 2^24 | C/B geo-mean (five primary) |
|---|---|---|---|
| literal x34 (above) | 3.66, 4.40, 4.83, 5.65, 5.61 | 1.40, 1.39, 1.40, 1.39, 1.43 | 1.40 [1.39, 1.43] |
| negation-free setup (A and C setup halved, B unchanged) | 3.05, 3.67, 4.03, 4.71, 4.68 | 1.26, 1.22, 1.21, 1.16, 1.20 | 1.21 [1.16, 1.26] |
| literal + 0.1 per native op (lookups, plus cube and scalings for B) | 3.04, 3.66, 4.03, 4.72, 4.69 | 1.18, 1.17, 1.18, 1.16, 1.20 | 1.18 [1.16, 1.20] |
| literal + 1 per native op | 1.59, 1.92, 2.12, 2.50, 2.48 | 0.65, 0.64, 0.64, 0.61, 0.64 | 0.64 [0.61, 0.65] |

Reading (section 5a band 0, 0.1, 1): the order A > C > B in cost holds at 0 and 0.1 and negation-free, but at 1 per native operation the orbit arm costs more than the multiplier arm (C/B = 0.64), because the orbit arm does three native operations per probe (coordinate scaling, cube, lookup) against one (lookup) for C. The orbit-over-multiplier ordering does not hold across the band; the orbit-over-plain ordering does (A/B >= 1.59 everywhere). The "native operation" unit here is my own coarse count, not a calibrated GAE price.

## Slopes: log mean cost against log n, least-squares 95 percent t-interval
| pricing | scope | A plain | B orbit | C mult |
|---|---|---|---|---|
| literal | five primary primes (df 3) | 0.664 [0.651, 0.677] | 0.585 [0.548, 0.621] | 0.587 [0.542, 0.633] |
| literal | all eight (df 6) | 0.666 [0.662, 0.670] | 0.628 [0.601, 0.654] | 0.627 [0.601, 0.653] |
| negation-free | five primary | 0.664 [0.651, 0.677] | 0.585 [0.548, 0.621] | 0.574 [0.520, 0.627] |
| literal + 1 per native op | five primary | 0.664 [0.651, 0.677] | 0.581 [0.542, 0.619] | 0.574 [0.521, 0.627] |

The orbit slope's interval lies below the plain slope's but overlaps the multiplier slope's in every row, so the criterion (orbit slope below the others' by more than the interval) is not met. The B and C slopes below 2/3 on the five primary primes are the integer query counts (2 to 4 and 2 to 5 queries at the small primes, 2 at the large ones) and the rounding of B to multiples of 6; with the three extension primes they rise to 0.63 and the cost at fixed Q = 2 is exactly quadratic in B, so the asymptotic slope of every arm is 2/3 by construction of B = 1.5 n^(1/3). The data are consistent with a slope of 2/3 for all three arms; they do not test an exponent.

## Controls
- A/A: the 2^20 cell run twice with identical seeds and code (`AA_20`, 30 rows: three arms by ten targets): every counted field identical (queries, rows, rank, additions, lookups, hits, ring multiplications, planted scalar). identical: True.
- Negative (B too small), B = 12 (A: 12 unknowns; B and C: B/6 = 2 orbits or generators), 3 targets, cap 2000 queries, 2^20 curve: B orbit and C mult fail 3 of 3 (`FAIL_RANK_QUERY_CAP`; rows 0 or 1 against 3 columns). A plain fails 2 of 3 at the cap (rows 21 and 22 against the stop threshold of 23 admitted rows; the elimination run at the cap shows rank 13 of 13, so those two ended on the row-count stop rule, not on a rank failure, and were not solved by the instrument) and solved 1 of 3 after 1794 queries (about 4.7e5 additions): so B too small mostly fails but is not a certain failure for A at this cap; no failed row is counted as a solve.
- Positive: every ladder target of every arm (240 of 240) recovered the planted scalar with [d]G = Q.
- Table integrity: `degenerate` (row cancelling to zero, unit not found) is 0 in every ladder row; `dup_hits` are the symmetric second discoveries of the same decomposition, which the per-query key set removes (about 4 in 5 hits are duplicates in every arm).
- Not run: matched rho at 0, 0.1, 1 GAE (this is a base-versus-base comparison; no rho arm), a replay under `benchrec`, EKS execution.

## Decision sentences
**orbit/multiplier ratio = 1.40 [1.39, 1.43] across the ladder (C over B, counted additions, literal x34 convention, five primary primes; 1.21 [1.16, 1.26] with negation-free setup, 0.64 [0.61, 0.65] when each native operation costs one addition); slopes 0.664, 0.585, 0.587 (A, B, C, five primary primes; 0.666, 0.628, 0.627 over eight). Constant only: the orbit slope is not below the multiplier slope by more than the interval.**
Plain over orbit: A/B = 3.7 to 5.6, constant from 2^22 (5.6), a constant, not an exponent.

## Deviations and notes
- The ladder was extended with 2^26, 2^28 and 2^30 (tier `extension` in the rows; 2^32 not used because n^2 would overflow u64 in the elimination). The five-prime figures are the pre-specified ones; the eight-prime slopes are reported beside them.
- The first build of the prime search looped forever at 2^16 (a prime can have no prime-order twist); it now moves to the next prime after 40 random b. No result from that build exists.
- Prime p is "near" 2^k by the seeded offset below 2^(k-4); the ten targets per cell are the only replication; one curve per prime, so curve-to-curve variance is not sampled.
- The solved check, stop rule and row dedup are x34's; x34's own "ratio to recorded pipeline" gate was not applicable (no recorded count for these arms).
