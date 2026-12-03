# resgcd m = 3 at t = 13 under the NTT cost model — result

Follows `RESULT_RESGCD_M3_T12_COSTMODEL_20261130.md`. Every claim is
[pcc:unverified]. Claude Code, local 4-vCPU container, one thread per arm
(five arms in parallel), 16-bit curve `icv1-fp16-t351-d433f24e`, CLI seed
20261400, binary `c5220353`, |V| = 8192 (4156 abscissae), per-call limit
`TIMEOUT=86400` (24 h); no arm was censored (`solver_budget_exceeded` = 0).

## Amendment: 3 trials per arm

At t = 12 each arm ran 10 trials; at t = 13 the slowest arm would have taken
about 36 h at 10. The driver takes `NT` (trial-count override); this run used
`NT=3`. The three targets are the first three of the same seeded walk in every
arm, so the arms stay paired target by target. The bench row reports totals
only, so the spread between the three targets is not measured here; the
per-call figures are means over three calls.

## Per-call F_p operations (an inversion counts 32)

| arm | relations | ops / call | tree / call | gcd / call | / classical | / grid |
|---|--:|--:|--:|--:|--:|--:|
| classical (Karatsuba, Euclid) | 3/3 | 2,891,008,373,866 | 374,824,595,835 | 2,456,598,345,343 | 1 | 3.94 |
| NTT, classical gcd | 3/3 | 2,701,063,316,619 | 184,879,538,588 | 2,456,598,345,343 | 0.934 | 3.68 |
| half on Karatsuba | 3/3 | 1,827,413,427,207 | 374,824,595,835 | 1,393,003,398,684 | 0.632 | 2.49 |
| half + NTT | 3/3 | 644,170,434,805 | 184,879,538,588 | 399,705,463,530 | 0.223 | **0.878** |
| grid | 3/3 | 733,477,609,472 | | | | 1 |

Relation counts equal across arms. **Half + NTT resgcd is below the grid at
t = 13: 0.878×.** This is the first measured point where it is.

## Trend, t = 8 … 13

| t | \|V\| | classical | half + NTT | grid | half + NTT / classical | best / grid |
|--:|--:|--:|--:|--:|--:|--:|
| 8 | 256 | 0.127G | 0.127G | 0.0228G | 1.00 | 5.6 |
| 9 | 512 | 0.908G | 0.976G | 0.181G | 1.07 | 5.0 |
| 10 | 1024 | 6.632G | 5.323G | 1.439G | 0.803 | 3.70 |
| 11 | 2048 | 49.411G | 26.778G | 11.483G | 0.542 | 2.33 |
| 12 | 4096 | 374.721G | 130.216G | 91.743G | 0.348 | 1.42 |
| 13 | 8192 | 2891.008G | 644.170G | 733.478G | 0.223 | 0.878 |

Steps t = 12 → 13: classical 7.72×, NTT 7.69×, half on Karatsuba 6.16×,
half + NTT 4.95×, grid 7.99×. The classical Euclid gcd grows 7.95×
(|V|^3 per target), the half + NTT gcd 4.53×, the NTT product tree 4.73×,
the Karatsuba tree 5.98×. The t = 12 extrapolation (about 0.86× the grid)
was close to the measured 0.878×.

## Reading

- Within the m = 3 oracle, half + NTT resgcd now costs less per call than the
  grid on the same three targets. The margin is 12 % on three calls with no
  measured spread; the trend over t = 10 … 13 (3.70, 2.33, 1.42, 0.878)
  points the same way. If the ~0.62× step ratio held, t = 14 would be about
  0.54× the grid (extrapolation, not measured; whether |V| = 16384 fits this
  16-bit curve is not checked).
- The lead verdict is unchanged: per target, resgcd costs |V|^{2+o(1)} and
  the grid |V|^3; at the useful size |V| ≈ p^{1/3} both are above rho's
  p^{1/2} for the whole problem. The crossover changes which m = 3 oracle is
  cheaper, by a constant-plus-log factor, not the exponent. It is not an
  improvement over the index-calculus baseline against rho.
- Half-GCD needs the NTT underneath: on Karatsuba it cuts the gcd phase to
  0.567× classical Euclid (0.747× at t = 12), with NTT to 0.163×. The NTT
  multiply alone (classical gcd) saves only the tree, 0.934× overall.
- Wall times (five arms on 4 vCPU, then fewer as arms finished;
  host-dependent): grid 7084 s, half + NTT 7761 s, NTT 23103 s, classical
  27239 s, half on Karatsuba 29831 s.

Data: `t13_m3_costmodel_part_{a,b,c,d,grid}.jsonl`
(a = classical, b = half on Karatsuba, c = half + NTT, d = NTT, grid).
