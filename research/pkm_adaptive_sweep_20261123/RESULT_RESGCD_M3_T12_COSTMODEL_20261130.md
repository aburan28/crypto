# resgcd m = 3 at t = 12 under the NTT cost model — result

Follows `RESULT_RESGCD_M3_T11_COSTMODEL_20261128.md`. Every claim is
[pcc:unverified]. Claude Code, local 4-vCPU container, one thread per arm
(five arms in parallel), 16-bit curve `icv1-fp16-t351-d433f24e`, CLI seed
20261400, binary `c5220353`, 10 trials per arm, |V| = 4096, per-call limit
`TIMEOUT=50400` (14 h); no arm was censored.

## Per-call F_p operations (an inversion counts 32)

| arm | relations | ops / call | tree / call | gcd / call | / classical |
|---|--:|--:|--:|--:|--:|
| classical (Karatsuba, Euclid) | 10/10 | 374,720,630,955 | 62,683,896,040 | 309,076,412,214 | 1 |
| NTT, classical gcd | 10/10 | 351,143,396,979 | 39,106,662,064 | 309,076,412,214 | 0.937 |
| half on Karatsuba | 10/10 | 296,493,365,132 | 62,683,896,040 | 230,849,146,391 | 0.791 |
| half + NTT | 10/10 | 130,215,996,634 | 39,106,662,064 | 88,149,011,869 | 0.348 |
| grid | 10/10 | 91,743,457,280 | | | |

Relation counts equal across arms. Best resgcd / grid = 1.42.

## Trend, t = 8 … 12

| t | \|V\| | classical | half + NTT | grid | half + NTT / classical | best / grid |
|--:|--:|--:|--:|--:|--:|--:|
| 8 | 256 | 0.127G | 0.127G | 0.0228G | 1.00 | 5.6 |
| 9 | 512 | 0.908G | 0.976G | 0.181G | 1.07 | 5.0 |
| 10 | 1024 | 6.632G | 5.323G | 1.439G | 0.803 | 3.70 |
| 11 | 2048 | 49.411G | 26.778G | 11.483G | 0.542 | 2.33 |
| 12 | 4096 | 374.721G | 130.216G | 91.743G | 0.348 | 1.42 |

(At t = 8, 9 the best arm is the NTT arm or classical; the best/grid column
uses the best arm.)

Steps t = 11 → 12: classical 7.58×, half + NTT 4.86×, grid 7.99×. The
classical gcd grows 7.97× (|V| gcds against F_V of degree |V|: |V|^3 per
target), the half + NTT gcd 4.74×, the NTT product tree 4.88×.

## Reading

- Within the m = 3 oracle, half + NTT resgcd closes on the grid by about
  0.61× per t step (3.70 → 2.33 → 1.42). At t = 12 it is still 1.42× the
  grid. If the t = 11 → 12 step ratio held one more step, it would be about
  0.86× the grid at t = 13; that is an extrapolation, not a measurement.
  Whether t = 13 (|V| = 8192) fits this 16-bit curve is not checked.
- The lead verdict is unchanged: per target, resgcd costs |V|^{2+o(1)} and
  the grid |V|^3; at the useful size |V| ≈ p^{1/3} both are above rho's
  p^{1/2} for the whole problem. A crossover between two arms that are both
  above rho moves a constant, not the exponent.
- Wall times (five arms on 4 vCPU, host-dependent): grid 3106 s, half + NTT
  4993 s, NTT 10701 s, classical 12631 s, half on Karatsuba 16474 s.
- Half-GCD on Karatsuba alone cuts the gcd phase to 0.747× classical Euclid
  (0.963× at t = 11); with the NTT underneath it is 0.285×.

Data: `t12_m3_costmodel_part_{a,b,c,d,grid}.jsonl`.
