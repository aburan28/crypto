# F4: cover ladder for Q2 (bielliptic genus-2 cover, 3+3 split)

Every number is `[pcc:unverified]`. Development check on a shared 4-vCPU host, not an isolab-eks run, no replay certificate or validator report. No commits.

## Setup
- Code: `ladder.py` imports `../../q2_toy/hasse_blowup.py` (chi_table, make_curve, adder, base_points, images, same C, E1, E2, pi1, pi2); only the collision dictionary keys are packed into ints for memory, and the cell driver, seeds and fit are new. `analyze.py` makes the table and fits. Raw: `raw_results.json`, `run.log`.
- Ladder: first prime >= 2^14, 2^16, 2^18, 2^20 that has an even divisor d of p-1 in the window (p = 16561, 65609, 262351, 1049077; d = 170, 265, 420, 600 targets). Base V = {P in C(F_p): x in S}, S = mu_d or d random x. |V| = 176..672.
- Per cell: unordered 3-subsets of V (inverse pairs excluded), image in J(C) ~ E1 x E2 vs image in E1 of the same base (pi1(V)); imgX = n(n-1)/2 / collisions. Control: same V, 2+2 (unordered pairs including doubles).
- Seeds: first 64 bits of SHA-256("fp_ic_p25:F4:<k>:<cell>"), k = 1, 2, cell = "2^<e>:<arm>"; the seed drives the curve search, the mu_d generator and the random S. Curves differ between the arms and seeds of a cell (each is its own draw).
- Targets: |V| was sized so each cell expects well over 100 J collisions; NJ_CAP = 4e7 only flagged cells and did not truncate anything (the largest cell has 5.0e7 triples and ran in full). No cell was reduced. CPU: 13.2 CPU-minutes of the 35 budget (5.5 min wall, 3 workers).

## Table (3+3; the 2+2 control columns are on the right)
| cell | seed(k) | p | #E1 | #E2 | nV | 3+3 J coll | E1 coll | imgJ | imgE1 | imgJ/imgE1 | 2+2 J coll (ctrl) | 2+2 E1 coll |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2^14:mu_d | 1 | 16561 | 16729 | 16445 | 192 | 2096 | 561083 | 3.117e+08 | 1.706e+04 | 1.827e+04 | 0 | 524 |
| 2^14:mu_d | 2 | 16561 | 16573 | 16391 | 176 | 1334 | 331220 | 2.889e+08 | 1.695e+04 | 1.705e+04 | 0 | 344 |
| 2^14:random | 1 | 16561 | 16603 | 16593 | 198 | 2866 | 44544635 | 2.747e+08 | 1.662e+04 | 1.653e+04 | 0 | 10952 |
| 2^14:random | 2 | 16561 | 16481 | 16503 | 182 | 1520 | 28610125 | 3.107e+08 | 1.651e+04 | 1.882e+04 | 0 | 7970 |
| 2^16:mu_d | 1 | 65609 | 65699 | 65555 | 252 | 932 | 763070 | 3.638e+09 | 6.613e+04 | 5.501e+04 | 0 | 400 |
| 2^16:mu_d | 2 | 65609 | 65717 | 65835 | 264 | 628 | 1017743 | 7.153e+09 | 6.584e+04 | 1.086e+05 | 0 | 536 |
| 2^16:random | 1 | 65609 | 65497 | 66079 | 266 | 810 | 71787815 | 5.804e+09 | 6.549e+04 | 8.863e+04 | 0 | 9562 |
| 2^16:random | 2 | 65609 | 65677 | 66023 | 298 | 2048 | 142123054 | 4.561e+09 | 6.572e+04 | 6.94e+04 | 0 | 14538 |
| 2^18:mu_d | 1 | 262351 | 262349 | 262025 | 488 | 2628 | 10621101 | 6.964e+10 | 2.626e+05 | 2.652e+05 | 0 | 1662 |
| 2^18:mu_d | 2 | 262351 | 263213 | 262205 | 480 | 1994 | 9543804 | 8.308e+10 | 2.645e+05 | 3.142e+05 | 0 | 1360 |
| 2^18:random | 1 | 262351 | 262651 | 262449 | 490 | 3076 | 713629671 | 6.098e+10 | 2.628e+05 | 2.32e+05 | 0 | 26382 |
| 2^18:random | 2 | 262351 | 262321 | 262111 | 460 | 1562 | 488808607 | 8.207e+10 | 2.622e+05 | 3.129e+05 | 0 | 21644 |
| 2^20:mu_d | 1 | 1049077 | 1048007 | 1049305 | 672 | 1152 | 18356123 | 1.091e+12 | 1.05e+06 | 1.038e+06 | 0 | 1474 |
| 2^20:mu_d | 2 | 1049077 | 1048829 | 1048131 | 644 | 972 | 14198979 | 1e+12 | 1.05e+06 | 9.526e+05 | 0 | 1160 |
| 2^20:random | 1 | 1049077 | 1050391 | 1050429 | 656 | 1352 | 1034572942 | 8.038e+11 | 1.05e+06 | 7.652e+05 | 0 | 21888 |
| 2^20:random | 2 | 1049077 | 1048891 | 1048991 | 630 | 726 | 812309897 | 1.173e+12 | 1.049e+06 | 1.119e+06 | 0 | 19060 |

## Slope of log(imgJ/imgE1) against log #E2 (OLS, 95% t interval)
- all 16 cells: **0.958 [0.893, 1.023]**
- mu_d (8): 0.968 [0.842, 1.095]; random (8): 0.948 [0.842, 1.055]
- seed 1 (8): 0.945 [0.843, 1.047]; seed 2 (8): 0.971 [0.865, 1.077]
- against log p: 0.959 [0.893, 1.024]
- Minimum 3+3 J collisions in a cell: 628 (total 25,696), far above the 100 asked. The interval is OLS on per-cell estimates only; it ignores the Poisson error of each cell (about 3 to 4 percent at 628+ collisions) and treats #E2 as exact, and the 16 cells are not independent draws of one population (4 primes x 2 arms x 2 seeds).
- The ratio tracks #E2 (about 1.7e4 to 1.1e6 over p = 1.7e4 to 1.05e6); imgJ is about 1 to 1.3 times #E1 #E2.

## Controls
- 2+2 control: J(C) nontrivial collisions = 0 in 16/16 cells (1.5e4 to 2.3e5 pairs per cell), while E1 on the same base collides (344 to 26,382). This reproduces the Q2 k = 2 result (Sym^2 C -> J(C) birational for g = 2).
- A/A: (a) replay of 2^14:mu_d seed 1 from the same seed reproduces every count exactly (curve, #E1, #E2, nV, collisions in all four spectra). (b) Seed 1 vs seed 2 on the same cell: log-ratio of imgJ has mean -0.147, sd 0.301 over the 8 pairs (cell-to-cell noise about 35 percent, no systematic offset beyond one sd/sqrt(8) = 0.11); slopes 0.945 vs 0.971 agree within their intervals. No mu_d vs random difference (0.968 vs 0.948).

## Decision
slope = 0.96 [0.89, 1.02]; the cover is not overturned as a route. (Falsifier was a slope near 0; the measured slope is the p^(g-1) = p blow-up, consistent with Q2's earlier 1.08 / 1.10.)

## Caveats
- Collision-based image estimates are the same statistic as Q2's; E1 image is about r as expected. Sample sizes within the stated cells only; p <= 2^20, toy bases of a few hundred points.
- imgJ/imgE1 against #E2 only tests the size of the J(C) image against the E1 image on these bases; it says nothing about relation yield of a full engine.
