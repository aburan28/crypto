Records: `records/surface_sections_seed20261205.json` (sha256 `cde1a602f4e3e0b2...`), `records/surface_sections_seed20261206.json` (sha256 `3516f7e89ed7dde6...`). Enumeration: degree <= 20, height <= 8, tau resolved to degree <= 30.

**Table 1. Class enumeration (p-independent).** Classes by height against the `E_8` theta series `240 sigma_3(k)` (height 0 is the zero section).

| height | classes | expected | match |
|---|---|---|---|
| 0 | 1 | 1 | yes |
| 2 | 240 | 240 | yes |
| 4 | 2160 | 2160 | yes |
| 6 | 6720 | 6720 | yes |
| 8 | 17520 | 17520 | yes |

**Table 2. Exact checks per prime (seed 20261205).** uniq = classes whose linear system has a one-dimensional kernel (rigidity); on-curve = predicted moving point lies on the class's curve, fibre 0 and fibres t = 1, 2, 3; identity = `sigma.sigma' = 1 + sigma.O + sigma'.O - <sigma,sigma'> = m_9(tau)` on every colliding pair; tc0 = resolved difference sections whose tangent cone at O contains the direction of fibre 0; lines = disjoint line pairs collide exactly at the fibre through their meeting point (fibre 0 / fibres t).

| p | N | uniq ok/fail | on-curve fibre 0 ok/fail | on-curve fibres t ok/fail (skipped fibres) | assoc | identity ok/fail | tc0 ok/fail | lines ok/fail | wall s (not a benchmark) |
|---|---|---|---|---|---|---|---|---|---|
| 1021 | 1063 | 26641/0 | 26641/0 | 79896/0 (0) | 4of4/4of4/4of4 | 325782/0 | 773/0 | 378+1134/0 | 347 |
| 2039 | 2113 | 26641/0 | 26641/0 | 79896/0 (0) | 4of4/4of4/4of4 | 166545/0 | 364/0 | 378+1134/0 | 226 |
| 4093 | 4021 | 26641/0 | 26641/0 | 79896/0 (0) | 4of4/4of4/4of4 | 86581/0 | 205/0 | 378+1134/0 | 190 |
| 8191 | 8167 | 26641/0 | 26641/0 | 79896/0 (0) | 4of4/4of4/4of4 | 40318/0 | 95/0 | 378+1134/0 | 157 |

**Table 3. Coverage of E(F_p) by the lift's smooth set at height <= 8 (fibre 0) against controls.** distinct = distinct images among all 26,641 classes; random = mean, sd, min and max over the random-base arms and how many of them are at or above / at or below the section arm; uniform = `N(1-(1-1/N)^n)` (the arms are not independent uniform draws, so the random arms, not this formula, are the null).

| p | N | sections distinct | random mean (sd) [min, max] | arms >= / <= sections | uniform formula | progression control | sections collision pairs / random mean |
|---|---|---|---|---|---|---|---|
| 1021 | 1063 | 1063 | 1060.7 (10.3) [1017, 1063] | 19 / 20 of 20 | 1063.0 | 256 | 325782 / 340913 |
| 2039 | 2113 | 2113 | 2112.9 (0.2) [2112, 2113] | 19 / 20 of 20 | 2113.0 | 256 | 166545 / 167083 |
| 4093 | 4021 | 4007 | 4015.2 (10.0) [3976, 4021] | 18 / 2 of 20 | 4015.7 | 256 | 86581 / 87409 |
| 8191 | 8167 | 8025 | 7808.1 (304.5) [6694, 7980] | 0 / 20 of 20 | 7854.2 | 256 | 40318 / 43649 |

**Table 4. Collision locus on fibre 0 and joint collisions.** pairs = colliding pairs on fibre 0; tau = distinct difference sections among them (resolved = curve and tangent cone computed, degree <= cut); other rational / non-rational = tangent-cone directions at O other than fibre 0, summed over resolved tau; fibres hit = distinct rational fibres carrying at least one tau block; joint t=1,2,3 = observed / predicted / chance; t* = positive-control fibre with the largest predicted block: predicted / observed / chance.

| p | pairs | tau distinct (resolved) | pairs resolved | other dirs rational / non-rational | fibres hit | joint t=1 | joint t=2 | joint t=3 | t*: predicted / observed / chance |
|---|---|---|---|---|---|---|---|---|---|
| 1021 | 325782 | 2601 (773) | 291073 of 325782 | 731 / 4665 | 411 | 9 / 0 / 308.3 | 0 / 0 / 294.2 | 116 / 99 / 298.5 | t=398: 6128 / 6293 (6128 predicted, 0 resolved-unpredicted, 165 unresolved) / 329.8 |
| 2039 | 166545 | 1262 (364) | 148308 of 166545 | 317 / 2179 | 219 | 0 / 0 / 78.3 | 76 / 0 / 88.5 | 224 / 179 / 79.4 | t=1240: 5845 / 5845 (5845 predicted, 0 resolved-unpredicted, 0 unresolved) / 78.2 |
| 4093 | 86581 | 659 (205) | 78004 of 86581 | 224 / 1206 | 164 | 0 / 0 / 20.5 | 0 / 0 / 22.7 | 0 / 0 / 19.3 | t=2083: 3912 / 3913 (3912 predicted, 0 resolved-unpredicted, 1 unresolved) / 18.7 |
| 8191 | 40318 | 319 (95) | 36106 of 40318 | 113 / 555 | 81 | 0 / 0 / 4.1 | 0 / 0 / 5.5 | 0 / 0 / 4.4 | t=870: 2596 / 2596 (2596 predicted, 0 resolved-unpredicted, 0 unresolved) / 6.3 |

**Table 4b. Predicted joint collisions with fibre 0 over all p rational fibres t != 0 (resolved tau only).** The mean matches the chance expectation; the median is 0.

| p | fibres | fibres with 0 | mean | median | q90 | q99 | max | chance expectation at t = 1 |
|---|---|---|---|---|---|---|---|---|
| 1021 | 1021 | 610 | 291.6 | 0 | 855 | 3912 | 6128 | 308.3 |
| 2039 | 2039 | 1820 | 73.7 | 0 | 48 | 2596 | 5845 | 78.3 |
| 4093 | 4093 | 3929 | 19.6 | 0 | 0 | 676 | 3912 | 20.5 |
| 8191 | 8191 | 8110 | 4.5 | 0 | 0 | 0 | 2596 | 4.1 |

**Table 5. A/A second seed (20261206): exact checks and coverage.**

| p | N | rigidity fail | on-curve fail (all fibres) | identity fail | tangent-cone fail | lines fail | sections distinct vs random mean (sd), arms >= / <= | joint t=1,2,3 observed (resolved pairs all predicted) | t*: predicted / observed (unresolved) |
|---|---|---|---|---|---|---|---|---|---|
| 1021 | 971 | 0 | 0 | 0 | 0 | 0 | 971 vs 971.0 (0.2), 19 / 20 | 676, 10, 168 (yes) | 8504 / 8793 (289) |
| 2039 | 2111 | 0 | 0 | 0 | 0 | 0 | 2111 vs 2110.9 (0.2), 19 / 20 | 8, 0, 0 (yes) | 6334 / 6341 (7) |
| 4093 | 4093 | 0 | 0 | 0 | 0 | 0 | 3963 vs 4080.8 (20.6), 20 / 0 | 0, 0, 0 (yes) | 3912 / 3913 (1) |
| 8191 | 8147 | 0 | 0 | 0 | 0 | 0 | 8081 vs 7776.9 (485.3), 0 / 20 | 0, 0, 0 (yes) | 2596 / 2596 (0) |

