# F3: Q3 integer-structure tests at m = 5, and the m = 4 `sum` z = +5 recheck

Date 2026-12-05. Every number is `[pcc:unverified]`. Development check on a shared host, public synthetic parameters (p = 20000003, X = 1500, as in Q3). Nothing committed. Code `f3.py`, raw per-test JSON `out_<test>_k<k>.json`, logs `log_*`/`err_*`. Total CPU about 185 s (budget 900 s).

Seeds: first 64 bits of SHA-256(`fp_ic_p25:F3:<k>:<test>`), k in {1,2}; curve, sampling and null streams derived from it by string seeding. Each seed gives two group models (random (A,B); minimal weighted-height model via Q3's `part_A`) and, where relevant, a random-hash control.

| test | k=1 seed | k=2 seed |
|---|---|---|
| height | 13894504194688305473 | 1407177446881127592 |
| modq | 14734162592628214851 | 16929392938524546566 |
| sqfree | 97118205598039264 | 17099197736821279097 |
| sum | 12616062281585476923 | 17556066234496531499 |

Method notes (what differs from Q3): 5-relations are P1+P2+P3 = P4+P5 over signed points of V (x in 1..1500), five distinct x, found by sampling 2.5e6 random triples and looking the 3-sum up in the full 2-sum table (about 1.1e6 entries). They are a uniform random subset of all 5-relations, not an exhaustive list. Relations are deduplicated by sorted x-multiset (see the z = +5 section for why). Null for mod-q: random 5 distinct x (random 3+2 split), 4e5 rows; the null max-z is calibrated on 30 independent same-size null draws.

## Test 1: rational-height KS of partial sums vs random residues (m = 5 adds the 3-sum)
Height = log_p of the shortest rational representative of x(.) (Gauss reduction, as Q3). 40000 samples per cell; two-sample KS vs 40000 random residues; 5% critical value 0.0096; null-vs-null KS is a fresh random-residue sample against the null.

| k | model | |V| | random mean | KS null-vs-null | 2-sum mean / frac<0.4 / KS | 3-sum mean / frac<0.4 / KS | planted mean / frac<0.4 | KS with 2% plant (2-sum / 3-sum) |
|---|---|---|---|---|---|---|---|---|
| 1 | random | 1534 | 0.4715 | 0.0055 | 0.4716 / 0.0323 / 0.0081 | 0.4717 / 0.0321 / 0.0038 | 0.246 / 1.0 | 0.0204 / 0.02 |
| 1 | minimal | 1502 | 0.4717 | 0.0036 | 0.4717 / 0.0324 / 0.0055 | 0.4718 / 0.0339 / 0.0104 | 0.2464 / 1.0 | 0.0227 / 0.0208 |
| 2 | random | 1456 | 0.4715 | 0.0043 | 0.4716 / 0.0316 / 0.0056 | 0.4716 / 0.0344 / 0.0074 | 0.2459 / 1.0 | 0.0201 / 0.0204 |
| 2 | minimal | 1546 | 0.4716 | 0.005 | 0.4716 / 0.0333 / 0.005 | 0.4717 / 0.0333 / 0.006 | 0.2456 / 1.0 | 0.0212 / 0.0216 |

Random-residue mean 0.4715-0.4717 and frac<0.4 about 0.033 reproduce Q3 (0.4717, 0.0327). 7 of 8 KS values are below 0.0096; one (k=1, minimal model, 3-sum) is 0.0104, p about 0.03 uncorrected for 8 cells, and the k=2 minimal 3-sum is 0.0060. The planted control reads mean 0.246 and frac<0.4 = 1.000, and a 2% planted admixture gives KS about 0.02 (twice the critical value), so the detector sees structure at the 2% level.

**Decision (Q3 wording):** No 2-sum or 3-sum has anomalous height in either model at m = 5 (one marginal KS of 0.0104 in 8 cells, not repeated with the second seed); the detector sees planted structure.

## Test 2: mod-q residue bias on real 5-relations
Max over q in {2,3,4,5,7,8,9,11,13,16} of a Wilson-Hilferty z of the chi-square of residue counts vs the null. Cell: z (argmax q) against the null max-z over 30 same-size null draws (mean / max). Statistics: s = x1+x2+x3-x4-x5, pr = x1x2x3-x4x5, sq = sum of squares left minus right, sum = all five, ssq = sum of all five squares.

| k | arm | n relations | s | pr | sq | sum | ssq | strong mod-3 control z | weak 5%-drop control z |
|---|---|---|---|---|---|---|---|---|---|
| 1 | random | 140170 | +1.51 (q=11; null +2.27/+3.49) | +2.35 (q=5; null +2.25/+3.88) | +1.14 (q=13; null +1.98/+3.69) | +2.85 (q=3; null +1.79/+3.08) | +2.54 (q=9; null +1.90/+3.34) | +130.3 | +5.27 |
| 1 | minimal | 134365 | +3.09 (q=16; null +2.20/+3.33) | +2.47 (q=5; null +2.28/+3.72) | +2.53 (q=16; null +2.50/+4.32) | +1.94 (q=8; null +1.99/+3.60) | +2.23 (q=16; null +1.98/+3.62) | +128.6 | +6.85 |
| 1 | random-hash | 146616 | +1.43 (q=11; null +2.14/+3.95) | +2.34 (q=9; null +2.08/+3.38) | +2.73 (q=3; null +1.96/+3.48) | +1.28 (q=11; null +2.09/+3.46) | +2.18 (q=3; null +2.16/+4.06) | +132.2 | +6.90 |
| 2 | random | 129415 | +2.11 (q=13; null +2.16/+3.24) | +2.12 (q=3; null +2.20/+3.70) | +1.42 (q=13; null +2.11/+3.54) | +1.80 (q=7; null +2.27/+4.11) | +2.93 (q=13; null +1.93/+3.87) | +126.9 | +5.87 |
| 2 | minimal | 136157 | +2.58 (q=3; null +2.35/+3.64) | +2.01 (q=3; null +2.11/+2.86) | +2.15 (q=11; null +2.02/+3.37) | +0.67 (q=11; null +2.04/+4.02) | +1.87 (q=9; null +2.25/+3.65) | +128.3 | +6.22 |
| 2 | random-hash | 134722 | +3.36 (q=3; null +2.47/+4.15) | +2.41 (q=11; null +2.13/+4.41) | +1.64 (q=13; null +2.52/+3.79) | +2.51 (q=16; null +1.75/+3.55) | +1.27 (q=9; null +2.24/+3.54) | +129.3 | +6.98 |

None of the 30 cells (2 seeds x {random, minimal, random-hash} x 5 statistics) exceeds its null max over 30 draws; the largest real-group z is +3.09 (k=1 minimal, s, q=16, null max 3.33). The random-hash control reads like the real arms (largest +3.36, null max 4.15). The injected mod-3 filter reads z about +128 and a 5% drop in one class of five reads about +5 to +7.

**Decision (Q3 wording):** No mod-q bias beyond the null calibration on 129k-140k real 5-relations per cell, in either model or seed; the detector is sensitive (z about 128 on the injected filter).

## Test 3: perfect-square products f(x1)f(x2) (and f(x1)f(x2)f(x3), the m = 5 analogue)
Squarefree parts of f(x) = x^3+ax+b, x = 1..1500, by trial division. A same-class pair means f(x1)f(x2) is a square in Z (x(P1+P2) rational); a square triple means f(x1)f(x2)f(x3) is a square with three distinct x. Nulls: three random integers lists per model drawn uniformly over the range of the f values; for the minimal model also 5 random integral cubics with |a'|<=2|a|, |b'|<=2|b| (no group law). Planted control: 30 integers s*t^2 (pairs) and 10 integers completing a product to a square (triples).

| k | model | (a, b) | same-class pairs | square triples | uniform null (pairs, triples) x3 | matched-size cubic null (pairs, triples) x5 | planted: pairs found of 30 (incl. real) | planted: triples found of 10 (incl. real) |
|---|---|---|---|---|---|---|---|---|
| 1 | random | (8986056, 6321876) | 0 | 0 | [[0, 0], [0, 0], [0, 0]] | [[0, 0], [0, 0], [0, 0], [0, 1], [0, 0]] | 30 | 10 |
| 1 | minimal | (709, -8394) | 1 | 12 | [[0, 0], [0, 0], [0, 0]] | [[1, 1], [0, 0], [1, 4], [0, 2], [1, 0]] | 31 | 22 |
| 2 | random | (12819688, 4709621) | 0 | 0 | [[0, 0], [0, 0], [0, 0]] | [[0, 0], [0, 0], [0, 0], [0, 0], [0, 0]] | 30 | 10 |
| 2 | minimal | (59, -1525) | 1 | 3 | [[0, 0], [0, 0], [0, 0]] | [[8, 15], [1, 0], [0, 2], [16, 126], [2, 1]] | 32 | 13 |

Random models: 0 pairs and 0 triples in both seeds. Minimal models: 1 pair each and 12 (k=1) and 3 (k=2) square triples. The matched-size cubic null is very heavy-tailed (k=1: pairs 0-1, triples 0-4; k=2: pairs 0-16, triples 0-126), so 12 against 0-4 at k=1 is not significant evidence given k=2's null; these triples live over Z, where the set is finite (Siegel) and O(1), the same as the pair. The planted control is recovered (30 of 30 pairs, at least 10 of 10 triples). No pair-sum or 3-sum has small rational x beyond O(1) coincidences.

**Decision (Q3 wording):** The small-height sumset is empty (at most 1 same-class pair per curve, 0 in the random models); integer structure gives no compression of V+V or V+V+V.

## z = +5 recheck (m = 4, `sum` statistic, Q3 reading +5.26 minimal / +4.63 random / +2.48 hash)
Fresh seeds, Q3's relation rule (4 distinct point indices, pairing-deduplicated) and variants; cells are z of `sum` (null max-z over 20 draws in brackets); `ssq` is also pairing-invariant.

| k | arm | variant | n | sum z (q) [null max] | ssq z (q) [null max] |
|---|---|---|---|---|---|
| 1 | random | raw_Q3rule | 17536 | +4.09 (9) [3.0] | +3.66 (7) [2.93] |
| 1 | random | dedupe_multiset | 5868 | +0.98 (9) [3.03] | +1.26 (3) [2.47] |
| 1 | random | distinct_x_only | 17502 | +4.39 (16) [2.42] | +3.71 (7) [2.42] |
| 1 | random | distinct_x+multiset | 5834 | +0.63 (16) [2.86] | +1.24 (3) [2.11] |
| 1 | minimal | raw_Q3rule | 16116 | +3.15 (11) [2.38] | +4.58 (9) [2.67] |
| 1 | minimal | dedupe_multiset | 5396 | -0.17 (7) [2.52] | +0.90 (5) [2.53] |
| 1 | minimal | distinct_x_only | 16080 | +3.76 (11) [2.83] | +4.28 (9) [3.33] |
| 1 | minimal | distinct_x+multiset | 5360 | +0.39 (11) [2.22] | +1.05 (5) [2.28] |
| 1 | random-hash | raw_Q3rule | 34767 | +0.71 (3) [3.16] | +2.25 (5) [2.93] |
| 1 | random-hash | dedupe_multiset | 34767 | +0.79 (3) [2.81] | +2.78 (3) [3.41] |
| 1 | random-hash | distinct_x_only | 34691 | +0.84 (3) [2.9] | +2.49 (3) [3.49] |
| 1 | random-hash | distinct_x+multiset | 34691 | +1.17 (3) [2.8] | +2.00 (3) [3.01] |
| 2 | random | raw_Q3rule | 17088 | +3.67 (5) [2.71] | +4.90 (13) [3.5] |
| 2 | random | dedupe_multiset | 5724 | +0.97 (5) [2.89] | +1.09 (13) [2.54] |
| 2 | random | distinct_x_only | 17046 | +3.43 (5) [2.77] | +4.73 (13) [2.63] |
| 2 | random | distinct_x+multiset | 5682 | +0.91 (5) [3.19] | +1.24 (13) [2.81] |
| 2 | minimal | raw_Q3rule | 16572 | +5.56 (9) [3.21] | +4.69 (11) [2.75] |
| 2 | minimal | dedupe_multiset | 5552 | +2.21 (5) [3.74] | +1.14 (11) [2.71] |
| 2 | minimal | distinct_x_only | 16530 | +4.88 (9) [2.45] | +4.47 (11) [3.54] |
| 2 | minimal | distinct_x+multiset | 5510 | +1.84 (5) [2.42] | +1.39 (11) [2.43] |
| 2 | random-hash | raw_Q3rule | 34162 | +2.00 (7) [2.83] | +0.74 (9) [2.52] |
| 2 | random-hash | dedupe_multiset | 34162 | +1.34 (7) [3.19] | +0.42 (9) [2.85] |
| 2 | random-hash | distinct_x_only | 34057 | +1.52 (7) [2.65] | +1.58 (13) [3.19] |
| 2 | random-hash | distinct_x+multiset | 34057 | +1.53 (7) [2.42] | +0.44 (9) [3.29] |

Under Q3's rule `sum` reads +4.09 / +3.67 (random model, k=1/2) and +3.15 / +5.56 (minimal model), above null max about 3, and `ssq` +3.66 to +4.90; the random-hash control reads +0.71 / +2.00. After deduplicating by x-multiset the count falls by a factor of 2.99 (17536 to 5868) and `sum` falls to +0.98, +0.97, -0.17, +2.21 (inside the null band, injected-filter control still z about 40); removing repeated-x relations alone changes nothing. The cause is therefore pairing duplicates: A+B = C+D also gives A-C = D-B, so each x-quadruple enters Q3's pairing-keyed set about three times, which inflates a chi-square on a pairing-invariant statistic (the pairing-dependent s, pr, sq are diluted). The random-hash control has no such symmetry. (Inference from counts and the dedupe switch; the variance inflation itself was not separately measured.)

**z = +5 line:** it persists with a second and third seed (+3.2 to +5.6 in both group models, null max about 3, absent in the random-hash control), is not model-specific (random and minimal alike), and vanishes once relations are deduplicated by x-multiset (|z| <= 2.2), so it is a triple-counting artefact of Q3's pairing-keyed relation set, not residue bias.

## Caveats
- Relation sets at m = 5 are a uniform random sample (2.5e6 triples per cell), 129k-140k distinct relations, not the full set.
- Test 1 uses unconditioned partial sums (not conditioned on being inside a relation); max-z cells are maxima over 10 moduli, so single z values near 3 are expected; the null max column is the yardstick.
- Seeds panel is two per test; no multiplicity correction beyond the null-max calibration.
- Nothing here bears on the exponent: a class-frequency tilt, had it existed, would be a constant factor against the factor B required (Q3 section 5). Every number `[pcc:unverified]`.
