# Two-level factor base: bounding witnesses T < 2^w

Raw data: `results/twolevel.jsonl` (`kind: fraction` = brute-force truth over 50 targets, one line per
(bits, ell, shape, large-prime mode); `kind: sat` = one CaDiCaL 1.9.5 run, 1 core, 300 s subprocess limit).
Code: `pdpsat/twolevel.py` (`python3 -m pdpsat.twolevel fractions|sat|report`), tests `tests/test_twolevel.py`.

Conventions. m=3 runs use `encode_multi(shape="tree")`, i.e. R = P1 +- (P2 +- P3) with one witness;
m=4 is the balanced tree R = (P1+-P2) +- (P3+-P4), witnesses x(P1+-P2), x(P3+-P4). Leaves strictly ordered, as in the encoding.
"conflicts per relation" = mean conflicts over the finished targets / P(decomposable under bound w), P from 50
targets. SAT cells use only n = 2..4 targets (cut for time), so these are noisy (factor 2 easily); "(partial)" =
some targets timed out or the mean covers fewer targets, so the number flatters the solver. "skipped" counts jobs not
run because a smaller w already timed out on all targets. The m=4 14-bit and 16-bit rows beyond w=4 were
NOT run: the measurement budget (~2.5 h on one core) was exhausted. LP-mode SAT runs (`large_witness`) were not run either.

## SAT runs

| m | bits | ell | w | large | n | sat/unsat/timeout/skipped | P(bounded decomp.), 50 targets | mean conflicts (finished) | mean time (s) | conflicts per relation |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 12 | 4 | 4 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 972 | 0.1 | inf (P=0) |
| 3 | 12 | 4 | 6 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 1,267 | 0.1 | inf (P=0) |
| 3 | 12 | 4 | 8 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 3,158 | 0.5 | inf (P=0) |
| 3 | 12 | 4 | 12=L | - | 4 | 0/4/0/0 | 0.08 (4/50) | 25,679 | 6.9 | 320,991 |
| 3 | 12 | 5 | 5 | - | 4 | 0/4/0/0 | 0.02 (1/50) | 1,221 | 0.1 | 61,038 |
| 3 | 12 | 5 | 6 | - | 4 | 0/4/0/0 | 0.02 (1/50) | 3,581 | 0.4 | 179,038 |
| 3 | 12 | 5 | 7 | - | 4 | 0/4/0/0 | 0.08 (4/50) | 3,472 | 0.6 | 43,400 |
| 3 | 12 | 5 | 9 | - | 4 | 0/4/0/0 | 0.28 (14/50) | 17,745 | 4.1 | 63,374 |
| 3 | 12 | 5 | 12=L | - | 4 | 2/2/0/0 | 0.76 (38/50) | 69,960 | 23.7 | 92,052 |
| 3 | 12 | 6 | 6 | - | 4 | 0/4/0/0 | 0.22 (11/50) | 5,930 | 1.0 | 26,956 |
| 3 | 12 | 6 | 8 | - | 4 | 3/1/0/0 | 0.76 (38/50) | 14,853 | 3.4 | 19,543 |
| 3 | 12 | 6 | 10 | - | 4 | 4/0/0/0 | 1.00 (50/50) | 32,609 | 10.0 | 32,609 |
| 3 | 12 | 6 | 12=L | - | 4 | 4/0/0/0 | 1.00 (50/50) | 53,617 | 20.2 | 53,617 |
| 3 | 14 | 5 | 5 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 1,582 | 0.2 | inf (P=0) |
| 3 | 14 | 5 | 7 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 4,078 | 0.7 | inf (P=0) |
| 3 | 14 | 5 | 9 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 16,796 | 4.5 | inf (P=0) |
| 3 | 14 | 5 | 14=L | - | 4 | 0/4/0/0 | 0.26 (13/50) | 365,034 | 191.0 | 1,403,979 |
| 3 | 14 | 6 | 6 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 4,234 | 0.7 | inf (P=0) |
| 3 | 14 | 6 | 7 | - | 4 | 0/4/0/0 | 0.02 (1/50) | 9,972 | 2.4 | 498,625 |
| 3 | 14 | 6 | 8 | - | 4 | 0/4/0/0 | 0.02 (1/50) | 18,630 | 4.9 | 931,512 |
| 3 | 14 | 6 | 10 | - | 4 | 0/4/0/0 | 0.18 (9/50) | 61,942 | 24.4 | 344,121 |
| 3 | 14 | 6 | 14=L | - | 4 | 2/0/2/0 | 0.82 (41/50) | 120,784 | 66.1 | 147,298 (partial) |
| 3 | 16 | 5 | 5 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 1,615 | 0.2 | inf (P=0) |
| 3 | 16 | 5 | 7 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 5,900 | 1.1 | inf (P=0) |
| 3 | 16 | 5 | 8 | - | 2 | 0/2/0/0 | 0.00 (0/50) | 9,384 | 2.0 | inf (P=0) |
| 3 | 16 | 5 | 9 | - | 2 | 0/2/0/0 | 0.00 (0/50) | 17,320 | 4.8 | inf (P=0) |
| 3 | 16 | 5 | 16=L | - | 2 | 0/0/2/0 | 0.24 (12/50) | - | - | timeout |
| 3 | 16 | 6 | 6 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 5,986 | 1.0 | inf (P=0) |
| 3 | 16 | 6 | 8 | - | 2 | 0/2/0/0 | 0.00 (0/50) | 19,494 | 4.7 | inf (P=0) |
| 3 | 16 | 6 | 10 | - | 2 | 0/2/0/0 | 0.02 (1/50) | 93,356 | 40.5 | 4,667,825 |
| 3 | 16 | 6 | 16=L | - | 2 | 0/0/2/0 | 0.82 (41/50) | - | - | timeout |
| 4 | 12 | 4 | 4 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 1,929 | 0.2 | inf (P=0) |
| 4 | 12 | 4 | 6 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 8,050 | 1.5 | inf (P=0) |
| 4 | 12 | 4 | 8 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 51,123 | 13.9 | inf (P=0) |
| 4 | 12 | 4 | 12=L | - | 4 | 0/4/0/0 | 0.28 (14/50) | 273,541 | 138.0 | 976,933 |
| 4 | 12 | 5 | 5 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 11,475 | 1.8 | inf (P=0) |
| 4 | 12 | 5 | 6 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 23,094 | 3.9 | inf (P=0) |
| 4 | 12 | 5 | 7 | - | 4 | 0/4/0/0 | 0.02 (1/50) | 72,295 | 17.3 | 3,614,738 |
| 4 | 12 | 5 | 9 | - | 4 | 2/2/0/0 | 0.40 (20/50) | 318,488 | 115.5 | 796,220 |
| 4 | 12 | 5 | 12=L | - | 4 | 3/0/1/0 | 1.00 (50/50) | 353,213 | 146.1 | 353,213 (partial) |
| 4 | 14 | 4 | 4 | - | 4 | 0/4/0/0 | 0.00 (0/50) | 2,753 | 0.4 | inf (P=0) |


## Brute-force fractions (50 targets)

| bits | ell | FB | shape | large | P(bounded) for each w (count/50) |
|---|---|---|---|---|---|
| 12 | 4 | 7 | chain3 | - | w=4: 0, w=6: 0, w=8: 0, w=12: 4 |
| 12 | 4 | 7 | tree3 | - | w=4: 0, w=6: 0, w=8: 0, w=12: 4 |
| 12 | 4 | 7 | tree4 | A | w=4: 0, w=6: 0, w=8: 0, w=12: 14 |
| 12 | 4 | 7 | tree4 | - | w=4: 0, w=6: 0, w=8: 0, w=12: 14 |
| 12 | 4 | 7 | tree4 | any | w=4: 0, w=6: 0, w=8: 2, w=12: 14 |
| 12 | 5 | 16 | chain3 | - | w=5: 3, w=6: 3, w=7: 3, w=9: 14, w=12: 38 |
| 12 | 5 | 16 | tree3 | - | w=5: 1, w=6: 1, w=7: 4, w=9: 14, w=12: 38 |
| 12 | 5 | 16 | tree4 | A | w=5: 4, w=6: 4, w=7: 27, w=9: 46, w=12: 50 |
| 12 | 5 | 16 | tree4 | - | w=5: 0, w=6: 0, w=7: 1, w=9: 20, w=12: 50 |
| 12 | 5 | 16 | tree4 | any | w=5: 12, w=6: 12, w=7: 35, w=9: 47, w=12: 50 |
| 12 | 6 | 33 | chain3 | - | w=6: 16, w=8: 33, w=10: 50, w=12: 50 |
| 12 | 6 | 33 | tree3 | - | w=6: 11, w=8: 38, w=10: 50, w=12: 50 |
| 14 | 4 | 10 | tree4 | A | w=4: 0, w=6: 0, w=7: 0, w=8: 0, w=14: 8 |
| 14 | 4 | 10 | tree4 | - | w=4: 0, w=6: 0, w=7: 0, w=8: 0, w=14: 8 |
| 14 | 4 | 10 | tree4 | any | w=4: 0, w=6: 0, w=7: 0, w=8: 0, w=14: 8 |
| 14 | 5 | 17 | chain3 | - | w=5: 2, w=7: 2, w=9: 2, w=14: 13 |
| 14 | 5 | 17 | tree3 | - | w=5: 0, w=7: 0, w=9: 0, w=14: 13 |
| 14 | 5 | 17 | tree4 | A | w=5: 0, w=7: 0, w=9: 2, w=14: 48 |
| 14 | 5 | 17 | tree4 | - | w=5: 0, w=7: 0, w=9: 0, w=14: 48 |
| 14 | 5 | 17 | tree4 | any | w=5: 2, w=7: 2, w=9: 6, w=14: 48 |
| 14 | 6 | 29 | chain3 | - | w=6: 2, w=7: 2, w=8: 3, w=10: 10, w=14: 41 |
| 14 | 6 | 29 | tree3 | - | w=6: 0, w=7: 1, w=8: 1, w=10: 9, w=14: 41 |
| 16 | 4 | 11 | tree4 | A | w=4: 0, w=6: 0, w=8: 0, w=16: 6 |
| 16 | 4 | 11 | tree4 | - | w=4: 0, w=6: 0, w=8: 0, w=16: 6 |
| 16 | 4 | 11 | tree4 | any | w=4: 0, w=6: 0, w=8: 0, w=16: 6 |
| 16 | 5 | 21 | chain3 | - | w=5: 0, w=7: 0, w=8: 0, w=9: 0, w=16: 12 |
| 16 | 5 | 21 | tree3 | - | w=5: 0, w=7: 0, w=8: 0, w=9: 0, w=16: 12 |
| 16 | 5 | 21 | tree4 | A | w=5: 0, w=7: 1, w=8: 1, w=9: 1, w=16: 47 |
| 16 | 5 | 21 | tree4 | - | w=5: 0, w=7: 0, w=8: 0, w=9: 0, w=16: 47 |
| 16 | 5 | 21 | tree4 | any | w=5: 0, w=7: 1, w=8: 1, w=9: 1, w=16: 47 |
| 16 | 6 | 40 | chain3 | - | w=6: 0, w=8: 0, w=10: 1, w=16: 41 |
| 16 | 6 | 40 | tree3 | - | w=6: 0, w=8: 0, w=10: 1, w=16: 41 |

## Large-prime model (`large_prime_model`)

(a) Witness tree with one unbounded witness: all leaves are still factor-base points, so the relation is
already complete; nothing is shared or combined, the variant just raises P(decomposable) (see `large: any/A` rows above)
at the price of one L-bit witness. (b) Genuine partial relations (m-1 factor-base points + an arbitrary point W)
are always available but must collide on x(W), about p/2 values: n = sqrt(p F) partial relations for F combined relations.

| bits | p | F needed (~|FB|) | partial relations needed | ratio to sqrt(p) (rho cost) | full relations needed at P_full (illustrative P) |
|---|---|---|---|---|---|
| 12 | 2477 | 16 | 199 | 4.0 | 40 |
| 14 | 14107 | 17 | 490 | 4.1 | 34 |
| 16 | 42239 | 21 | 942 | 4.6 | 42 |

Random sampling, same instances (mean over 6 targets of C(FB,m) 2^m / mean signed solutions): m=3: 3.4e3 trials (12b, ell5),
2.5e3 (12b, ell6), 1.6e4 (14b, ell5), 1.2e4 (14b, ell6), 6.4e4 (16b, ell5), 6.8e4 (16b, ell6); m=4: 2.4e3 (12b, ell5). Bounding
witnesses does not help a blind sampler. Unbounded SAT costs 3.5e5 to 1.4e6 conflicts per relation in the same cells.
