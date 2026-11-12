# Algebraic factor bases (subgroup of F_p^*) against the interval factor base

Raw data: `results/algfb.jsonl` (one JSON line per job; progress logs `results/algfb.log`, `algfb_phase2.log`,
`algfb_phase3.log`). Code: `pdpsat/algfb.py`, tests `tests/test_algfb.py`. CaDiCaL 1.9.5, one job at a time on
one core, 300 s per-job subprocess timeout, 6 targets per cell, every finished answer checked against brute force
(`agree` column: all finished runs agree with the brute-force decision, and every SAT model is a verified decomposition;
no spurious model anywhere).

## Instances

One deterministic prime-order curve per field size (SHA-256 `Rng`, labels `pdpsat/algfb/...`), over a prime p with
2^max(ell) | p - 1 (p = 2^s * j + 1, s = 5, 6, 7, 8 for 10, 12, 14, 16 bits; the 14-bit prime is 12289 = 3 * 2^12 + 1), so the subgroup H_k of order k = 2^ell exists for every ell used.
Of 40 prime-order curves over that p, the one whose |FB_H| (x in H_k, y exists) is closest to |FB_int| (x < 2^ell, y exists) for all
ells used is taken, so both factor bases have the same size on the same curve (column `|FB| (int / sub)`; at most 1 point apart for
every size here). m = 2 uses ell = L/2 rounded (5, 6, 7, 8 for L = 10, 12, 14, 16), m = 3 uses ell = 3, 4, 5, 5.
Targets R = k G, k from `Rng`. Subgroups are k = 2^ell (squaring chain); composite and odd k (3 * 5 ...) are supported by the code and
checked against brute force in the tests but were not measured.

## Variants

| name | factor base | leaves | how |
|---|---|---|---|
| a-interval | x < 2^ell | ell bits | existing encoding: table of non-points, x_1 <= ... <= x_m |
| b-table | x in H | L bits | explicit table, one clause per forbidden value (same style as the interval table) |
| b2-cover | x in H | L bits | same set, forbidden values covered by the fewest aligned dyadic-prefix clauses (strictly shorter clauses) |
| c-power | x in H | L bits | x < p and x^k = 1 as a chain of squarings, each reduced mod p by long division (restoring) |
| d-sqmul | x = g^j | ell bits (j) | x = prod_i (j_i ? g^(2^i) : 1) mod p, constants only, restoring reductions; j table excludes non-points |
| d2-mux | x = g^j | ell bits (j) | constant multiplexer as relation clauses in both directions (j = v <-> x = g^v) |

m = 2: S_3(x_1, x_2, x_R) = 0. m = 3: the direct S_4 path (35 monomials). Symmetry breaking x_1 <= ... <= x_m (on j for the exponent
variants; x <-> j is a bijection on H), non-strict as in the baseline so repeated points stay allowed and the brute-force multiset
count matches. Design check (12 bits, m = 2, one UNSAT target): c-power with a witness quotient instead of restoring reduction needs
420k conflicts against 55k, so restoring is used for the membership circuits.

Not run (time budget of about 2.5 h on one core): m = 2, 16 bits for d-sqmul and a second probe for c-power (c-power timed out on
its first target; at 14 bits it needed 100 to 170 s, so a timeout is expected, but only 1 job supports it); m = 3, 14 bits for
c-power, d-sqmul, d2-mux; m = 3, 16 bits for b-table, c-power, d-sqmul, d2-mux. The 14/16-bit m = 3 formulas have 230k to 300k variables
and 1.3M to 1.8M clauses for the L-bit-leaf variants (the interval baseline: 43k to 47k variables).

## Conflicts relative to the interval factor base (equal |FB|, same curve)

Geo-mean UNSAT conflicts (ratio to a-interval in parentheses; T = no finished run, - = no such targets).

| m | bits | a-interval | b-table | b2-cover | c-power | d-sqmul | d2-mux |
|---|---|---|---|---|---|---|---|
| 2 | 10 | - | 5,112 | 1,646 | 11,460 | 32,012 | 4,933 |
| 2 | 12 | 1,196 (1.0x) | 8,431 (7.0x) | 1,846 (1.5x) | 52,409 (43.8x) | 76,432 (63.9x) | 3,595 (3.0x) |
| 2 | 14 | 3,582 (1.0x) | 38,181 (10.7x) | 6,167 (1.7x) | 235,537 (65.8x) | 396,316 (110.6x) | 24,408 (6.8x) |
| 2 | 16 | 14,716 (1.0x) | 166,952 (11.3x) | 17,098 (1.2x) | T (1 timeouts) | not run | 261,327 (17.8x) +1 T |
| 3 | 10 | 588 (1.0x) | 5,948 (10.1x) | 1,106 (1.9x) | 10,790 (18.4x) | 4,570 (7.8x) | 1,091 (1.9x) |
| 3 | 12 | 1,466 (1.0x) | 19,145 (13.1x) | 1,550 (1.1x) | 39,922 (27.2x) | 27,393 (18.7x) +2 T | 6,504 (4.4x) |
| 3 | 14 | 4,308 (1.0x) | 55,110 (12.8x) | 2,581 (0.6x) | not run | not run | not run |
| 3 | 16 | 4,286 (1.0x) | not run | 3,015 (0.7x) | not run | not run | not run |

Geo-mean SAT conflicts (ratio to a-interval in parentheses; T = no finished run, - = no such targets).

| m | bits | a-interval | b-table | b2-cover | c-power | d-sqmul | d2-mux |
|---|---|---|---|---|---|---|---|
| 2 | 10 | 622 (1.0x) | 2,804 (4.5x) | 957 (1.5x) | 10,400 (16.7x) | 19,852 (31.9x) | 1,815 (2.9x) |
| 2 | 12 | 756 (1.0x) | 7,762 (10.3x) | 1,691 (2.2x) | 20,324 (26.9x) | 37,721 (49.9x) | 2,736 (3.6x) |
| 2 | 14 | 1,694 (1.0x) | 35,610 (21.0x) | 1,915 (1.1x) | 241,352 (142.5x) | 389,270 (229.8x) | 1,309 (0.8x) |
| 2 | 16 | 6,278 (1.0x) | 172,219 (27.4x) | 10,617 (1.7x) | T (1 timeouts) | not run | 224,362 (35.7x) +1 T |
| 3 | 10 | 1,054 (1.0x) | 2,660 (2.5x) | 1,038 (1.0x) | 2,057 (2.0x) | 1,084 (1.0x) | 1,060 (1.0x) |
| 3 | 12 | 884 (1.0x) | 11,854 (13.4x) | 1,367 (1.5x) | 21,484 (24.3x) | 18,859 (21.3x) +2 T | 11,493 (13.0x) |
| 3 | 14 | 2,110 (1.0x) | 50,337 (23.9x) | 1,984 (0.9x) | not run | not run | not run |
| 3 | 16 | - | not run | - | not run | not run | not run |

## Full table

| m | bits | ell | variant | |FB| (int / sub) | sat / unsat / timeout / error | geo conflicts UNSAT | geo conflicts SAT | UNSAT conflicts / (FB^m) | median time (s) | nvars | nclauses | truth sat | agree |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 10 | 5 | a-interval | 20 / 21 | 6 / 0 / 0 / 0 | - | 622 | - | 0.0 | 1,010 | 5,700 | 6/6 | yes |
| 2 | 10 | 5 | b-table | 20 / 21 | 4 / 2 / 0 / 0 | 5,112 | 2,804 | 11.592 | 0.1 | 2,777 | 17,840 | 4/6 | yes |
| 2 | 10 | 5 | b2-cover | 20 / 21 | 4 / 2 / 0 / 0 | 1,646 | 957 | 3.733 | 0.1 | 2,777 | 16,026 | 4/6 | yes |
| 2 | 10 | 5 | c-power | 20 / 21 | 4 / 2 / 0 / 0 | 11,460 | 10,400 | 25.986 | 2.6 | 7,509 | 35,302 | 4/6 | yes |
| 2 | 10 | 5 | d-sqmul | 20 / 21 | 4 / 2 / 0 / 0 | 32,012 | 19,852 | 72.591 | 7.3 | 5,985 | 28,683 | 4/6 | yes |
| 2 | 10 | 5 | d2-mux | 20 / 21 | 4 / 2 / 0 / 0 | 4,933 | 1,815 | 11.186 | 0.4 | 2,767 | 16,751 | 4/6 | yes |
| 2 | 12 | 6 | a-interval | 34 / 36 | 4 / 2 / 0 / 0 | 1,196 | 756 | 1.035 | 0.1 | 1,414 | 8,181 | 4/6 | yes |
| 2 | 12 | 6 | b-table | 34 / 36 | 4 / 2 / 0 / 0 | 8,431 | 7,762 | 6.506 | 0.5 | 3,940 | 30,870 | 4/6 | yes |
| 2 | 12 | 6 | b2-cover | 34 / 36 | 4 / 2 / 0 / 0 | 1,846 | 1,691 | 1.425 | 0.4 | 3,940 | 23,118 | 4/6 | yes |
| 2 | 12 | 6 | c-power | 34 / 36 | 4 / 2 / 0 / 0 | 52,409 | 20,324 | 40.439 | 12.1 | 12,054 | 56,394 | 4/6 | yes |
| 2 | 12 | 6 | d-sqmul | 34 / 36 | 4 / 2 / 0 / 0 | 76,432 | 37,721 | 58.975 | 15.9 | 9,598 | 45,236 | 4/6 | yes |
| 2 | 12 | 6 | d2-mux | 34 / 36 | 4 / 2 / 0 / 0 | 3,595 | 2,736 | 2.774 | 0.6 | 3,928 | 25,032 | 4/6 | yes |
| 2 | 14 | 7 | a-interval | 66 / 67 | 5 / 1 / 0 / 0 | 3,582 | 1,694 | 0.822 | 0.3 | 1,899 | 11,161 | 5/6 | yes |
| 2 | 14 | 7 | b-table | 66 / 67 | 3 / 3 / 0 / 0 | 38,181 | 35,610 | 8.505 | 2.8 | 5,309 | 63,518 | 3/6 | yes |
| 2 | 14 | 7 | b2-cover | 66 / 67 | 3 / 3 / 0 / 0 | 6,167 | 1,915 | 1.374 | 2.0 | 5,309 | 31,798 | 3/6 | yes |
| 2 | 14 | 7 | c-power | 66 / 67 | 3 / 3 / 0 / 0 | 235,537 | 241,352 | 52.470 | 111.1 | 18,121 | 84,316 | 3/6 | yes |
| 2 | 14 | 7 | d-sqmul | 66 / 67 | 3 / 3 / 0 / 0 | 396,316 | 389,270 | 88.286 | 201.6 | 14,909 | 69,991 | 3/6 | yes |
| 2 | 14 | 7 | d2-mux | 66 / 67 | 3 / 3 / 0 / 0 | 24,408 | 1,309 | 5.437 | 4.8 | 5,295 | 36,291 | 3/6 | yes |
| 2 | 16 | 8 | a-interval | 134 / 134 | 5 / 1 / 0 / 0 | 14,716 | 6,278 | 0.820 | 1.8 | 2,701 | 16,350 | 5/6 | yes |
| 2 | 16 | 8 | b-table | 134 / 134 | 2 / 4 / 0 / 0 | 166,952 | 172,219 | 9.298 | 20.5 | 7,372 | 174,509 | 2/6 | yes |
| 2 | 16 | 8 | b2-cover | 134 / 134 | 2 / 4 / 0 / 0 | 17,098 | 10,617 | 0.952 | 11.7 | 7,372 | 45,809 | 2/6 | yes |
| 2 | 16 | 8 | c-power | - | 0 / 0 / 1 / 0 | - | - | - | - | - | - | 0/1 | - |
| 2 | 16 | 8 | d2-mux | 134 / 134 | 2 / 3 / 1 / 0 | 261,327 | 224,362 | 14.554 | 228.4 | 7,559 | 57,616 | 2/6 | yes |
| 3 | 10 | 3 | a-interval | 5 / 5 | 2 / 4 / 0 / 0 | 588 | 1,054 | 4.701 | 0.2 | 17,880 | 105,122 | 2/6 | yes |
| 3 | 10 | 3 | b-table | 5 / 5 | 1 / 5 / 0 / 0 | 5,948 | 2,660 | 47.588 | 5.1 | 118,500 | 688,119 | 1/6 | yes |
| 3 | 10 | 3 | b2-cover | 5 / 5 | 1 / 5 / 0 / 0 | 1,106 | 1,038 | 8.847 | 2.0 | 118,500 | 685,167 | 1/6 | yes |
| 3 | 10 | 3 | c-power | 5 / 5 | 1 / 5 / 0 / 0 | 10,790 | 2,057 | 86.318 | 14.7 | 122,772 | 702,636 | 1/6 | yes |
| 3 | 10 | 3 | d-sqmul | 5 / 5 | 1 / 5 / 0 / 0 | 4,570 | 1,084 | 36.563 | 23.9 | 120,442 | 692,566 | 1/6 | yes |
| 3 | 10 | 3 | d2-mux | 5 / 5 | 1 / 5 / 0 / 0 | 1,091 | 1,060 | 8.725 | 2.2 | 118,453 | 685,201 | 1/6 | yes |
| 3 | 12 | 4 | a-interval | 9 / 9 | 3 / 3 / 0 / 0 | 1,466 | 884 | 2.011 | 1.0 | 28,768 | 170,446 | 3/6 | yes |
| 3 | 12 | 4 | b-table | 9 / 9 | 2 / 4 / 0 / 0 | 19,145 | 11,854 | 26.263 | 18.7 | 168,540 | 990,053 | 2/6 | yes |
| 3 | 12 | 4 | b2-cover | 9 / 9 | 2 / 4 / 0 / 0 | 1,550 | 1,367 | 2.126 | 11.8 | 168,540 | 978,005 | 2/6 | yes |
| 3 | 12 | 4 | c-power | 9 / 9 | 2 / 4 / 0 / 0 | 39,922 | 21,484 | 54.762 | 82.0 | 176,667 | 1,011,488 | 2/6 | yes |
| 3 | 12 | 4 | d-sqmul | 9 / 9 | 2 / 2 / 2 / 0 | 27,393 | 18,859 | 37.577 | 139.8 | 172,150 | 988,488 | 2/6 | yes |
| 3 | 12 | 4 | d2-mux | 9 / 9 | 2 / 4 / 0 / 0 | 6,504 | 11,493 | 8.921 | 91.4 | 168,488 | 978,373 | 2/6 | yes |
| 3 | 14 | 5 | a-interval | 16 / 16 | 3 / 3 / 0 / 0 | 4,308 | 2,110 | 1.052 | 8.0 | 42,898 | 255,720 | 3/6 | yes |
| 3 | 14 | 5 | b-table | 16 / 16 | 3 / 3 / 0 / 0 | 55,110 | 50,337 | 13.455 | 87.3 | 228,851 | 1,381,742 | 3/6 | yes |
| 3 | 14 | 5 | b2-cover | 16 / 16 | 3 / 3 / 0 / 0 | 2,581 | 1,984 | 0.630 | 65.0 | 228,851 | 1,333,088 | 3/6 | yes |
| 3 | 16 | 5 | a-interval | 16 / 16 | 0 / 6 / 0 / 0 | 4,286 | - | 1.046 | 10.1 | 46,948 | 283,642 | 0/6 | yes |
| 3 | 16 | 5 | b2-cover | 16 / 16 | 0 / 6 / 0 / 0 | 3,015 | - | 0.736 | 98.3 | 301,819 | 1,766,951 | 0/6 | yes |

Fit: slope of log2(geo-mean conflicts) against field bits (finished runs only; sizes with no finished run are absent).

| m | variant | kind | sizes used | slope per field bit | per bit of m*ell |
|---|---|---|---|---|---|
| 2 | a-interval | UNSAT | 12,14,16 | 0.91 | 0.91 |
| 2 | a-interval | SAT | 10,12,14,16 | 0.56 | 0.56 |
| 2 | b-table | UNSAT | 10,12,14,16 | 0.86 | 0.86 |
| 2 | b-table | SAT | 10,12,14,16 | 1.00 | 1.00 |
| 2 | b2-cover | UNSAT | 10,12,14,16 | 0.59 | 0.59 |
| 2 | b2-cover | SAT | 10,12,14,16 | 0.53 | 0.53 |
| 2 | c-power | UNSAT | 10,12,14 | 1.09 | 1.09 |
| 2 | c-power | SAT | 10,12,14 | 1.13 | 1.13 |
| 2 | d-sqmul | UNSAT | 10,12,14 | 0.91 | 0.91 |
| 2 | d-sqmul | SAT | 10,12,14 | 1.07 | 1.07 |
| 2 | d2-mux | UNSAT | 10,12,14,16 | 1.00 | 1.00 |
| 2 | d2-mux | SAT | 10,12,14,16 | 0.99 | 0.99 |
| 3 | a-interval | UNSAT | 10,12,14,16 | 0.51 | 0.48 |
| 3 | a-interval | SAT | 10,12,14 | 0.25 | 0.17 |
| 3 | b-table | UNSAT | 10,12,14 | 0.80 | 0.54 |
| 3 | b-table | SAT | 10,12,14 | 1.06 | 0.71 |
| 3 | b2-cover | UNSAT | 10,12,14,16 | 0.25 | 0.23 |
| 3 | b2-cover | SAT | 10,12,14 | 0.23 | 0.16 |
| 3 | c-power | UNSAT | 10,12 | 0.94 | 0.63 |
| 3 | c-power | SAT | 10,12 | 1.69 | 1.13 |
| 3 | d-sqmul | UNSAT | 10,12 | 1.29 | 0.86 |
| 3 | d-sqmul | SAT | 10,12 | 2.06 | 1.37 |
| 3 | d2-mux | UNSAT | 10,12 | 1.29 | 0.86 |
| 3 | d2-mux | SAT | 10,12 | 1.72 | 1.15 |

## Reading

* At equal factor-base size, no algebraic encoding needed fewer conflicts than the interval factor base on UNSAT targets. The
  closest are b2-cover (the subgroup written as a table with short prefix clauses): 1.2x to 1.7x more at m = 2 (12 to 16 bits), and 1.9x, 1.1x, 0.6x, 0.7x at
  m = 3 (10 to 16 bits; at 14 and 16 bits the m = 3 ratios are below 1, but the formulas are 5 to 6 times larger and each job 8 to 10 times slower in wall time, 65 to 98 s against
  8 to 10 s). The explicit table with full-length clauses (b-table) is 7x to 13x worse, and the gap grows with the field.
* The two truly algebraic membership circuits are the worst: c-power (x^k = 1) 44x to 66x more UNSAT conflicts at m = 2 (12, 14 bits)
  and 27x at m = 3 (12 bits), d-sqmul 64x to 111x at m = 2 and 19x at m = 3 (12 bits, with 2 of 6 jobs timing out), and they time out beyond
  14 bits (m = 2) and 12 bits (m = 3). The exponent mux (d2) is 3x to 18x worse at m = 2 and 1.9x to 4.4x at m = 3.
* Conflicts against the candidate count FB^m: a-interval needs about 0.8 to 1.0 conflicts per candidate at m = 2 (12 to 16 bits) and 1 to 5 at
  m = 3 (4.7 at 10 bits), the enumeration behaviour already reported in the README; b-table 6.5 to 12 (m = 2) and 13 to 48 (m = 3), c-power 26 to 52 (m = 2), d-sqmul 59 to 88 (m = 2, 12 to 14 bits).
  Only b2-cover reaches the interval level (0.95 to 1.4 at m = 2 for 12 to 16 bits, 0.6 to 2.1 at m = 3 for 12 to 16 bits; 3.7 and 8.8 at 10 bits). Nothing is below 0.6 per candidate, nor below the
  enumeration bound in any scaling sense.
* Scaling (slopes of log2 geo-mean conflicts per bit of field size, three or four sizes, a few finished runs per cell, so +-0.15 at best, and the
  decomposable/not mix changes from size to size): at m = 2 UNSAT a-interval 0.91, b-table 0.86, b2-cover 0.59, c-power 1.09 (10 to 14 bits), d-sqmul 0.91
  (10 to 14), d2-mux 1.00. Since ell = L/2, this is the same number per bit of m*ell. No variant has a slope clearly below the interval
  baseline's; the 0.59 of b2-cover comes from a first point (10 bits) that is not UNSAT for the baseline, and is not a trustworthy difference.
  At m = 3 the baselines' slopes (0.51 UNSAT interval, 0.25 b2-cover) rest on ell growing only from 3 to 5, with |FB| = 5, 9, 16, 16, and are flat
  because FB is tiny; c-power and the exponent variants (two sizes only) are 0.9 to 1.3.
* Why: partial assignments of the leaves do not make the group-law equation propagate better when H is a subgroup; the solver still branches on the
  leaf bits and the carries/quotients of the modular products. The exponent forms replace an L-bit unknown by an ell-bit one but then have to compute x = g^j
  with L-bit modular multiplications inside the formula, which is a larger search space, not a smaller one; the table form at best recovers the
  interval solver's work.
