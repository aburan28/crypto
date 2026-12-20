# Torsion symmetry on twisted Edwards curves (FGHR 2014), as SAT

Idea tested: on a twisted Edwards curve with rational 2-torsion, the summation polynomials in
the $y$-coordinate are invariant under translation by $T_2 = (0, -1)$, which maps $y \to -y$;
written in invariants they shrink, and Faugère, Gaudry, Huot and Renault use this to cut the
Gröbner-basis cost by about $2^{m-1}$. Question here: does it help a SAT solver?

Code: `pdpsat/edwards.py` (curves, group law, Weierstrass model, $S_3$/$S_4$, five encodings,
brute force, runner). Tests: `python3 -m unittest tests.test_edwards` (10 tests, about 13 s).
Raw data: `results/edwards.jsonl` (272 jobs). All runs used CaDiCaL 1.9.5, one job at a time
on one core, a 300 s per-job process timeout. Every finished job agreed with brute force, and no
spurious model was produced.

## Curves

$x^2 + y^2 = 1 + d x^2 y^2$ with $d$ a non-square, so the curve is complete. Any twisted
$a x^2 + y^2 = 1 + d x^2 y^2$ with $a$ a square maps to this form by $x \to \sqrt a\, x$, and
$y$ does not change. $T_4 = (1, 0)$ has order 4, $T_2 = 2T_4$, and $E(\mathbf F_p) \cong \mathbf Z/4N$
with $N$ prime (cofactor $h = 4$). The curves come from the SHA-256 `Rng` (`pdpsat/edwards/curve/<bits>`),
the targets are $R = kG$ in the order-$N$ subgroup (`pdpsat/edwards/target/<bits>/<t>`), and the
baseline runs on the short Weierstrass model of the same curve (through Montgomery; the map is
checked as a homomorphism in the tests).

| bits | p | d | N (#E = 4N) |
|---|---|---|---|
| 12 | 2633 | 2079 | 647 |
| 14 | 10627 | 9222 | 2659 |
| 15 | 29917 | 20811 | 7477 |
| 16 | 51151 | 32193 | 12743 |
| 18 | 232307 | 157578 | 57881 |
| 20 | 1007971 | 365127 | 251831 |

## The polynomials

$y$ is invariant under negation, so it plays the role of Weierstrass $x$. Eliminating $x$ with
sympy and dropping the extraneous factor $d y_1^2 y_2^2 - 1$ gives

$$S_3 = d\,y_1^2 y_2^2 y_3^2 - d\,(y_1^2y_2^2 + y_1^2y_3^2 + y_2^2y_3^2) + (y_1^2 + y_2^2 + y_3^2) + 2(d-1)\,y_1y_2y_3 - 1 .$$

It is invariant under $S_3$ and the even sign changes. In the invariants $w_i = y_i^2$,
$z = y_1y_2y_3$ (with $z^2 = w_1w_2w_3$) it is **linear**: $d\,e_3(w) - d\,e_2(w) + e_1(w) + 2(d-1)z - 1$.

| polynomial (target fixed) | unknown slots | monomials | max degree per point |
|---|---|---|---|
| Weierstrass $S_3$, symmetric (baseline) | $e_1, e_2$ of $x$ | 6 (13 plain, 3 slots) | 2 in $x_i$ |
| Edwards $S_3$ in $e_1, e_2$ of $y$ (`edy`) | $e_1^2, e_2^2, e_2, 1$ | 4 (9 plain) | 2 in $y_i$ |
| invariants $s = w_1 + w_2$, $z = y_1y_2$ (`invw-z`) | $s, z^2, z, 1$ | 4 | 1 in $w_i$ (plus witness $z$) |
| $z$ eliminated: $S_3(\cdot, y_R) S_3(\cdot, -y_R)$ in $s, q = w_1w_2$ (`invw`, `invy-T2`) | $s^2, sq, q^2, s, q, 1$ | 6 | 2 in $w_i$, 4 in $y_i$ |
| Weierstrass $S_4$ in $e_1, e_2, e_3$ (baseline, `direct`) | | 35 | 4 |
| Edwards $S_4$ in $e_1, e_2, e_3$ of $y$ (`edy`, $m = 3$) | | 25 (35 plain) | 4 |
| $S_4 = A(s_1, s_2, s_3) + z B(s_1, s_2, s_3)$, $s_k = e_k(w)$ (`invy`) | | 14 (A: 10, B: 4) | 4 in $y_i$ |
| $A^2 - s_3 B^2$ (`invw`, $m = 3$) | | 35 | 4 in $w_i$ |

The $z$-free form has exactly the shape of Weierstrass $S_3$ in $x$. That is expected: $w = y^2$
is a coordinate on the 2-isogenous curve $E/\langle T_2\rangle$, so the invariant encoding is
Semaev's polynomial on the quotient curve.

## Relations modulo torsion

A solution in $w$ fixes each point only up to $T_2$, so it gives $R = \pm P_1 \pm P_2 + T$ with
$T \in \{O, T_2\}$: a relation in $E/\langle T_2\rangle$. Multiplying by $h = 4$ kills $E[4] \ni T_2$,
so $hR = \pm hP_1 \pm hP_2$ with every term in $\langle G\rangle$. Since $\gcd(h, N) = 1$ this is a
valid relation among the unknowns $\log_G(hP_i)$, and $\log_G(hR) = h \log_G R$. The test
`test_relation_mod_torsion_gives_dlp_relation` checks this. Only $T_2$ acts on $y$; $T_4$ maps
$y \to -x$. Relations modulo all of $E[4]$ would need a second call per target with
$y_R' = x(R)$, which was not run.

Expected decompositions per target, as an average over 30 targets (12 at 20 bits) by brute
force. The heuristic is $n^m 2^{m-1}\cdot 2/(m!\,\#E)$ for exact decompositions, twice that
modulo $T_2$, and $h = 4$ times that modulo $E[4]$:

| m | bits | n | heuristic exact | x-FB exact / mod $T_2$ / mod $E[4]$ | y-FB exact / mod $T_2$ / mod $E[4]$ | w-FB mod $T_2$ / mod $E[4]$ |
|---|---|---|---|---|---|---|
| 2 | 12 | 33 | 0.84 | 0.60 / 1.40 / 2.90 | 1.00 / 1.93 / 3.33 | 1.40 / 3.00 |
| 2 | 14 | 69 | 0.90 | 1.10 / 2.30 / 4.27 | 0.77 / 1.40 / 3.00 | 2.13 / 4.30 |
| 2 | 16 | 136 | 0.73 | 0.73 / 1.60 / 3.10 | 0.80 / 1.77 / 3.33 | 1.43 / 2.77 |
| 2 | 18 | 247 | 0.53 | 0.37 / 0.97 / 1.73 | 0.60 / 1.20 / 2.27 | 1.17 / 2.10 |
| 2 | 20 | 509 | 0.51 | 0.25 / 1.00 / 1.83 | 0.92 / 1.00 / 2.17 | 1.50 / 2.17 |
| 3 | 12 | 9 | 0.38 | 0.57 / 0.97 / 1.87 | 0.50 / 0.67 / 1.43 | 0.67 / 1.40 |
| 3 | 15 | 21 | 0.41 | 0.40 / 0.70 / 1.53 | 0.57 / 0.87 / 1.50 | 0.70 / 1.60 |

## Encodings and factor bases

Every factor base has the same number $n$ of elements: $n$ is the number of points with
$x_W < 2^\ell$ on the Weierstrass model, $\ell = L/m$, and these points are the baseline's factor
base. Each encoding has a table (one clause per non-member value below $2^{\text{width}}$) and the
order $u_1 \le u_2 \le \dots$.

- `weier`: the baseline. `encode.py` with symmetric $S_3$ and the table option ($m = 3$: direct
  $S_4$). It finds exact decompositions.
- `edy`: unknowns $y_i$, the $n$ smallest admissible $y$ (with $y \ne 1$ and $(1-y^2)/(1-dy^2)$ a
  square), and $S_3$ in $e_1, e_2$. It finds exact decompositions. The translate $P + T_2$ has
  $y' = p - y$, which is never small, so a small-$y$ factor base holds one representative of each
  $T_2$-orbit $\{y, -y\}$, the one in $[0, p/2)$. This is the canonical choice.
- `invy-T2`: the same unknowns and factor base as `edy`, with the $z$-free polynomial evaluated at
  $w_i = y_i^2$. It accepts targets $R$ and $R + T_2$ in one call (decompositions modulo $T_2$).
- `invw`: unknowns $w_i = y_i^2$, the $n$ smallest admissible $w$, each standing for the class
  $\{\pm P, \pm P + T_2\}$; $z$-free polynomial. It finds decompositions modulo $T_2$. Only about a
  quarter of the $w$ values are admissible, against half of the $y$ values, so the unknowns are
  1 to 2 bits wider.
- `invw-z`: unknowns $w_i$ plus the free $L$-bit witness $z$ with $z^2 \equiv w_1w_2$, and the
  linear form. Because $z$ may be either square root, its solution set is also "modulo $T_2$".
- $m = 3$: `edy`, `invy` (the same $S_4$ written as $A(s) + zB(s)$ with $y$ unknowns, so the same
  solutions) and `invw` ($A^2 - s_3B^2$ in $w$, modulo $T_2$).

## Results

Targets 0 to 5 for each cell. "UNSAT confl / n^m" is the geometric mean of the UNSAT conflict
counts divided by the number of candidate multisets up to $m!$. "total confl / SAT found" is the
figure of merit, conflicts per relation: the sum of conflicts over finished targets divided by
the number of targets that gave a relation. A "(+to)" means timed-out runs are left out, which
flatters that cell. "decomps" is the brute-force number of decompositions, summed over the
finished targets, in the variant's own sense (exact or modulo $T_2$).

| m | bits | variant | mode | deg | width | n=FB | sat/unsat/to | decomps (sum over targets) | agree | geo confl UNSAT | UNSAT confl / n^m | geo confl all | total confl / SAT found | median t (s) | vars / clauses |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 12 | weier | exact | 2 | 6 | 33 | 0/6/0 | 0 | yes | 2,082 | 1.91 | 2,082 | - | 0.26 | 1,432 / 8,291 |
| 2 | 12 | edy | exact | 2 | 7 | 33 | 3/3/0 | 4 | yes | 1,778 | 1.63 | 1,501 | 3,078 | 0.12 | 1,414 / 8,385 |
| 2 | 12 | invy-T2 | T2 | 4 | 7 | 33 | 5/1/0 | 8 | yes | 2,144 | 1.97 | 2,006 | 2,813 | 0.44 | 5,669 / 33,801 |
| 2 | 12 | invw | T2 | 2 | 8 | 33 | 3/3/0 | 5 | yes | 2,474 | 2.27 | 1,655 | 3,823 | 0.28 | 2,617 / 15,996 |
| 2 | 12 | invw-z | T2 | 1 | 8 | 33 | 3/3/0 | 5 | yes | 626,910 | 575.68 | 439,144 | 1,037,002 | 69.34 | 1,669 / 9,918 |
| 2 | 14 | weier | exact | 2 | 7 | 69 | 4/2/0 | 7 | yes | 5,543 | 1.16 | 4,347 | 7,236 | 0.73 | 1,985 / 11,734 |
| 2 | 14 | edy | exact | 2 | 8 | 69 | 2/4/0 | 4 | yes | 7,614 | 1.60 | 6,015 | 20,525 | 0.74 | 1,936 / 11,818 |
| 2 | 14 | invy-T2 | T2 | 4 | 8 | 69 | 4/2/0 | 10 | yes | 9,725 | 2.04 | 5,057 | 12,096 | 3.70 | 7,441 / 44,729 |
| 2 | 14 | invw | T2 | 2 | 8 | 69 | 5/1/0 | 13 | yes | 5,089 | 1.07 | 3,160 | 6,446 | 0.58 | 2,851 / 17,460 |
| 2 | 14 | invw-z | T2 | 1 | 8 | 69 | 1/0/1 | 4 | yes | - | - | 627,150 | 627,150 (+to) | 71.26 | 1,930 / 11,368 |
| 2 | 16 | weier | exact | 2 | 8 | 136 | 3/3/0 | 4 | yes | 22,962 | 1.24 | 21,400 | 55,578 | 5.44 | 2,866 / 17,482 |
| 2 | 16 | edy | exact | 2 | 9 | 136 | 4/2/0 | 5 | yes | 19,641 | 1.06 | 13,176 | 20,710 | 2.35 | 2,866 / 18,305 |
| 2 | 16 | invy-T2 | T2 | 4 | 9 | 136 | 5/1/0 | 8 | yes | 19,530 | 1.06 | 16,566 | 23,285 | 16.94 | 10,192 / 62,587 |
| 2 | 16 | invw | T2 | 2 | 9 | 136 | 5/1/0 | 7 | yes | 16,514 | 0.89 | 10,986 | 15,315 | 6.38 | 3,970 / 25,092 |
| 2 | 18 | weier | exact | 2 | 9 | 247 | 1/5/0 | 1 | yes | 56,352 | 0.92 | 40,010 | 292,429 | 22.16 | 3,380 / 20,858 |
| 2 | 18 | edy | exact | 2 | 9 | 247 | 4/2/0 | 5 | yes | 63,338 | 1.04 | 41,409 | 65,982 | 10.93 | 2,974 / 18,769 |
| 2 | 18 | invy-T2 | T2 | 4 | 9 | 247 | 5/1/0 | 7 | yes | 193,676 | 3.17 | 69,721 | 99,037 | 53.78 | 10,696 / 65,815 |
| 2 | 18 | invw | T2 | 2 | 10 | 247 | 5/1/0 | 8 | yes | 55,317 | 0.91 | 33,554 | 42,726 | 18.01 | 4,843 / 31,406 |
| 2 | 20 | weier | exact | 2 | 10 | 509 | 1/5/0 | 1 | yes | 219,965 | 0.85 | 218,678 | 1,315,435 | 101.80 | 4,238 / 26,729 |
| 2 | 20 | edy | exact | 2 | 10 | 509 | 4/2/0 | 6 | yes | 252,017 | 0.97 | 133,799 | 227,292 | 45.60 | 3,669 / 23,706 |
| 2 | 20 | invy-T2 | T2 | 4 | 10 | 509 | 3/0/3 | 6 | yes | - | - | 84,559 | 160,238 (+to) | 166.28 | 12,724 / 78,428 |
| 2 | 20 | invw | T2 | 2 | 12 | 509 | 5/1/0 | 12 | yes | 209,234 | 0.81 | 75,933 | 118,989 | 77.17 | 6,370 / 46,297 |
| 3 | 12 | weier | exact | 4 | 4 | 9 | 3/3/0 | 3 | yes | 1,763 | 2.42 | 1,540 | 3,345 | 1.59 | 29,445 / 175,020 |
| 3 | 12 | edy | exact | 4 | 4 | 9 | 3/3/0 | 6 | yes | 1,992 | 2.73 | 1,563 | 3,819 | 0.77 | 20,636 / 122,973 |
| 3 | 12 | invy | exact | 4 | 4 | 9 | 3/3/0 | 6 | yes | 1,040 | 1.43 | 1,060 | 2,167 | 0.33 | 11,198 / 66,624 |
| 3 | 12 | invw | T2 | 4 | 5 | 9 | 4/2/0 | 5 | yes | 1,094 | 1.50 | 1,147 | 1,736 | 1.28 | 40,354 / 238,574 |
| 3 | 15 | weier | exact | 4 | 5 | 21 | 2/4/0 | 3 | yes | 4,817 | 0.52 | 3,604 | 11,857 | 17.07 | 45,760 / 275,435 |
| 3 | 15 | edy | exact | 4 | 6 | 21 | 3/3/0 | 6 | yes | 9,639 | 1.04 | 9,497 | 37,795 | 16.65 | 42,109 / 252,949 |
| 3 | 15 | invy | exact | 4 | 6 | 21 | 3/3/0 | 6 | yes | 9,620 | 1.04 | 5,667 | 14,572 | 9.46 | 23,694 / 142,225 |
| 3 | 15 | invw | T2 | 4 | 7 | 21 | 4/2/0 | 4 | yes | 11,363 | 1.23 | 5,224 | 9,546 | 33.53 | 75,528 / 450,916 |

At 16 bits there are 30 targets (0 to 29) to reduce the noise in the SAT/UNSAT split:

| m | bits | variant | mode | deg | width | n=FB | sat/unsat/to | decomps (sum over targets) | agree | geo confl UNSAT | UNSAT confl / n^m | geo confl all | total confl / SAT found | median t (s) | vars / clauses |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 16 | weier | exact | 2 | 8 | 136 | 18/12/0 | 22 | yes | 19,530 | 1.06 | 10,854 | 25,499 | 3.98 | 2,824 / 17,203 |
| 2 | 16 | edy | exact | 2 | 9 | 136 | 18/12/0 | 24 | yes | 21,323 | 1.15 | 13,986 | 27,397 | 3.95 | 2,848 / 18,169 |
| 2 | 16 | invy-T2 | T2 | 4 | 9 | 136 | 24/6/0 | 53 | yes | 54,131 | 2.93 | 11,397 | 35,057 | 7.92 | 10,156 / 62,338 |
| 2 | 16 | invw | T2 | 2 | 9 | 136 | 24/6/0 | 43 | yes | 21,425 | 1.16 | 7,161 | 15,418 | 3.12 | 3,958 / 25,001 |

Pooled over all $m = 2$ jobs at 14 to 20 bits (48 jobs per variant): the conflicts per relation in
units of $n^2$ are 1.70 for `weier`, 1.54 for `edy`, 1.82 for `invy-T2` (3 timeouts at 20 bits left
out) and **0.84 for `invw`**. The fraction of targets that gave a relation is 0.50, 0.58, 0.75 and
0.81. The fitted slope of $\log_2(\text{conflicts})$ against $\log_2 n$, $m = 2$, all finished runs,
is 1.70 (weier), 1.62 (edy), 1.51 (invy-T2) and 1.47 (invw); UNSAT runs alone give 1.70, 1.77, 2.31
and 1.60.

## Verdict

- **Exponent: unchanged.** At equal $|FB|$, an UNSAT refutation costs $0.8$ to $1.2\,n^2$
  conflicts from 14 to 20 bits for `weier`, `edy` and `invw` alike, the same enumeration bound as
  the rest of this repository. Neither the Edwards model nor the torsion invariants make the
  solver search less per candidate.
- **Formula: smaller, but this does not matter.** Edwards $S_3$ in $y$ has 4 monomials against 6,
  with about as many clauses (11 % fewer at 18 and 20 bits, 5 % more at 16 bits, where $y$ needs one more bit). For $m = 3$, $S_4$ in invariants has 14 monomials against 25 (`edy`)
  and 35 (Weierstrass), and about half the clauses of `edy`. The conflict counts are the same (`invy`
  and `edy` at 15 bits: 9,620 and 9,639 UNSAT). Only the time per conflict drops, by up to 2x.
- **Relations per conflict: up to 2x better from the quotient by $T_2$, not from a cheaper search.**
  `invw` keeps degree 2 (it is $S_3$ on $E/\langle T_2\rangle$) and accepts $R$ and $R + T_2$ in one
  call. So at the same conflicts per call it finds about twice the relations, and its pooled
  conflicts per relation are 2.0 times lower than the baseline's. Getting the same two targets by
  squaring in $y$ (`invy-T2`, degree 4) costs 2.5 to 3 times as many conflicts per UNSAT call at 16 and 18 bits and loses the gain.
  The gain is bounded by $|\langle T_2\rangle| = 2$, a constant. The rest of $h = 4$ would need the
  $T_4$ translate as a second target.
- **The witness form is unusable.** `invw-z` needs 600k to 770k conflicts at 12 bits, 300 times
  the others, and times out at 14 bits (1 of 2 finished). The free $z$ is search space, as with
  every witness in this repository.

So torsion symmetry gives a constant factor of 2 in relations per conflict, from relations
modulo $T_2$. It shrinks the formula without changing the conflict count, and it does not change
the exponent. The FGHR gain is a Gröbner-basis gain: there the degree of the ideal falls by
$2^{m-1}$. A CDCL solver that branches on the bits of the factor-base unknowns gains nothing
from a smaller polynomial.

Caveats: 6 targets per cell (30 at 16 bits); `invy-T2` timed out on 3 of 6 targets at 20 bits,
and `invw-z` was run only at 12 bits (6 targets) and 14 bits (2 targets, 1 timeout). $m = 3$ was
measured at 12 and 15 bits only, where $n = 9$ and $21$ are too small to fit an exponent.

## Reproduce

```sh
python3 -m unittest tests.test_edwards
python3 -m pdpsat.edwards bench        # m = 2 at 12-18 bits, m = 3 at 12 and 15 bits
python3 -m pdpsat.edwards bench-rel    # 16 bits, targets 6..29
python3 -m pdpsat.edwards bench-20     # m = 2 at 20 bits
python3 -m pdpsat.edwards report       # targets 0-5 table, then all targets
python3 -m pdpsat.edwards counts 16 2 8  # brute-force decomposition counts per target
```
