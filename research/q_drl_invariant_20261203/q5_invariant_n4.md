# n = 4 invariant-coordinate cell: q = 3 (corrected), q = 5 (degenerate), q = 7 (clean)

**Kind.** Measurement of the n = 4 cell of the Q-representation degree-of-regularity study at a
non-collapsed prime. Sage only; no repository files were modified. Scripts:
`/Volumes/SSD990/llm/tmp/opencode/qn4/`. Study context:
`research/q_drl_invariant_20261203/` in the worktree
`/Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130`.

**Supersedes** the earlier version of this note. Two bugs in the n = 4 split were found while
rerunning at q = 7 and are corrected here; the q = 3 invariant row below is recomputed with the fix
(it changes from 45 to 46 solutions and from a 5-element to a 10-element GB). The standard-system
rows are unaffected (they never used the split).

## 1. Status of the three cells

| cell | field | factor base | target | status |
|:--|:--|:--|:--|:--|
| q = 3 | `F_81` | 2 points (`X = ±1`) | 2-torsion | degenerate, but measurable |
| q = 5 | `F_625` | order-4 points | none admissible | **empty cell** |
| q = 7 | `F_2401` | order 4/616 | generic | **clean cell** |

### 1.1 q = 5 is empty (`q5_setup.sage`, `q5_tgt.sage`, `lamprobe.sage`)

`F_625 = GF(5^4)`. All **150** admissible `lam` (lam and 1-lam squares, `1+a != 0`, `j != 0,1728`)
give the same pathology: the four points `phi^{-1}(a)`, `a in F_5^*`, **all have order 4**
(`lamprobe.sage`, best over 150 lambdas: max order 4). Hence the factor base lies in `E[4]`, and every
4-fold sum is 4-torsion. Enumerating all 35 multisets x 16 sign patterns = 560 configurations:
each target is either 2-torsion (`x(R) in {0,1,lam}`), the phi-pole (`x(R) = -a`), or has
`x(R) = a`, i.e. `u_R = 0`. All 128 configurations that pass the first two filters have `u_R = 0`,
which is inadmissible because `Q_5 = P_5/(X1...X5)^4` is not defined at `X5 = 0`. **q = 5 has no
cell.** The cause is structural, not a bad lambda: `Z = a^2 + a^{-2}` takes only the values `{2,3}`
on `F_5^*`, and the phi-image of `F_5^*` is a small torsion subgroup.

### 1.2 The q = 7 cell (`q7_setup.sage`)

| item | value |
|:--|:--|
| field | `F_2401 = GF(7)[h]/(h^4 + 5h^2 + 4h + 3)` |
| curve | `y^2 = x^3 - (1+lam)x^2 + lam x`, `lam = 4h^3 + h^2 + 6` |
| `a = sqrt(lam)` | `2h^3 + 3h^2 + 4h` |
| `b = sqrt(1-lam)` | `2h^3 + 5h^2 + 4h + 4` |
| `t = b/(1+a)` | `2h^2 + 5h + 3` |
| `k = 1/t` | `2h^2 + 2h + 2` |
| j | `h^3 + 4h^2 + 2h + 3` (generic) |
| `#E(F_2401)` | 2464 |
| factor-base orders | `a = 1,6 -> 4`; `a = 2,3,4,5 -> 616` |
| target | `(a1,a2,a3,a4) = (1,2,3,4)`, all y-signs `+` |
| `u_R` | `2h^3 + 2h^2 + 6h + 5` |
| `x(R)` | `2h^3 + 3h^2 + 6h + 2` (not 2-torsion, not the phi pole) |

`S_3` validated against the group law on 5 point pairs. `Z(a) in {2,6}` on the factor base, so
`(sigma1, sigma2)` still takes only a few values (this is a q = 7 limitation, not the q = 3 collapse).

## 2. Q_5 over F_2401 (`q7_q5fit.sage`)

Same engine and the same 32-term support as before (transferred from
`research/semaev_full_counts_20261130/q5.json`); `Q_5 = P_5/(X1...X5)^4` with
`P_5 = (k-X1)^8...(k-X5)^8 S_5(phi^{-1}(X))`, `S_4 = Res_X(S_3,S_3)`, `S_5 = Res_X(S_3,S_4)`.

Sample filter: all `Z_i` distinct **and** `Q5num(permutation) == Q5num(X)` (the q = 3 lesson).
46 samples; 32x32 matrix rank 32; **all 14 held-out and all 10 fresh residuals zero**;
**all 32 coefficients nonzero** (over F_81 three had vanished, a small-field accident).
Coefficient list: `/Volumes/SSD990/llm/tmp/opencode/qn4/q7coef.sage`.

Cross-check of the engine (unchanged from the first note, `d_crossprime.sage`): at p = 10007, lam = 6
it reproduces the repository's `q5.json` coefficients exactly.

## 3. The n = 4 split (corrected)

With `E = e_4 = X1X2X3X4`, `s_j` elementary in `X_i^2`, `e_4 = E^2`, the four-point dictionary is
inverted by

```text
s3 = (w1 E - sigma1) E^2 / (E^2 - 1),   s1 = w1 E - s3,   s2 = w0 E - 1 - E^2,
```

and the consistency equation is the self-reciprocal octic

```text
E^8 - w0 E^7 + (sigma2+1) E^6 + (w0 - sigma1 w1) E^5
    + (sigma1^2 + w1^2 + sigma2 - 1) E^4
    + (w0 - sigma1 w1) E^3 + (sigma2+1) E^2 - w0 E + 1 = 0
```

(8 in E, 16 terms). Lifting to the fifth (target) point:

```text
Sigma1 = sigma1 + z,  Sigma2 = sigma2 + z sigma1,  Sigma3 = sigma3 + z sigma2,   z = u^2 + u^{-2}
W0     = (w0 + u^2 w1)/u,        W1 = (w1 + u^2 w0)/u
sigma3 = s3 - (n-1) s1 + (s1 + s2 s3 + s1 s2 - 3 s3)/e_n     (n = 4, e_4 = E^2)
```

**Corrections to the previous note.** (i) The `- u E` term previously carried by `W1` is wrong: the
odd sum for five points includes `s5 = u^2 e_4`, which cancels it exactly — `W1 = (w1+u^2 w0)/u`.
(ii) The hand-derived `sigma3` was missing the two-inversion terms; the closed form above is
checked against a direct expansion (and, at q = 7, against Newton's identities on five variables).
With both fixes **every** invariant image of a standard solution now lies in the invariant solution
set (`q7_inv2.sage`: `missing: []`; `q3_inv3.sage`: `missing: []`).

Elimination: `Res_E(Q_5 numerator, octic)`. `Q_5`'s numerator has E-degree 16 (225 terms at q = 7,
210 at q = 3). The 24x24 resultant was not expanded; the F_q solution set is computed pointwise by
`gcd(num(E), octic(E)) != 1`, and the GB is that of the same ideal (the system contains `x_i^q - x_i`,
so it is radical and determined by its rational points — the reduced GB is identical).

## 4. Both systems, both cells

Standard system: `P_5(a1..a4,u_R) = 0` evaluated on `F_q^4`, interpolated mod the field equations,
4 scalar components over `F_q` + `a_i^q - a_i`. Invariant system: the split above + `sigma^q - sigma`.

| cell | system | variables | GB elements | GB degrees | max deg | F_q solutions |
|:--|:--|:--|--:|:--|--:|--:|
| q = 3, F_81 | standard | `a1..a4` | 15 | ten of 3, five of 4 | 4 | 28 (8 nonzero) |
| q = 3, F_81 | **invariant** | `sigma1,sigma2,w0,w1` | **10** | `2,2,3,3,3,3,3,3,3,3` | **3** | 46 (1 valid) |
| q = 7, F_2401 | standard | `a1..a4` | 71 | 3x6, 22x7, 26x8, 15x9, 7x10 | 10 | 400 (320 nonzero) |
| q = 7, F_2401 | **invariant** | `sigma1,sigma2,w0,w1` | **9** | `3,3,4,5,5,7,7,7,7` | **7** | 642 (2 valid) |

Validity, q = 7 (`q7_inv2.sage`): the 320 nonzero standard solutions have exactly **2** distinct
invariant images, `(5,6,4,4)` and `(6,4,1,1)`; both are in the 642-point invariant set (after the
fix). So **2 valid, 640 extraneous, valid:extraneous = 1:320**.

Validity, q = 3 (`q3_inv3.sage`): 8 nonzero standard solutions, **1** image `(2,0,1,1)`, which is in
the 46-point set: **1 valid, 45 extraneous, 1:45**.

## 5. Reading the numbers

1. **The GB comparison favours the invariant system, consistently.** q = 3: 10 elements max degree 3
   against 15 elements max degree 4. q = 7: 9 elements max degree 7 against 71 elements max degree 10.
   The invariant GB even contains low-degree elements (`2,2` at q = 3; `3,3,4` at q = 7) that the
   standard system does not have. If the metric were GB size or degree of regularity alone, the
   invariant route wins at both primes.
2. **Exactness collapses as q grows, in absolute terms.** 1 valid of 46 at q = 3; 2 of 642 at q = 7.
   The extraneous fraction falls (55% -> 27% of the cube) but the absolute count rises as `~q^4/4`,
   because the elimination only asks "does some `E` in the algebraic closure satisfy the octic and
   `Q_5 = 0`". The missing condition is that the quartic `prod(T - y_i)` (equivalently the quintic
   for the five points) **splits over F_q** — that is what separates a genuine factor-base
   decomposition from a formal one. It is a splitting/2-descent condition, not a polynomial equation
   of low degree, so it cannot be folded into the GB cheaply.
3. **The small-q factor base is still partly collapsed at q = 7.** `Z(a) in {2,6}` for all six
   factor-base points, so `(sigma1, sigma2)` take only a handful of values. The q = 7 cell therefore
   tests the *elimination*, not the separation power of the invariants. Only q >= 11 (where
   `Z` takes ~(q-1)/4 >= 4 values) would test the latter.

## 6. Go / no-go for n = 5 / Q_6

**No-go as a solver claim, on these numbers.** The invariant system is a genuinely smaller object
(9 GB elements, max degree 7, against 71 elements, max degree 10 at q = 7), but it is not a *solving*
system: at q = 7 it returns 642 candidates of which 2 lift, so a solver would spend its time on
640 extraneous points and still need a splitting filter. The n = 3 cell's 1:2 ratio does not survive;
the trend is 1:2 (n = 3) -> 1:45 (n = 4, q = 3) -> 1:320 (n = 4, q = 7).

**What would change the verdict.** The bottleneck is the E-elimination, not the Q_5 encoding. A
variant worth one measurement is to add the *splitting* condition for `s1,s2,s3` (the four-point
quartic must have all roots in `F_q`) — i.e. keep the invariant GB but intersect with the image of the
factor base. If that intersection can be written as a small number of low-degree equations (e.g. via
the 2-descent coordinates), the invariant route becomes interesting again; if it needs a generic
splitting test, the route is a filter and not a solver, and the 396-term Q_6 build is not justified.

**If n = 5/Q_6 is built anyway**, the pieces that transfer are: support-only transfer of the 396
monomials from `research/semaev_full_counts_20261130/q6.json`, the distinct-`Z_i` plus
permutation-invariance sample filter, the monic-resultant normalisation, and the self-reciprocal
relation trick (`E`-degree `2(n-1)`; for n = 5 the relation becomes a degree-10 self-reciprocal
polynomial in `e_5`).

## 7. Gaps and limits

- The elimination resultant is not expanded (24x24 determinant in four variables). Reported GBs are
  the reduced GBs of the same radical ideals, obtained from the rational point sets; the resultant's
  own degree and term count are still missing.
- One curve and one target per cell. At q = 7 there are 1486 usable (multiset, sign) targets
  (`q7_setup.sage`); the chosen one is the first with `(1,2,3,4)`.
- q = 5 is reported as an empty cell, not as a measurement. The claim "all 150 lambdas give order-4
  factor base points" is empirical over the 150 admissible lambdas of F_625.
- No degree-of-regularity claim: at q = 3 both systems are field-equation-dominated (max degree 3 vs
  4); at q = 7 the standard max degree 10 is genuine, but the invariant side still carries a
  splitting deficiency that the GB degrees do not see.

## 8. Script index

| script | produces |
|:--|:--|
| `q5_setup.sage` | q = 5 field, lambda, S_3 check, target enumeration (empty) |
| `q5_tgt.sage`, `lamprobe.sage` | q = 5 order-4 proof over all lambdas; q = 7 lambda scan |
| `q7_setup.sage` | q = 7 field, lambda, orders, target, S_3 check |
| `q7_q5fit.sage` | Q_5 collocation over F_2401 -> `q7coef.sage` |
| `q7_inv2.sage` | q = 7 invariant system, GB, validity count |
| `q3_inv3.sage` | q = 3 invariant system recomputed with the corrected split |
| `g4_std.sage` | q = 3 standard system (28 zeros, GB 15, max 4) |
| `q7_sys.sage` | q = 7 standard system (400 zeros, GB 71, max 10) |
| `f_q5fit.sage`, `d_crossprime.sage`, `b_q4check.sage` | Q_5 / Q_4 engine validation |
| `scheck2.sage`, `sigmaform.sage`, `wcheck.sage` | split-formula checks (Newton, resultant, W0/W1) |
