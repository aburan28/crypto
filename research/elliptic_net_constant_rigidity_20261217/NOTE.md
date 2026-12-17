# Why the constant of Zhang's elliptic-net L[1/2] algorithm is rigid, and what is not

Research note, 2026-12-17, OpenCode. Subject: K. Zhang, *Elliptic Curve Discrete
Logarithms in L[1/2] Time*, preprint of 16 Dec 2026 (`kzoacn/math`,
`preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026`,
read from the `build/*.tex` sources). Documentation arithmetic plus exact toy
checks (`structure_checks.py`, transcript beside it); no curve of cryptographic
size, no implementation, no measurement. Statements about the preprint are a
reading of a primarily AI-generated, unreviewed manuscript. `[pcc:unverified]`
throughout.

Prior lab work this note builds on: cryptanalysis PR #2970 (constant map
`c = 2 sqrt(e_node / (kappa nu))`, option lattice), PR #2973 (ZS-2: the
scale-group product does not concentrate), PR #2969 (ZS-1a: weight tables are
`Theta(B^2)`), crypto PRs #8503/#8529 (ideas, I1/I2 verification), and the
Delphi program's `reference/ZS2_CONSTANT_CLOSED.md`.

## 0. Update (same day): the half-line is not intrinsic

Section 6 (added after sections 1–5 and 7) shows by exact computation that
the multiplication quotient `Theta(Z^b,t)/Theta(Z,t)` has a theta expansion
with no half-line — a lattice theta over `phi^2` (rank 2, `b <= 5`, exact) or
`phi^3` (weight-1 coefficients, `b >= 6`, supported). The cone of (5.11) is an
artefact of expanding `1/Theta`. If the rank-3 form exists for all `b`, the
`n^{d/2}` factor and with it the constant `sqrt12` disappear (section 6).
Sections 1–5 remain correct as a description of the preprint's own schedule.

## 1. Result in one paragraph

The three numbers that make `c = sqrt12` — node count `Y^2`, frequency tuples
`Y^4`, and `d` interval restrictions per tuple — are each forced by one
algebraic fact about the *same* object, the regularised multiplication quotient
`C_{Y,v} = W_{Yv}/W_v` of the net: (i) its algebraic degree is `Y^2`
(division polynomial), which sets the series precision `K ~ Y^2` and hence the
nodes; (ii) at precision `K` its reciprocal-theta factor `1/Theta(Z,t)` has
Laurent index exactly `K` (checked exactly, §3 B2), and any exact
redundant-digit representation of a range-`R` index costs `R^2` frequency
tuples *independently of the radix* (§4), which gives `K^2 = Y^4` — so the
trunk option `fewer-levels` is not an open lever but is closed on paper; (iii)
each reciprocal theta carries one half-line (the signed cone of (5.11)), so the
`d` quotients per chain term give `d` intervals. Two things the preprint does
not say but which follow from its own identities: **(a)** off the zero set of
`W_v` the weight `Omega(v)` has a *single* denominator `W_v` (§3 A3), so the `d`
reciprocals come solely from the degeneration making the shifted columns
*independent* sections; telescoping them back would need genuine multiples
`[Y^j]R(S)` whose height, hence `S`-degree, is `Y^{2j}` — the degree and the
half-line count trade against each other and cannot both be small; **(b)** the
sphere sum may be multiplied by *any* weight `Phi(x)` that is nonzero at the
(unknown) solution without changing what it decides (§5) — a free design
parameter nobody has used, though it cannot clear the denominators, since
those vanish exactly at the solution. Net: within "net weight + sphere + nodal
degeneration + lattice Gaussian sums", `sqrt12` is rigid except through the
single lever ZS-2 already measured against (`smooth-cutoffs`); a drastic
reduction needs a replacement for the reciprocal theta, i.e. for the division
polynomial as the support-detecting weight. The only route to a lower constant
this note can name is in §6 and is a research question, not a plan.

## 2. The cost chain, read off the preprint

With `log2 Y = n/d`, `K` the series precision and `B` the digit radix
(`Y = B^g`, `log2 B ~ sqrt n`):

| quantity | value | set by | preprint reference |
|---|---|---|---|
| precision `K` | `>= 4Y^2` | weighted degree of `C_{Y,v}`: `l_Y = (Y^2-1)/2` in `(X_v, W_v^2)` | (3.6), (5.2) |
| nodes `N` | `<= SM Y^2` | `N = 1 + E_* + 3K r_0 J_0`, `J_0 = C^2 + 1`, all variables `<= C <= SM` | (7.4) |
| Laurent index of `1/Theta` at order `t^m` | exactly `+-m` | `nu = +-1` terms of (5.11) | §3 B2 |
| digit depth of that index | `2g = log_B K` | the index has range `K = Y^2` | table after (6.6) |
| frequency tuples | `(B^2 n^{O(1)})^{2g} = SM Y^4` | one period-`Theta(B^2)` table per level, shared by all coordinates | Prop. 8.1, ZS-1a |
| intervals per tuple | `<= d` | one slope half-line per quotient after (6.6) | Lemma 6.3 |
| per tuple | `SM n^{d/2}` | `prod_i (1 + 2 J_i)`, `J_i ~ log2 L ~ 2 log2 Y` | (9.3), (10.2) |

`log2 T = 6 n/d + (d/2) log2 n`, minimised at `d = sqrt(12 n / log2 n)`, giving
`sqrt12 X_n`. This reproduces PR #2970's map; nothing new so far.

## 3. Exact checks (`structure_checks.py`, all pass)

**A1.** Example 3.4 of the preprint (`y^2 = x^3 + x + 1` over `F_13`,
`P = (4,2)` of order 9, chain `0 < 1 < 4 < 9`): the printed table of the three
terms of `Omega(i)` at `i = 0, 1, 8, 9` and the values `10, 0, 0, 4` are
reproduced digit for digit from an independent implementation of the rank-one
net, the division polynomials `P_3, P_4` and the recurrences of §3.2, and the
regularised quotient (3.5). This is the first independent reproduction of that
table in the lab and validates the reading of (3.5)–(3.8).

**A2.** `Omega(i) != 0 <=> 9 | i` on `0 <= i < 40` (Proposition 3.2 at toy scale).

**A3 (single denominator).** Where `W_i != 0`,
`W_i * Omega(i) = sum_j W_{b_j i} W_{(A_{j+1}+A_j) i + 2} prod_{h != j,j+1} W_{A_h i + 1}^2`
holds for every `i < 40`. So, as a rational function on the universal ring,
`Omega(v) = N(v)/W_v` with `N(v)` a polynomial in nets and a single denominator
`W_v`. The regularisation (3.5) is the continuation through `W_v = 0`.

**A4.** At `W_i = 0`, `C_{b,i} = b X_i^{l_b}` for `b = 3, 5` ((3.8)).

**B1 (cone expansion).** With `Lambda(t) = prod (1-t^a)^3` and
`Theta(Z,t) = sum_l (-1)^l t^{T_l} Z^l`, the identity (5.11) in the form
`Lambda/Theta = [sum over nu != 0 of (-1)^nu chi(nu,k) t^{T_{nu+1} + nu k} Z^k] + Theta/(1-Z)`
is verified coefficientwise modulo `t^25` as Laurent polynomials in `Z`
(the `nu = 0` part is the finite paired piece of (5.12)).

**B2 (Laurent range).** For every `1 <= m <= 24`, the coefficient of `t^m`
in `Lambda/Theta` has Laurent support exactly `[-m, m-1]` (the `nu = 1` term
`t^{T_2 + k} Z^k = t^{1+k} Z^k` gives `Z^{m-1}`, the `nu = -1` term `t^{-k} Z^k`,
`k < 0`, gives `Z^{-m}`). Hence truncating
`1/Theta` at `t^K` *necessarily* produces the index `k = K`. This is the
quantity whose digit depth is `2g`.

**C.** `(radix^2)^{log_radix R} = R^2` for `R = 2^40` and radices
`2, 16, 2^10, 2^20` (floating check of an identity): the cost of exact
redundant-digit representation does not depend on the radix.

## 4. Why `fewer-levels` is closed on paper

PR #2970 lists `fewer-levels` (tuple exponent `4 -> 2`) as open, reading
Proposition 8.1's "`2g` low levels" as "two digit systems (`v` and `w = A_rad`)
per group" that might be merged. That reading does not match the preprint: `v`
and `w` are the two *redundant digits at one level* (`y = sum_j B^j (v_j + u w_j) + B^m z`,
(6.5)), and the level count of a coordinate is `m_y = ceil(log_B range)`. The
table after (6.6) gives `g` levels to the theta index `l` and `2g` levels to the
Laurent index `k` (or `w = bl + k`), because `|k| <= 1 + 2K/B^j` in the middle
differences and `K = Y^2 = B^{2g}`. Levels are shared across coordinates
(Lemma 6.1 is one quadratic test on `(Z/B)^h` per level), so the tuple count is
`(period per level)^{max depth}`.

Two facts then close the option:

1. *The depth is forced by the range.* B2 shows the Laurent index of
   `1/Theta` at precision `K` is `K`. The precision `K` is forced by the
   `S`-degree of the cleared sum, which is the algebraic degree `~Y^2` of
   `C_{Y,v}` — an intersection number of the section `R_v(S)` with the
   `Y`-torsion multisection, i.e. a height, not a bookkeeping choice.
2. *The cost is radix-free.* Lemma 6.1's identity lives on a rank-2 lattice
   of index `B` in `Z^2`; its discriminant group has exponent `>= B`, so the
   theta column has level `>= B` and the Sturm-type bound `H_h ~ h N_0^2/12`
   is `Theta(B^2)` (ZS-1a measured `B^1.97`). A radix-`B'` scheme costs
   `(B'^2)^{log_{B'} K} = K^2` for every `B'` (check C). Replacing the digit
   tables by interval restrictions on `k` is worse: each interval is cheap
   (`log K` scales) but a variable of range `K` in a unit exponent forces the
   positive shift `J_0 ~ K C` of (7.3) and multiplies the node count by `K`.

So the tuple exponent is `2 log_Y K = 4` unless the reciprocal theta is
replaced. `fewer-levels` should be moved from "open" to "closed by the
Laurent-range and radix-free arguments" in the trunk option lattice. The
remaining two-axis routes below `sqrt6` in PR #2970 all contain
`smooth-cutoffs`, which ZS-2 refuted on the preregistered family; this leaves
no open route in that lattice.

## 5. Two structural facts that are not in the preprint

**Single denominator (A3).** `Omega(v) = N(v)/W_v`. The preprint expands
`C_{cY^h, v} = C_{c, Y^h v} prod_{j<h} C_{Y, Y^j v}` into `h + 1` quotients
(3.9), each a reciprocal theta on its *own* shifted column set. On the
degeneration family the shifted columns `Y^j R_i(S)` are chosen as independent
low-height sections, which is what keeps every factor at `S`-degree `Y^2 SM`;
but it also means `Theta(Z_{Y^{j+1}v}) / Theta(Z_{Y^j v})` does not telescope
on the family (it does only at `S = 1`). Telescoping back to one reciprocal
requires true multiples `[Y^j] R_i(S)`, whose canonical height is `Y^{2j}`
times that of `R_i(S)`, pushing `K` to `Y^{2d}`. Hence: **number of half-lines
x precision is bounded below by the chain**; neither can be reduced alone.

**Multiplier freedom.** On the decisive sphere exactly one `x_0` has
`R_{v(x_0)} = O` (Lemma 4.1), so for any `Phi` with `Phi(x_0) != 0`,
`sum_x Omega(v(x)) Phi(x) != 0 <=> Omega(v(x_0)) != 0`. The algorithm's
correctness does not depend on summing `Omega` itself. This is a genuine
degree of freedom (e.g. `Phi = prod W_{Y^j v + e}^2`, nonzero at the solution),
but it cannot cancel the reciprocal `1/W_{Y^j v}`: that factor vanishes
*exactly* at the solution, which is the whole mechanism. Any use of the freedom
must act on the cone structure, not on the denominator.

## 6. The one lead that survives: the quotient has a half-line-free theta expansion (new, exact at toy scale)

Question 6.1 below asked whether the signed cone of (5.11) is intrinsic. It is
**not** an intrinsic property of the quotient; it is an artefact of expanding
the *reciprocal* `1/Theta`. The quotient `H_b(Z,t) = Theta(Z^b,t)/Theta(Z,t)`
is holomorphic in `Z` (every zero of `Theta(Z)` is a zero of `Theta(Z^b)`), so it
is a weak Jacobi form of weight 0 and index `N/2`, `N = b^2 - 1`, with a theta
decomposition `H_b = sum_{r<N} c_r(t) vartheta_{N,r}(Z,t)` and **no cone**:
the quasi-periodicity `H_b(tZ) = (-1)^{b-1} t^{-T_b} Z^{-N} H_b(Z)` makes
`f_{w+N} = (-1)^{b-1} t^{w+T_b} f_w` for the Laurent coefficients
(`theta_level_expansion.py`, verified exactly for `b = 2..9`). What the exact
computation adds (`lattice_theta_checks.py`, transcript `ALL OK`, `K = 160`):

* **L1.** For `b in {2,3,4,5}` the coefficient series are unary theta
  functions over `phi^2`: `phi(t)^2 c_r(t)` is a finite signed sum of *full*
  two-sided series `sum_{nu in Z} chi(nu) t^{alpha nu^2 + beta nu + gamma}`
  (weights 1 or 1/2, `chi = 1` or `(-1)^nu`); `theta_level_fit.py` finds the
  decomposition for every `r` (`b=2`: `T(6,1,0) - T(6,5,1)`, the quintuple
  product; `b=5, r=1`: `T(4,1,0)`; `r=8`: `-T(3,2,1)`; full list in
  `theta_level_fit_transcript_b2_3_5.txt`). For `b in {6,7,8,9}` no eta-quotient
  normalisation makes them unary, but `phi(t)^3 c_r(t)` has
  `|[t^m]| <= 2 d(m)` up to `m = 200` for every `r` (the Hecke bound of a
  *holomorphic* weight-1 form), while `phi^2 c_r` reaches `10^7`. This is the
  Serre–Stark / Eichler–Zagier picture: `eta^k h_r` holomorphic with `k = 2`
  (unary thetas, `b <= 5`) or `k = 3` (weight 1, i.e. binary thetas, `b >= 6`);
  in neither case a mock or partial theta, hence no half-line.
* **L2.** For `b = 5` and odd `w` the Laurent coefficients of `phi^2 H_5` are
  *exactly* a rank-2 lattice theta with a character of modulus 12:
  `[t^n Z^w] phi^2 H_5 = sum_{mu : (3 mu^2 + 3 mu w + w^2 - w)/12 = n} psi(mu mod 12, w mod 12)`,
  `psi in {0, +-1}`: 532 coefficient equations in 24 unknowns, rank 12,
  **zero inconsistencies**, all `n <= 160`, odd `|w| <= 72`. The exponent is a
  positive-definite binary form in `(mu, w)` and `w` — the Laurent index that
  the preprint splits by slope — is a lattice variable. The even-`w` part mixes
  atoms with `alpha in {1,3}` and is a sum of at least two lattice thetas; a
  single-form search (`den <= 24`) finds none, so it is open.
* **L3.** `c(n,w)` of `phi^3 H_b` depends on `(2Nn - w^2 + (b-1)w, w mod N)`
  and on nothing coarser (`b = 5,7,9`): the gluing modulus is exactly `N`, as
  for a lattice theta of index `N/2`. A character `e(<a,mu>/N)` is a linear
  phase of polynomial bit length, which Appendix A accepts, so a modulus
  growing with `b` is not an obstruction.

**Why this matters for the constant.** The `d` interval restrictions of
Lemma 6.3 — the only source of the `n^{d/2}` factor in (10.2), the only
place Section 9 and Lemma 9.1 are used, and the only lever (`smooth-cutoffs`)
left in PR #2970's lattice — exist solely because (5.11) expands `1/Theta`.
If `phi^3 H_b` is a rank-3 lattice theta for every `b` (true at rank 2 for
`b <= 5` by L2, supported for `b >= 6` by L1/L3, not proved), then each
quotient is a sum over `(mu_1, mu_2, w)` with a positive-definite quadratic
exponent, the slope split and the signed differences of Section 7 disappear,
and the per-tuple cost is `2^{O(s)} n^{O(1)}` instead of `SM n^{d/2}`. The
remaining costs — nodes `Y^2`, tuples `Y^4` from the `2g` levels of `w` — are
unchanged, so `log2 T = 6 n/d + O(d) + O(sqrt n)`, which has **no term forcing
`d = O(sqrt(n/log n))`**: with `d ~ sqrt n` and `log2 Y ~ sqrt n` the bound
becomes `2^{O(sqrt n)}`, i.e. `L_q[1/2, c]` for *every* `c > 0` (the
`ln ln q` factor of `L[1/2]` would be gone). The maximum `t`-exponent over the
digit box stays `O(K)` because `Q ~ w^2/(2N)` and `N ~ K/4`, so Lemma 7.2's
node count is unaffected. Two caveats keep this a lead and not a result: the
rank-3 form for general `b` has not been exhibited (next step: fit a ternary
form for `b = 7` with the L2 linear-system method, or derive it from the
Weil representation of `Z/N`), and every `2^{O(sqrt n)}` factor the preprint
hides in `D*` then becomes the entire cost, so the practical crossover is a
separate question. **Status: conjectural, toy-exact.**

## 7. What a drastic constant reduction would need (as assessed before section 6)

Everything above says the half-line is the obstruction, and the half-line is
the Laurent expansion of a meromorphic Jacobi form (`1/Theta`, an Appell–Lerch
object) in the only direction a formal expansion allows. Three questions, each
a real research problem and none a plan:

1. **A quotient-free support weight of degree `o(M^2)`.** Any function on `E`
   vanishing on `E[M] \ O` has degree `>= M^2 - 1`; on `<P> \ O` alone,
   `>= M - 1`. The preprint's chain pays `d` half-lines for the first; a weight
   adapted to `<P>` only (degree `M`) with a theta expansion of a *holomorphic*
   form would remove the cones but needs a product formula over the cyclic
   subgroup that does not exist on the Tate curve for a general `U_P`.
2. **Joint half-line sums in private planes.** The `d` cones live in `d`
   private `(nu_i, k_i)` planes coupled only through the sphere variable `x`
   (§2, (8.1): no `k_i k_j` cross terms). The sum is
   `sum_x A(x) prod_i F_i(M_i^T x)` with each `F_i` a 2-dimensional partial
   theta function of a linear projection of `x`. Whether `prod_i F_i` admits a
   Gaussian-friendly expansion with `o((log L)^d)` terms is exactly the content
   of `smooth-cutoffs`; ZS-2 says not on the preprint's own schedule. A
   mock-modular completion of each `F_i` (Zwegers) trades the half-line for a
   Mordell integral whose kernel `1/cosh` again expands as a half-line in `|s|`.
3. **Prime-field specific.** None of the above uses `q = p`. The lab's EXP-ENET-
   ICDERIVE question (use the net as a relation source) is the only direction
   where the characteristic enters; this note does not advance it.

## 8. Recommendation for the program

- Record `fewer-levels` as closed (this note), beside ZS-1a/ZS-2, in the
  trunk `zhang-sphere-sum` option lattice and in the Delphi reference tree.
- Redirect EXP-ENET-CONSTFRONT from the preprint's option lattice (closed) to
  the single question of section 6: exhibit `phi^3 H_b` as a rank-3 lattice
  theta for `b >= 6` (ternary form plus character), then re-derive Sections
  7–10 without Lemma 6.3's intervals.
- Keep the verification backbone (I1 Lean rebuild, I2 toy) and redirect attack
  rounds to EXP-ENET-ICDERIVE, where the multiplier freedom of §5 and the
  single-denominator form A3 are the two facts most likely to matter.

## Files

- `structure_checks.py` — the exact checks of §3, pure Python, deterministic.
- `structure_checks_transcript.txt` — its output (`ALL OK`).
- `theta_level_expansion.py` — Laurent/theta coefficients `c_r(t)` of `H_b` via (5.11), quasi-periodicity check, density diagnostics.
- `theta_level_fit.py` — greedy exact decomposition of `phi^2 c_r` into full unary thetas; `theta_level_fit_transcript_b2_3_5.txt` its output for `b = 2, 3, 5` (`K = 160`).
- `lattice_theta_checks.py` — checks L1–L3 of §6; `lattice_theta_checks_transcript.txt` its output (`ALL OK`, `K = 160`).
