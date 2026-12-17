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

## 0. Update (same day, twice): the half-line is removable for `b <= 5` only

Section 6 shows by exact computation that the multiplication quotient
`Theta(Z^b,t)/Theta(Z,t)` has a theta expansion with no half-line for
`b in {2,3,4,5}` (unary thetas over `phi^2`; for `b = 5`, odd `w`, an exact
rank-2 lattice theta). Section 6a then **refutes** the extrapolation to
`b >= 6` that section 6 first proposed: there the theta coefficients are
cone-restricted indefinite sums (false-theta type), no definite lattice theta
fits them, and the preprint's cone is intrinsic. Since the algorithm needs
`b ~ Y = 2^{n/d}` and refactoring the chain into pieces of size `<= 5` costs a
constant per bit (section 6a), the constant `sqrt12` is **not** moved by this
route. Sections 1–5 stand; the net assessment of section 8 stands.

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

## 6. The quotient has a half-line-free theta expansion for `b <= 5` (exact), and the extrapolation first drawn from it (superseded by 6a)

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
separate question. **Status: the `b <= 5` identities are exact; the extrapolation to `b >= 6` and the cost consequence are withdrawn in 6a.**

## 6a. Refutation for `b >= 6` (`false_theta_check.py`, transcript `ALL OK`)

The inference in section 6 from the bound `|[t^m] phi^3 c_r| <= 2 d(m)` to
"holomorphic weight 1, hence a binary theta" was wrong: one-sided (false)
theta functions such as Rogers' `1 + 2 sum_{k>=1} (-1)^k t^{k(k+1)/2}` have
bounded coefficients too, and that is exactly what appears. Written out from
(5.11) at `w = 0`, `phi^3 c_0 = sum_{l,nu} (-1)^{l+nu} chi(nu,-bl) t^{T_l + T_{nu+1} - nu b l}`
plus the paired `nu = 0` part: an indefinite form of signature `(1,1)` in
`(l, nu)` with cross term `-b nu l`, summed over a cone — the `l = 0` slice is
the uncoupled one-sided sum `sum_{nu>=1} (-1)^nu t^{T_{nu+1}}`, and for
`b >= 6` the expansion visibly has the shape `1 - 2t + 2t^3 - 2t^6 + 2t^10 - ...`
on the triangular numbers plus the families `mb + T_m`, `mb + T_{m+1} + 1`.
Two exact falsifications of the lattice-theta hypothesis at `b = 6..9`,
`K = 160`:

* **F1'.** If `phi^3 H_b` were a rank-3 lattice theta, `phi^3 c_0` would be
  the theta series (with character) of the rank-2 complement coset, so some
  positive binary form `Q_0` would have values containing `supp(c_0)` with
  `|coefficient| <= r_{Q_0}(n)`. No such form exists with `a <= 40`,
  `c <= 120`, for any `b in 6..9`. Positive control: the method recovers
  `phi^2 c_1 = sum_nu t^{4 nu^2 + nu}` at `b = 5`.
* **F2.** The greedy definite-unary-theta fitter that decomposes every
  `phi^2 c_r` for `b <= 5` leaves a nonzero residual on `phi^3 c_0` for every
  `b in 6..9`; and no eta-quotient normalisation `phi(t)^a phi(t^2)^c phi(t^b)^e`
  (`a <= 5`, `|c|,|e| <= 2`) makes `b = 7` theta-sparse (best density
  `0.17–0.53` against `0.16` for a theta).

So the dichotomy is: `b <= 5` definite (the quintuple-product-type identities
of section 6), `b >= 6` indefinite cone sums — mock-modular in the sense of
Zwegers, which is the structure behind the preprint's Appell–Lerch expansion
(5.11). The half-line is intrinsic in the regime the algorithm uses.

**Why `b <= 5` cannot be exploited.** The chain could use only quotients
`C_{b,v}` with `b <= 5` (each half-line-free, two lattice variables, degree
`<= 25`), but then the number of quotient factors is `~ n / log2 5` and the
lattice dimension `s ~ n`, so the Gaussian routine costs `2^{O(n)}`. More
generally, refactoring a size-`Y` quotient into `m` pieces of size `Y^{1/m}`
changes `(nodes, tuples, intervals)` from `(Y^2, Y^4, d)` to
`(Y^{2/m}, Y^{4/m}, md)` and leaves `6 n/d' + (d'/2) log2 n` with `d' = md`
invariant: **the constant `sqrt12` is invariant under refactoring the chain**
(derived). A quotient small enough to be definite is too small to be
subexponential.

**Corrected cost statement.** Nothing in sections 6–6a moves `c`. The three
exponents of section 2 and the closure of `fewer-levels` (section 4) stand.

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
- Stop spending attack rounds on EXP-ENET-CONSTFRONT as a question about
  `c`: the option lattice is closed (sections 4–5) and the one new route
  (section 6) is refuted in the regime the algorithm uses (section 6a). The
  `b <= 5` identities are a small exact result worth a Lean microfact.
- If the program keeps a constant-reduction objective at all, retarget it at
  `kappa` in `D* = 2^{kappa sqrt n}` (section 9): the dimension `s` and the
  `2^{11 s}` of a generic Appendix-A call are where orders of magnitude live,
  and the `D* = 1` crossover tables should be retired.
- Keep the verification backbone (I1 Lean rebuild, I2 toy) and redirect attack
  rounds to EXP-ENET-ICDERIVE, where the multiplier freedom of §5 and the
  single-denominator form A3 are the two facts most likely to matter.

## 9. The hidden factor `D*`, made explicit (`dstar_ledger.py`, derived from the preprint's counts)

Every lab table (PR #2962 `cost_table.py`, PR #2970, this note's §2) sets
`D* = 1`. The preprint gives no constant for `D* = 2^{O(sqrt n)}`, but its
proofs state the operation counts, and they can be added up. The lattice
dimension `s` of one unrestricted Gaussian call is the number of integer
variables of Lemma 6.3 / Prop. 8.1 / Lemma 9.1: sphere digits `a`; theta
indices of the `4d-1` nets, each with `g` levels of two redundant digits plus a
top variable, `(4d-1)(2g+1)`; the three quotient coordinates `(l, nu, k)` with
`g, j, 2g-j` levels, `d(6g+3)`; the frequency/reciprocal pair per interval,
`2d`; and Lemma 9.1's short-box variables `2m` per step for `ell` steps with
`m = 2d`, `4 d ell`. Appendix A then spends, per recursion level, `2 J_0`
Gram entries each averaging `J_0 = 2^s` linear-phase calls of rank `r = 2s`,
and each linear-phase call makes `2^{2r+1}` parity queries of at most `3^r`
descents over `2^{r+1}` list entries: `2^{(2s+1)+(2r+1)+r log2 3+(r+1)} =
2^{11.17 s + 3}` per level, depth polynomial. With the integer rule (4.1):

| bits | `a` | `d` | `s = sph+nets+quot+int+short` | Appendix-A bits per tuple, per level | `Y^6 n^{d/2}` bits | matched rho bits | `kappa = bits/sqrt n` |
|---:|---:|---:|---|---:|---:|---:|---:|
| 128 | 12 | 15 | `534 = 12+177+135+30+180` | 5968 | 124.8 | 62.3 | 521 |
| 256 | 17 | 19 | `755 = 17+225+171+38+304` | 8436 | 172.2 | 126.3 | 524 |
| 512 | 23 | 25 | `995 = 23+297+225+50+400` | 11117 | 256.6 | 254.3 | 490 |
| 1024 | 33 | 34 | `1356 = 33+405+306+68+544` | 15149 | 362.1 | 510.3 | 473 |

Sensitivity: if only the sphere digits and one index per factor were lattice
variables (`s = a + 4d - 1 + 3d`, an undercount), the per-tuple cost is still
`2^{1299}` at 128 bits and `2^{1667}` at 256 bits (`kappa >= 100`). The
remaining `D*` factors (branches `2^{a+gd}`, slope partitions `(2g+4)^d`,
signs `2^d`, the order-search queries `a(8aB+1)J_*`) total about `2^{170}` at
256 bits and are negligible beside Appendix A. **Derived**, from the stated
bounds; an optimised implementation of Theorem A.1 could do better, but the
preprint's bound is the preprint's bound.

**Consequence for the objective.** Under the preprint's own analysis,
`log2 T >= kappa sqrt n` with `kappa` between `100` and `525`, against
`n/2` for rho: the bound never beats rho at any size (`kappa sqrt n < n/2`
needs `n > 4 kappa^2 >= 40,000` bits even in the optimistic count), and the
"crossover at 423–488 bits" of the `D* = 1` tables is an artefact. The
constant `c = sqrt12` governs a term thousands of bits below the binding one.
So "reduce the constant drastically" has exactly one meaningful target in
this algorithm, and it is `kappa`, not `c`: (i) the dimension `s`, whose
largest parts are the redundant-digit variables (`nets + quot`) and Lemma
9.1's short boxes (`short`, 40% of `s` at 256 bits — the interval machinery
again), and (ii) the `2^{11.17 s}` of Appendix A, which enumerates all
`2^{2s}` Gram entries of a *generic* lattice Gaussian; the lattices that
actually occur are digit lattices with diagonal-plus-rank-one structure and
quadratic phases from unit exponents, for which a structured routine is the
natural question. Neither moves `c`; both are where a drastic change in the
*practical* constant could come from, and neither is started here.

## Files

- `structure_checks.py` — the exact checks of §3, pure Python, deterministic.
- `structure_checks_transcript.txt` — its output (`ALL OK`).
- `theta_level_expansion.py` — Laurent/theta coefficients `c_r(t)` of `H_b` via (5.11), quasi-periodicity check, density diagnostics.
- `theta_level_fit.py` — greedy exact decomposition of `phi^2 c_r` into full unary thetas; `theta_level_fit_transcript_b2_3_5.txt` its output for `b = 2, 3, 5` (`K = 160`).
- `lattice_theta_checks.py` — checks L1–L3 of §6; `lattice_theta_checks_transcript.txt` its output (`ALL OK`, `K = 160`). L1's growth bound is correct as a computation but, per §6a, does not imply a definite theta.
- `false_theta_check.py` — the refutation F1'/F2 of §6a; `false_theta_check_transcript.txt` its output (`ALL OK`).
- `dstar_ledger.py` — the `D*` ledger of §9 from the preprint's stated counts; `dstar_ledger_transcript.txt` its output.
