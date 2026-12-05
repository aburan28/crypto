# Audit — "Cold Relation-Collision Conservation Theorem"

**Auditor scope:** read-only on `/Volumes/SSD990-2/prime-ecdlp-cuberoot-ic-20261202/` except this file.
**Artifacts inspected:** `REPORT.md` (§1, §3, §3.1, §5.3), `data/track7_cold_ic_frontier.jsonl`,
`data/phase2_summary.json`, `data/track4_barriers_and_probes.json`,
`src/phase2_cold_ic_frontier.c`, `src/ec_wiedemann_core.h`, `src/tranche3_barriers_and_probes.py`.
**Date:** 2026-12-03.

**Verdict: sound-with-caveats.** The AM–GM step and the two-list birthday accounting are correct, and
the inequality is *rigorously true* for the "union of translates" model that Engine 1E actually
implements. But the theorem **as stated in §3.1 is conditional**, **as stated in §1 it is off by a factor
of √2** (and is empirically false on 21/21 rows of the report's own data), the empirical fit is
*design-circular* (the exponent is hard-coded, not measured), and the theorem's scope is far narrower
than the executive framing implies. Details, with citations to file:line and the exact refit commands.

---

## 1. Precise restatement (with exact quotes)

### 1.1 The two inequivalent statements in the report

**§1 (executive synthesis), `REPORT.md:20`:**

> We prove the **Cold Relation-Collision Conservation Theorem** ($|\mathcal{U}| + |\mathcal{V}| \ge 2\sqrt{M \cdot n}$), showing that *every* cold coordinate-FB index calculus solver harvesting $M \ge |\mathcal{F}| + 1$ homomorphic collisions requires $\ge 2\sqrt{(|\mathcal{F}| + 1)n} = \Omega(n^{1/2})$ group operations …

**§3.1 (the actual "proof"), `REPORT.md:83–89`:**

> Let $\mathcal{F} \subset E(\mathbb{F}_p)[n]$ be *any* coordinate-defined factor base of $B = |\mathcal{F}| \ge 1$ points with a priori unknown discrete logarithms. Any cold homomorphic bipartite collision architecture builds two point lists $\mathcal{U}, \mathcal{V} \subset E(\mathbb{F}_p)[n]$ (each entry costing $\ge 1$ group operation) whose matches $U_i = \pm V_j$ yield linear relations over the $B + 1$ unknowns $(z_1, \dots, z_B, x)$.
> - Eliminating the $B$ unknown factor-base logarithms requires **at least $M \ge B + 1$ algebraically independent collisions**.
> - Under uniform pseudorandom dispersion across the $n / 2$ negation classes of $E(\mathbb{F}_p)[n]$ (guaranteed on generic curves by Track 4D's Gowers $U^2/U^3$ uniformity and Track 4E's SGGM bound), the expected collision count is $\mathbb{E}[M] = \frac{|\mathcal{U}| \cdot |\mathcal{V}|}{n / 2}$.
> - By AM–GM, achieving $\mathbb{E}[M] \ge B + 1$ forces total cold group operations:
>   $$T_{\text{cold}} \ge |\mathcal{U}| + |\mathcal{V}| \ge 2 \sqrt{|\mathcal{U}| \cdot |\mathcal{V}|} \ge \sqrt{2(B + 1) \, n} = \Omega\!\left(\sqrt{B \cdot n}\right) \ge \Omega(n^{1/2}).$$

Note immediately: §3.1 derives $\sqrt{2(B+1)n}$, §1 advertises $2\sqrt{(B+1)n}$. These differ by
$\sqrt 2$. Section 2.4 quantifies the consequence against the data.

### 1.2 Definitions actually used

| Symbol | Meaning in the report | Where fixed |
|---|---|---|
| $n$ | prime order $\#E(\mathbb{F}_p)$, so the group is $E(\mathbb{F}_p)[n]\cong\mathbb{Z}/n$ | `REPORT.md:84`; `data/track7_cold_ic_frontier.jsonl:49` (`n=4398046299631`) |
| $\mathcal{F}$, $B$ | coordinate-defined factor base = the $B$ smallest-$x$ affine curve points, **discrete logs unknown** ("cold", no advice) | `REPORT.md:84`; `src/phase2_cold_ic_frontier.c:714–730` |
| $z_1..z_B$ | the unknown factor-base logs, $[z_j]G=F_j$ | `REPORT.md:78`; `src/phase2_cold_ic_frontier.c:986–993` |
| $x$ | the target log, $Q=[x]G$ | `src/phase2_cold_ic_frontier.c:703–704` |
| $\mathcal{U},\mathcal{V}$ | two point lists whose entries are *known* scalar combinations of $G,Q$ plus factor-base sums; each entry is a candidate side of a collision | `src/phase2_cold_ic_frontier.c:788–832` (U), `852–884` (V) |
| "collision" | $U_i=\pm V_j$ as **points** (an $x$-coordinate match, sign resolved), yielding one linear equation in $(z_1..z_B,x)$ | `src/phase2_cold_ic_frontier.c:888–930` |
| "harvesting" | each right entry contributes at most one relation (`break` after first match, `:927`); duplicate RHS `(lu,lv)` rejected (`:907–911`) | `:885–931` |
| $M$ | number of harvested relations; the code targets $M=R_{\text{goal}}=16$ | `src/phase2_cold_ic_frontier.c:757` |
| "cold" | zero offline advice; everything is built at solve time, per-instance | `REPORT.md:19`, `:31` |

### 1.3 Every assumption, stated explicitly

1. **Bipartite / exactly two lists.** The theorem is asserted only for "bipartite collision architecture … two point lists" (`REPORT.md:84`). Multi-list joins are outside the statement by definition.
2. **Unit cost per list entry.** "$|\mathcal{U}|+|\mathcal{V}|$ (each entry costing $\ge 1$ group operation)" (`REPORT.md:84`). This is a *model* assumption: it holds for a hash-join of two lists (`src/ec_wiedemann_core.h:223` counts one `ec_add` per batch element), not for a general join.
3. **Uniform pseudorandom dispersion** of $U_i$ and $-V_j$ across the $n/2$ negation classes (`REPORT.md:86`). This is the load-bearing hypothesis; it is asserted, not proved, and "guaranteed" only by a citation to Track 4D/4E.
4. **Independence / full rank.** $M\ge B+1$ "algebraically independent" relations (`REPORT.md:85`); the code only certifies rank $=B$ when `piv == F_sz` (`src/phase2_cold_ic_frontier.c:984`).
5. **$B=|\mathcal{F}|$ is a free parameter that the bound treats as fixed.** The conclusion $\Omega(n^{1/2})$ is obtained by "Setting $B=O(1)$" (`REPORT.md:89`). With $B$ growing, the bound is $\sqrt{2(B+1)n}$ — *larger*, i.e. the theorem says bigger factor bases are worse.
6. **Arity.** The statement is arity-agnostic, but the only measurement is arity $m=4$ (`REPORT.md:71`, `:79`). In the experiment the 4-sum is split $2+2$ with a **disjoint** $6+6$ base (`src/phase2_cold_ic_frontier.c:709–754`).
7. **"Coordinate-defined"** is never formalised. It is used to mean "small-$x$ points, logs unknown" — the property that is supposed to make the log-set unstructured, but which is *precisely* the property the proof needs and never establishes.

---

## 2. Line-by-line proof check

### 2.1 Step 1 — "$M \ge B+1$ independent collisions" — **conditionally correct**

Each collision gives one linear equation $\sum_j c_j z_j + (u-v)x = \text{known}$ in $B+1$ unknowns. To
determine all of them you need $B+1$ independent rows, so the *requirement* is $M\ge \operatorname{rank}+1$
with $\operatorname{rank}\le B$. The report writes $B+1$, which is correct only if the relation matrix has
full column rank $B$. That is exactly what the code checks (`src/phase2_cold_ic_frontier.c:944–969`,
`piv == F_sz` at `:984`). So the step is fine *for the measured instance*, but it is an assumption
(generic rank) that a structured factor base can break. If $\operatorname{rank}=r<B$, the correct bound
is $\sqrt{2(r+1)n}$, which is **smaller** than the claimed $\sqrt{2(B+1)n}$; the report would then be
overclaiming. This is a real, if mild, hole.

### 2.2 Step 2 — "$\mathbb{E}[M]=|\mathcal{U}||\mathcal{V}|/(n/2)$" — **this is the entire theorem, and it is an assumption**

For a *random* pair of independent uniform subsets this expectation is right. But the step is used as if
it were an upper bound on the achievable $M$, when it is only a mean. The gap between "expected" and
"requires" is where the impossibility claim lives, and the proof never bridges it:

* To conclude $T\ge\sqrt{2Mn}$ you need $M \le |\mathcal{U}||\mathcal{V}|/(n/2)$ **for every admissible
  solver** (an anti-concentration / spread statement), not just in expectation.
* Expectation alone is insufficient: the actual count is Poisson-ish with relative fluctuation
  $O(1/\sqrt M)$, so a solver can beat the mean by a constant factor. The report's own data does exactly
  that — see §3.4.

**Counterexample showing the statement is false for arbitrary bipartite lists (assumption 3 removed).**
Take $\mathcal{U}=\{[i]G\}_{i=1}^{L}$ and $\mathcal{V}=\{[i]G+[c]G\}_{i=1}^{L}$. Then
$U_i-V_j=[i-j-c]G$, and $U_i=\pm V_j$ for every $(i,j)$ with $i-j\in\{c,-c\}$, i.e. $M\approx 2L$ and
$|\mathcal{U}|+|\mathcal{V}|=2L$. The claimed bound demands $\ge 2\sqrt{2Ln}\gg LL$. So the theorem is
**not** true as a statement about all bipartite collision architectures; it is true only under the
dispersion hypothesis. (The relations in this example are dependent — the independence clause is doing
real work, and the proof never uses it quantitatively.)

**Why the real experiment is safe anyway.** Engine 1E's lists *are* unions of translates of a fixed
small set: $\mathcal{U}=\{A_a+p: a\le I,\ p\in P\}$, $\mathcal{V}=\{C_c+q: c\le J,\ q\in Q\}$
(`src/phase2_cold_ic_frontier.c:788–815`, `872–884`), with $|P|=|Q|=60$ signed pair-sums
(`:734–754`). For this model the expectation is rigorous: the number of matches is
$\sum_{a,c} r(A_a-C_c)$ where $r$ is the representation function of the difference set $P-Q$, and
$|P-Q|\le |P||Q|=w^2$. Minimising $w(I+J)$ subject to $M=IJ|P-Q|/n$ gives
$$T\ge 2\sqrt{Mn}\cdot \frac{w}{\sqrt{|P-Q|}}\ \ge\ 2\sqrt{Mn},$$
with equality iff all $w^2$ differences are distinct. **This is the honest theorem**: for a two-list
*translate union*, $T\ge 2\sqrt{Mn}$ is a genuine consequence of $|P-Q|\le w^2$ — no uniformity needed.
The report's §3.1 states something much stronger (arbitrary lists) and proves it with a weaker
assumption than it needs.

### 2.3 Step 3 — AM–GM — **correct**

$|\mathcal{U}|+|\mathcal{V}|\ge 2\sqrt{|\mathcal{U}||\mathcal{V}|}$ is exact. Combined with
$|\mathcal{U}||\mathcal{V}|\ge (B+1)n/2$ it yields $\sqrt{2(B+1)n}$. Algebra checks out
(command below, §3.2). No issue.

### 2.4 Step 4 — "$\ge 2\sqrt{(B+1)n}$" in §1 — **off by √2, and falsified by the data**

The derived constant is $\sqrt{2(B+1)n}$; §1 prints $2\sqrt{(B+1)n}=\sqrt{4(B+1)n}$. For $B=12$ that is
$\sqrt{52}=7.21$ versus the correct $\sqrt{26}=5.10$. Plugging the report's own operating point
($M=16$, `src/phase2_cold_ic_frontier.c:757`; $n=4.398\times10^{12}$,
`data/track7_cold_ic_frontier.jsonl:49`) into the §1 inequality gives $2\sqrt{16n}=1.678\times10^{7}$,
but the measured cost is $1.161\times10^{7}$. **The §1 inequality fails on all 21 rows of the very data
that is supposed to confirm it**; the §3.1 inequality ($\sqrt{32n}=1.186\times10^{7}$) holds on 14/21
(§3.4). So §1 is not merely a typo — it is a stronger claim than the data support.

### 2.5 Where the bound can fail (concrete)

1. **Non-uniform / algebraically structured log-difference set.** If a coordinate factor base has a
   small exponent-space difference set, $|P-Q|\ll w^2$, the constant $w/\sqrt{|P-Q|}$ in §2.2 is $>1$ and
   the true cost exceeds $2\sqrt{Mn}$; that *helps* the theorem. The dangerous direction is the reverse:
   make the *log map* far from injective (e.g. $P$ a coset/norm-image/subfield set) so that a single
   comparison produces many independent relations. The proof's $\mathbb{E}[M]$ then becomes a severe
   underestimate of $M$, and the conclusion inverts.
2. **Correlated $\mathcal{U}$ and $\mathcal{V}$.** The proof treats the two lists as independent. 1E
   actually builds both from arithmetic walks (`:767–777`, `:840–868`), so the difference set is a
   **2-dimensional lattice** $\{a s_1 - c s_2\}$ in $\mathbb{Z}/n$, not $IJ$ independent draws. At
   $I\cdot J\sim n/450$ this lattice still equidistributes, but "equidistributed lattice" is a
   Weyl-sum/Gowers condition that is assumed, not proved, for 42-bit $n$.
3. **Multi-level collisions** (one $U$ matching many $V$) — counted once each, but the resulting rows
   need not be independent; the theorem's $B+1$ clause assumes they are. Conversely a "hub" architecture
   can produce $M$ rows from $O(\sqrt M)$ points if rows are dependent — which is why independence must
   be assumed, and why the bound is only as strong as that assumption.
4. **Arity $>4$ / $k\ge3$-list joins.** A 3-list join costs $L^2$ to realise, not $3L$ (you must hash
   pairs), so it does *not* trivially evade — the two-list hash-join is the special case where
   "cost = total list size" is true. But the theorem's unit-cost premise silently excludes all $k\ge3$
   joins, and the report never argues that they cannot help. (For even $k$ the join cost is again
   $\Theta(\sqrt{Mn})$; for odd $k$ it is worse. So this is a scope gap, not a demonstrated break.)
5. **Larger $|\mathcal{F}|$.** The bound grows like $\sqrt B$, so the theorem is *strongest* at small
   $B$; it says nothing useful about a solver that shrinks the effective group order instead of $\mathcal{F}$.

---

## 3. Data refit (independent)

### 3.1 Method

Parsed `data/track7_cold_ic_frontier.jsonl` (27 Engine-1E rows, 24 Engine-1D rows; counts confirmed:
`Counter({'IC_Cold_ConstFB_m4_Sqrt': 27, 'IC_Cold_2LP_HomGrid_n712': 24})`). OLS of $\log(\text{cost})$
on $\log n$; $t(19)$ 95% CI for the 21-row fit (the report's CI is a $t$-interval, not $1.96\sigma$; using
$t$ reproduces it exactly). Reproduce with:

```python
import json, math
rows=[json.loads(l) for l in open('data/track7_cold_ic_frontier.jsonl')]
e=[r for r in rows if r['engine']=='IC_Cold_ConstFB_m4_Sqrt' and r['bits']>=24]
xs=[math.log(r['n']) for r in e]; ys=[math.log(r['mean_ec_adds']) for r in e]
# slope = sum((x-mx)(y-my))/sum((x-mx)^2)
```

### 3.2 Results — Engine 1E total EC additions

| Slice | $\hat\alpha$ | se | 95% CI ($t$) | $R^2$ | rows |
|---|---:|---:|---|---:|---:|
| **24..42b (report's fit)** | **0.499998** | 0.003325 | **[0.49304, 0.50696]** | **0.999161** | 21 |
| 18..42b | 0.492560 | 0.002646 | [0.48711, 0.49801] | 0.999279 | 27 |
| `nist_a3` 18..42b | 0.49264 | 0.00307 | [0.48539, 0.49990] | 0.999729 | 9 |
| `secp_j0` 18..42b | 0.49959 | 0.00459 | [0.48873, 0.51045] | 0.999409 | 9 |
| `mont_c25519` 18..42b | 0.48576 | 0.00561 | [0.47249, 0.49904] | 0.999066 | 9 |

**The report's 0.50000 / [0.49304, 0.50696] / 0.99916 reproduces exactly** (to 5 dp), and
`data/phase2_summary.json:819` agrees. So the *arithmetic* is honest.

### 3.3 Results — Engine 1D (for contrast)

| Quantity | $\hat\alpha$ | 95% CI | $R^2$ |
|---|---:|---|---:|
| total EC adds, 24..39b | 0.553866 | [0.54639, 0.56135] | 0.999351 |
| total EC adds, 18..39b | 0.541050 | [0.53389, 0.54822] | 0.999104 |
| graph+LA ops, 24..39b | 0.336090 | [0.32341, 0.34877] | 0.994955 |
| wall-ms, 24..39b | 0.608135 | [0.58496, 0.63131] | 0.993986 |

Matches `REPORT.md:76–77` and `data/phase2_summary.json:807ff`. Also note the report's "O(1) LA" claim:
1E `mean_la_ms` grows $0.0236\to0.119$ ms from 18b to 42b, slope $0.075$ — constant *dimension*
(16×12, `src/phase2_cold_ic_frontier.c:934`), not constant wall time. Negligible, but the phrasing is loose.

### 3.4 The fit is circular, and the bound is empirically violated

**(a) The exponent is hard-coded.** Engine 1E literally sets
`target_U = sqrt(R_goal * n * 0.50)` with `R_goal = F_sz + 4 = 16`
(`src/phase2_cold_ic_frontier.c:757–758`), then allocates
$|\mathcal{U}|=2I\cdot n_{FL2}=60I=\sqrt{8n}$ (`:759`). Fitting $\log I$ vs $\log n$ gives
**$\hat\alpha=0.499548$** — by construction. Engine 1D does the same with
`M_goal = L_sz + B_sz + 28 ~ n^{1/6}`, `target_U = sqrt(M_goal*n*0.20)` (`:206–207`), which is exactly
why its exponent is $7/12$ not $1/2$. **The measured $\alpha$ is the exponent the author chose for the
left grid; it is not an independent test of a lower bound.** What the data *does* validate is the
collision-density assumption: the implied $\mathbb{E}[M]=2|\mathcal{U}||\mathcal{V}|/n$ averages
**15.76** across the 21 rows against a target of 16 — i.e. uniformity holds well at 42 bits for these
three families. That is real, useful evidence. It is evidence for the *upper-bound construction*, not
for impossibility.

**(b) The strict bound fails on the report's own rows.** Using $M=16$:

| statement | passes |
|---|---:|
| §1: `obs >= 2*sqrt(M n)` | **0 / 21** |
| §3.1: `obs >= sqrt(2 M n)` | **14 / 21** |

The 7 failures are 1–12% shortfalls (e.g. `nist_a3_L30`: 183,876 vs 185,362; `mont_c25519_L39`:
1,887,411 vs 2,097,152), consistent with Poisson slack on $M\approx16$ but **inconsistent with a strict
theorem**. A claimed lower bound that the confirming data violates on a third of its points is an
expectation, not an inequality.

---

## 4. Scope: what is and is not excluded

| Regime | Measured $\hat\alpha$ | Cold? | In theorem scope? | Why |
|---|---:|---|---|---|
| Engine 1E (const FB, $m=4$) | 0.50000 | yes | **yes** | 2-list translate grid, $B=12$ |
| Engine 1D (2-LP, $m=4$) | 0.55387 | yes | yes (narrowly) | 2-list, $B=n^{1/6}$ |
| Engine 1B (DP-IC, $\sigma=1/3$) | 0.3398 | **no** (advice $S=\Theta(n^{1/3})$) | **no** | offline advice, `REPORT.md:26` |
| Engine 6B continuum ($\sigma=2/3$) | 0.1648 | no | no | advice, `REPORT.md:27` |
| MNT $k_{\text{emb}}=3$ torus IC | ~0.161 (trials) | yes | **no** | transfer to $T_3\subset\mathbb{F}_{p^3}^\times$, `REPORT.md:101`; `data/track8_mnt_k3_cubic_ic.json` |
| Cheon coset IC | 0.3268 | yes | **no** | auxiliary subgroup $d\mid n-1$, `REPORT.md:17`, `:29` |

Key points:

* **No counterexample in the repo's data.** Every *cold coordinate-FB* measurement is $\ge 1/2$
  (1E: 0.50000; 1D: 0.55387). So the report's empirical claim survives *within its stated scope*.
* **The report's own barrier table contradicts the theorem outside it.** `data/track4_barriers_and_probes.json:661`
  lists Cheon as "Exact $\tilde O(n^{1/3})$" and MOV as subexponential, both *cold single-target*
  bounds below $n^{1/2}$. Worse, `src/tranche3_barriers_and_probes.py:873` computes
  `alpha_wied_full = 2/(m+1)` and `data/track4_barriers_and_probes.json` (part_4e) records **0.4 at
  $m=4$ and 0.2857 at $m=6$** as the "unbanded Wiedemann" cold exponent. That is a *different, lower*
  prediction than the 1/2 theorem, from the same report, with no reconciliation. Either 4E's cost model
  ignores the decomposition-test cost (it does: line 860 charges $p/B^{m-1}$, i.e. O(1) per test), or the
  theorem is wrong. The theorem is best read as the statement that **4E's O(1) test cost is impossible** —
  a claim that should be stated that way.
* **MNT/Cheon are genuinely outside.** They do not build a coordinate-FB bipartite collision over
  $E(\mathbb{F}_p)[n]$; they transfer to $\mathbb{F}_{p^3}^\times$ or to $d$-cosets. The theorem says
  nothing about them, and `REPORT.md:20`'s "every cold coordinate-FB index calculus solver" is
  correctly scoped — but the surrounding prose ("complete impossibility classification",
  "reinforced by six independent barriers") invites a stronger reading than is proved.

---

## 5. Verdict

**sound-with-caveats.**

* **What is genuinely proved:** for a two-list *translate-union* collision join over $E(\mathbb{F}_p)[n]$
  with a factor base of $B$ unknowns, $T \ge 2\sqrt{Mn}\,(w/\sqrt{|P-Q|}) \ge 2\sqrt{Mn}$, and hence
  $\Omega(\sqrt{Bn})$. This is rigorous (Cauchy–Schwarz + $|P-Q|\le w^2$) and is exactly the model
  Engine 1E implements. As an *upper-bound-matching* result it is correct: 1E attains
  $\approx\sqrt{32n}$ (mean constant 5.82 vs $\sqrt{32}=5.66$), and the data confirms the collision
  density to within 2%.
* **What is not proved:** the §3.1 statement for *arbitrary* bipartite lists (false — §2.2
  counterexample), the §1 constant $2\sqrt{Mn}$ (off by $\sqrt2$; 0/21 rows), the necessity of the
  expectation (mean ≠ lower bound; 7/21 rows violate the strict §3.1 inequality), and the claim that
  coordinate-defined log-difference sets are pseudorandom (asserted from $p\le2053$ Gowers probes,
  `data/track4_barriers_and_probes.json:444–581`, never checked at 42 bits).
* **The empirical $\hat\alpha=0.50000$ is real but circular**: the left-grid size is set to
  $\sqrt{8n}$ in the source, so the slope cannot come out otherwise. The fit is a consistency check on
  the constants, not a measurement of a barrier.

### The single weakest assumption

> **Uniform pseudorandom dispersion of the factor base's log-difference set** — i.e. that a
> coordinate-defined (small-$x$, unknown-log) factor base has $|P\pm Q|\approx|P||Q|$ and that the
> translate differences $A_a-C_c$ equidistribute. This is `REPORT.md:86`, and it is the *only* step that
> converts a mean into an impossibility. It is supported by `data/track4_barriers_and_probes.json:444`
> (Gowers $U^2/U^3$ on five structured families) — but only at $p\in\{521,1031,2053\}$, on unrelated
> factor-base models, and with no measurement of the quantity that actually matters
> ($|P-Q|$ in exponent space). Everything downstream follows by AM–GM.

### The single most promising evasion

**Make the coordinate factor base additively concentrated in exponent space.** The bound's constant is
$w/\sqrt{|P-Q|}$; it equals 1 only when the $w^2$ pairwise differences are distinct. Choose a
coordinate-defined FB that is (or is close to) a *coset of an algebraic subset* — a norm-image from a
subfield, a multiplicative-coset intersection, or a small-$x$ set selected for high additive energy — so
that $|P-Q|\ll w^2$ in $\mathbb{Z}/n$. Then a two-list join produces the same $M$ relations with
$|P-Q|/w^2$ times fewer comparisons, pushing the constant (and, if the concentration scales with $n$,
the exponent) below $1/2$ *without leaving the theorem's own architecture*. The report's 4D census tests
exactly the right families (`small_x_interval`, `mult_coset_Fp`, `dickson_T4_image`) but never measures
$|P-Q|$ and never at cryptographic size — that is the experiment to run. The already-demonstrated
out-of-scope evasions (MNT $k=3$, Cheon cosets, `REPORT.md:17`, `:101`) show that the *problem-level*
answer is "yes, $<1/2$ is achievable when you may change the group"; the open question is whether it is
achievable *inside* a coordinate-FB collision join, which reduces to the additive energy of the
factor-base log-set.

---

### Reproduction commands used

```
python3  # OLS refit, §3.1–3.4 (snippet in §3.1)
python3 -c "import json; ... Counter(...)"          # engine row counts
grep -n "target_U\|R_goal\|F_sz\|piv == F_sz" src/phase2_cold_ic_frontier.c
grep -n "ec_adds++" src/ec_wiedemann_core.h
grep -n "alpha_wied_full" src/tranche3_barriers_and_probes.py
```

All read-only; no file under `src/`, `data/`, or `/Users/adamburan/.ecdlp-pursuit/` was modified.
