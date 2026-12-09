# Experimental Protocol — Round-2 Pure Index Calculus & Next-Gen Point Splitting (`g = 5`)

## 1. Scientific Scope & Mandatory Constraints

This protocol specifies the Round-2 Genus-5 (`g = 5`) Pure Index Calculus benchmark suite in `research/hecdlp_pure_ic_r2_g5_20261208/` (branch `codex/hecdlp-pure-ic-r2-g5-20261208`, PR `#7419`), building on Round-1 (`isogeny-labs/crypto#7208..#7314`, `workspace#472`) and KB prior-art receipts `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, and `source:0550a958dcd2a68327a2ef3fb26ad575`.

1. **Strictly Ordinary Non-Special Curves Only**: Every benchmarked hyperelliptic curve $C_5 : y^2 = f_{11}(x)$ over $\mathbb{F}_p$ is an asymmetric, non-isotrivial monic degree-11 curve with $\operatorname{Aut}(C_5) = \{\pm 1\}$ and at least 4 nonzero lower coefficients spanning both even and odd degrees. Before every solver execution, `assert_ordinary_nonspecial_curve` programmatically enforces:
   - Non-isotrivial / non-symmetric form (rejecting $y^2 = x^{11} + a$, $y^2 = x^{11} + ax$, odd-only polynomials $f(-x) = -f(x)$, and nontrivial scaling maps $x \mapsto c x$).
   - Smooth discriminant $\Delta(f) \not\equiv 0 \pmod p$ via $\gcd(f, f') = 1$.
   - Strictly ordinary Jacobian: exact $5 \times 5$ Cartier–Manin / Hasse–Witt matrix $M_{\mathrm{HW}}$ over $\mathbb{F}_p$ has full rank $\operatorname{rank}(M_{\mathrm{HW}}) = 5$.
   - Non-anomalous orders ($\#J(C_5)(\mathbb{F}_p) \neq p^5$ and $r \neq p$) and high embedding degree ($p^k \not\equiv 1 \pmod r$ for $1 \le k \le 12$).
   - For every associated depressed cubic $h(x) = x^3 + a x + b$ in $\Phi_5$, `assert_nonspecial_elliptic_or_cubic` enforces $a \not\equiv 0 \pmod p$ ($j \not\equiv 0$), $b \not\equiv 0 \pmod p$ ($j \not\equiv 1728$), and $4 a^3 + 27 b^2 \not\equiv 0 \pmod p$.
2. **Pure Index Calculus Only (IC-vs-IC)**: Zero generic collision walks or non-IC subroutines appear anywhere in the crate — including during Jacobian order certification, which uses purely algebraic Monsky–Washnitzer $p$-adic cohomology (`src/kedlaya.rs`) cross-checked against $N_1 = \#C_5(\mathbb{F}_p)$, $\operatorname{tr}(M_{\mathrm{HW}})$, and random-divisor annihilation.
3. **Coordinate-Only Interface & Exact Verification**: Every solver accepts only public Mumford coordinates `(curve, d1, d2, r_or_none, seed)` with zero access to any planted scalar, and checks $[d_{\mathrm{hat}}] D_1 = D_2$ on $\operatorname{Jac}(C_5)(\mathbb{F}_p)$ before returning a solution.
4. **Full Cold-Stage Op Ledger**: Every field multiplication (`fmul`), squaring (`fsqr`), addition/subtraction (`fadd`), and inversion (`finv`) across setup (factor base, split even model, $P_{\mathcal{B}}$ product tree, $\Phi_5$ point enumeration), relation harvesting, algebraic target descent, 2-core contraction, sparse Wiedemann linear algebra, and final verification is tallied into $\mathrm{FPM} = \mathrm{fmul} + \mathrm{fsqr} + 10 \cdot \mathrm{finv}$, alongside total field operations $\mathrm{FPM} + \mathrm{fadd}$ for transparent accounting of addition-heavy Gray-code loops.

## 2. Frozen Round-1 Baselines & Round-2 Leads

- **Frozen Round-1 Pure-IC Baselines** (ported verbatim onto the same general ordinary curves and seeds):
  1. `Frozen-R1-Cantor-IC`: Random Cantor walk + Pellet discriminant character + $x^p \bmod u$ + Cantor–Zassenhaus (`0LP`).
  2. `Frozen-R1-Quad2LP-IC`: Random Cantor walk + Frobenius single-GCD gate + signed irreducible-quadratic `Quad-1LP` / `Quad-2LP` + Implicit 2-Core (`D_cap = 0`) Sparse Wiedemann.
  3. `Frozen-R1-OddPencilSieve-IC`: Round-1 odd-model sextic-residual function-pencil sieve $R_t(x) = (f_{11} - (v_5 + t u_5)^2)/u_5$ (total norm degree 11, Vieta `0LP/1LP/2LP`, Implicit 2-Core `D_cap = 0`).
- **Round-2 Pure-IC Leads**:
  1. **R2-L1 (`R2-L1-EvenPade-Split` & `R2-L1-EvenPade-Sieve`)**: Birational map via a rational non-Weierstrass point $(x_0, y_0)$ to a monic split even-degree model $Y^2 = F_{12}(X)$ ($\infty_{\pm} \in C_5(\mathbb{F}_p)$) with $Y_{\infty}(X)$ ($\deg(F_{12} - Y_{\infty}^2) \le 5$). Half-GCD / Padé approximants $r \equiv B(v - Y_{\infty}) \pmod u$ ($k = \deg B \in \{0, 1, 2\}$, $\deg r \le 4 - k$) yield degree-$\le 5$ residuals with exact regulator multiplicity $2k + 12 - (5 + d_R)$ on $P_0 = [(x_0, y_0)] - [\infty_{\mathrm{odd}}]$ ($D_\infty = 2 P_0$). The even-model sieve fixes 3 base points, precomputes $s_i$, and steps a 4th point via rank-1 updates $t_i = (s_i - s_4)/(X_i - X_4)$ (`4 fmul`/point via Montgomery batch inversion) on degree-10 norms, paired with Padé degree-5 target descent.
  2. **R2-L2 (`R2-L2-RemTree-IC`)**: Bernstein subproduct / remainder tree $P_{\mathcal{B}}(x) \bmod T_{\mathcal{U}}$ batch smoothness oracle classifying `0LP`, `Deg1-1LP`, `Deg1-2LP`, and `Quad-1LP` without per-candidate $x^p \bmod u_j$ or CZ on non-survivors, with batch-size crossover sweeps $M \in \{16, 64, 256, 512\}$.
  3. **R2-L3 (`R2-L3-GrayCode-Sieve` & `R2-L3-Phi5-PlaneSextic`)**:
     - Binary-reflected Gray-code 2-parameter even-model sieve $b_i(a) = s_i - a X_i \pmod p$ (`0 fmul`, `0 finv`, `1 fadd` per FB point per sieve line).
     - Above-threshold ($p > 720$, $p \in \{733, 853, 997\}$) coordinate-only $\Phi_5 : J(C_5) \to J(D'_5)$ plane-sextic (`d(5) = 6`, certified `quintic_rank = 21`, `sextic_rank = 27`) Diem `2LP` point-pencil line-section HECDLP head-to-head against hyperelliptic IC on identical $\Phi_5$ curves.
  4. **R2-L4 (`D_cap` 2-Core Graph Contraction & `R2-L4-OrderFree-CRT`)**:
     - Bounded-degree Markowitz contraction of LP vertices with $\deg \le D_{\mathrm{cap}}$ ($D_{\mathrm{cap}} \in \{0, 2, 3, 4\}$) on identical 2-core relation streams.
     - Order-Free HECDLP (`r_opt = None`) recovering both exact prime order $r = \operatorname{ord}(D_1)$ and $d_{\mathrm{hat}}$ via Multi-Prime CRT first-pass Sparse Wiedemann scalar inversion $u^T A^{-T} v \pmod{q_\ell}$, Wang rational reconstruction, and denominator GCD.

## 3. Campaign Suites & Controls

- **Suite 1**: 5 ordinary primes $p \in \{73, 131, 257, 509, 733\}$ $\times$ 5 seeds per arm across all 3 Frozen Round-1 IC baselines and 4 Round-2 IC arms.
- **Suite 2**: Bernstein remainder-tree batch crossover ($M \in \{16, 64, 256, 512\}$) vs per-divisor Pellet+CZ and Single-GCD on 512 random degree-5 divisors across $p \in \{131, 257, 509, 733\}$.
- **Suite 3**: Controlled `D_cap in {0, 2, 3, 4}` 2-core contraction sweep on identical real `Jac(C_5)` `2LP` matrices across $p \in \{131, 257, 509, 733\}$.
- **Suite 4**: Above-threshold ($p \in \{733, 853, 997\}$) $\Phi_5$ plane-sextic (`d(5) = 6`) Diem `2LP` HECDLP (3 seeds/prime) vs Frozen Round-1 and Round-2 hyperelliptic IC on identical $\Phi_5$ curves.
- **Suite 5**: Order-Free Multi-Prime CRT Sparse Wiedemann (`r_opt = None`) across $p \in \{73, 131, 257\}$ $\times$ 2 seeds.
- **Suite 6**: Paired-seed A/A control (`p = 257`, 5 pairs on identical curve/target), 10 negative controls (special curves $j \in \{0, 1728\}$, isotrivial, singular, anomalous, low embedding degree, wrong order, corrupted target), and live bitwise deterministic replay across 4 solver arms.
