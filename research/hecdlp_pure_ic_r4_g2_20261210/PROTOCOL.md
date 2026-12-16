# Round-4 Pure Index Calculus HECDLP Protocol for Genus 2 (`Jac(C_2)(F_p)`)

## 1. Scope & Mandatory Constraints

This protocol specifies the Round-4 Pure Index Calculus investigation for general ordinary non-special genus-2 hyperelliptic curve discrete logarithms (`HECDLP`) on $\operatorname{Jac}(C_2)(\mathbb{F}_p)$ where $C_2: y^2 = f_5(x)$ is a monic degree-5 sextic-derived curve over a prime field $\mathbb{F}_p$.

1. **100% Pure Zero-Dependency Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`)**:
   Every finite-field primitive, zero-`fmul` binary Euclidean Jacobi symbol, Samuelson-Berkowitz division-free Sylvester discriminant, 2-prime/3-prime Garner CRT NTT remainder tree, 2-level Riemann-Roch $\mathcal{L}(4 D_\infty)$ / `1LP` tree target descent, 2D Bi-Gray split-even Padé norm sieve, exact reverse-backsubstituted Markowitz SGE, CSR delayed-reduction $b = 8$ Block Wiedemann solver, `U1024` CRT order-free kernel builder, and JSON receipt emitter is implemented in standalone Rust with empty `[dependencies]`.
2. **Strictly Ordinary Asymmetric Non-Special Curves (`j != 0, 1728`, `Aut(C_2) = {+-1}`)**:
   Every elliptic guard and every genus-2 ladder instance asserts:
   - $\Delta(f_5) \not\equiv 0 \pmod p$ (smooth non-singular curve),
   - $j(E) \not\equiv 0, 1728 \pmod p$ on elliptic guards, and explicit exclusion of cyclic $\zeta_5$ ($y^2 = x^5 + a$), biquadratic/bielliptic ($y^2 = x^5 + c_3 x^3 + c_1 x$), and special dihedral quintic families on $g = 2$,
   - Cartier-Manin / Hasse-Witt matrix $\det(H_{\text{HW}}) \not\equiv 0 \pmod p$ (ordinary $p$-rank $2$),
   - Non-anomalous prime subgroup order $r \mid \#\operatorname{Jac}(C_2)(\mathbb{F}_p)$ ($r \ne p$, $\gcd(h, r) = 1$) and MOV / Frey-Ruck embedding degree $k > 12$ ($p^k \not\equiv 1 \pmod r$ for $1 \le k \le 12$).
3. **Pure Index Calculus Only (`|B| / sqrt(r) < 0.50`, Zero Non-IC Subroutines, Zero Group-Walk Descent)**:
   - Explicit coordinate-defined algebraic factor base $\mathcal{B}$ (plus structured degree-1 and irreducible-quadratic `Quad-1LP` large-prime base $\mathcal{L}$) asserting $|\mathcal{B}| / \sqrt{r} < 0.50$ prior to every Known-Order and Order-Free DLP solve.
   - Zero generic group-collision, baby-step/giant-step, distinguished-point walk, birthday, or subgroup-decomposition methods anywhere in the crate.
   - Zero random or sequential group-walk steps (`group_steps == 0`) in Round-4 relation harvesting and target decomposition across all 7 primes up to $p = 16411$ ($28$-bit prime $r$).
   - Strictly coordinate-only solver APIs `solve(curve, d1, d2, r_or_none, seed)` and `solve_multi_target(curve, d1, targets, r_or_none, seed)` receiving zero secret scalar information and verifying $[\hat{d}] D_1 = Q_k$ directly on $\operatorname{Jac}(C_2)(\mathbb{F}_p)$.

## 2. Prior Art & Knowledge-Base Provenance

- Knowledge-base sources:
  - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincaré-factor embedding floor and ordinary Jacobian invariants),
  - `source:4daa0de1a0677796c4272d7d48ddb30f4` / `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao residual polynomial fall-degree decomposition),
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry / Diem sub-square-root algebraic factor-base bounds and double-large-prime graphs),
  - `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic index calculus structure and general ordinary curve baselines),
  - `source:3e0e246fd084f8419d409c84ac303f01` (genus-2 differential and Riemann-Roch section geometry).
- Lab lineage:
  - Round 1 (`isogeny-labs/crypto#6923`), Round 2 (`isogeny-labs/crypto#7416`), and Frozen Round-3 Pure-IC champions (`isogeny-labs/crypto#7586`).

## 3. Four Round-4 Pure-IC Candidate Leads (`R4-L1 .. R4-L4`)

1. **Lead `R4-L1` (Pellet-Stickelberger Discriminant-Parity Oracle & Scaled 2/3-Prime NTT Remainder-Tree Crossover)**:
   - `R4-L1a`: By Pellet (1878) and Stickelberger (1897), a squarefree degree-$d$ polynomial over $\mathbb{F}_p$ with $s$ irreducible factors satisfies $(\operatorname{disc}(f) / p) = (-1)^{d - s}$. For degree-2 Mumford and Padé polynomials $u(x) = x^2 + u_1 x + u_0$, $(\Delta / p) \in \{0, +1\}$ via the zero-`fmul` binary Euclidean integer Jacobi symbol decides complete $\mathbb{F}_p$-splitting with `0` Frobenius powers (`1 fsqr, 0 fmul, 0 finv`), generalized to arbitrary degree $d \ge 2$ via division-free (`0 finv`) Samuelson-Berkowitz Sylvester discriminants and 2-bit windowed addition-chain $x^p \bmod u$.
   - `R4-L1b`: Scaled 2-prime ($P_1 = 998244353, P_2 = 1004535809$) and 3-prime ($P_3 = 469762049$) Garner CRT NTT + cyclic $(x^N - 1)$ Bernstein-Harvey Newton-reciprocal remainder trees evaluated across $|\mathcal{B}| \in \{1024, 2048, 4096\}$ and batch sizes $M \in \{256, 512, 1024\}$ with `1 mul = 1 fmul` charged across all auxiliary NTT primes.
2. **Lead `R4-L2` (2-Level Deterministic Algebraic $\mathcal{L}(4 D_\infty)$ / `1LP` Tree Target Descent)**:
   - Eliminates random group walks during target decomposition by combining Level-1 $\mathcal{L}(3 D_\infty)$ and $\mathcal{L}(4 D_\infty) = H^0(C_2, 8[\infty] - D_{\text{target}} - P_a - P_b)$ quartic-section bucket scans (`2 fmul`/pt + Pellet Jacobi quadratic residual prefiltering) with Level-2 point-rooted Nagao cubic pencil resolution cancelling `1LP` affine intermediates $Q_{\text{int}}$ algebraically via `ZRelation::linear_combine`.
3. **Lead `R4-L3` (2D Bi-Gray Split-Even $Y^2 = F_6(X)$ Padé Sieve + Exact Unimodular $\pm 1$ & Modular Markowitz SGE)**:
   - Maps $C_2$ at a rational non-Weierstrass anchor $(x_0, y_0)$ to $Y^2 = Y_\infty(X)^2 + E_2(X)$ ($\deg E_2 \le 2$) with 2D Bi-Gray stepping (`0 fmul` sign-cube evaluation flips + `0 fmul` second-order finite-difference Padé cubic norm updates on $M_t(X)$), `1LP`-collision-first priority harvesting, division-free $M_t(X)$ Pellet `2LP` prefiltering, and exact reverse-backsubstituted Markowitz SGE (`weight <= 3`, `max_fill <= 4`, plus Pass-0 hair-forest back-substitution and unimodular `pivot in {+-1}` over $\mathbb{Z}$ for Order-Free CRT).
4. **Lead `R4-L4` (CSR Delayed-Reduction $b = 8$ Block Wiedemann + Order-Free `r = None` `U1024` Multi-Target $K \in \{1, 4, 16, 32\}$)**:
   - Implements CSR row-wise delayed modular reduction (`u128` row and column accumulators reduced once per row/column/lane) inside $b = 8$ Block Wiedemann (`16x16` $[0^8, 1^8]$-shifted Beckermann-Labahn Matrix Berlekamp-Massey over $\mathbb{F}_r^{8 \times 8}[x]$ with $O(1)$ lag-invariant `p_top` tracking, adaptive $b = 4$ fallback when $N_{\text{core}} < 64$) and dynamic-prime `U1024` CRT rational reconstruction certifying $\operatorname{ord}(D_1)$ when `r = None`.

## 4. Ladder, Controls & Disjoint Accounting Gates

- **7-Rung Ladder**: $p \in \{251, 521, 1031, 2081, 4099, 8209, 16411\}$ ($6$ seeds/rung for $p \le 4099$, $4$ seeds/rung for $p \in \{8209, 16411\}$), comparing all Round-4 arms head-to-head against Frozen Round-3 baselines from `crypto#7586` under exact `FPM = fmul + fsqr + 10 * finv`.
- **Disjoint Solve Accounting**: `receipts/r4_genus2_campaign.json` partitions every positive coordinate-only DLP solve checked via `[d_hat] D_1 == Q_k` into `disjoint_known_order_solves`, `disjoint_order_free_solves`, and `disjoint_control_solves` with zero overlap across categories, recording oracle/stepper/identical-matrix-LA ablations separately under `non_dlp_benchmark_runs`.
- **Controls & Determinism**: Independent-seed paired A/A controls, 9 negative/special-curve rejections, and `0`-byte bitwise `--out` JSON replay verification.
