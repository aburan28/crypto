# Round-3 Genus-5 (`g = 5`) Pure Index Calculus Experimental Protocol

- **Worktree & Branch:** `/Volumes/SSD990/hecdlp-g5` (`codex/hecdlp-pure-ic-r3-g5-20261209`, tracking PR `#7589`)
- **Crate:** `research/hecdlp_pure_ic_r3_g5_20261209/` (pure Rust `edition = "2021"`, empty `[dependencies]`, zero external scripts)
- **Prior Art & KB Receipts:**
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem factor bases and hyperelliptic index calculus)
  - `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic index calculus with endomorphisms)
  - `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall degree and algebraic point decomposition)
  - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor)
  - Merged lab predecessors: Round 1 (`crypto#7208..#7314`, `workspace#472`, `PR #6927`) and Round 2 (`crypto#7436..#7443`, `workspace#481`, `PR #7419`, frozen read-only crate `research/hecdlp_pure_ic_r2_g5_20261208/`).

## 1. Mandatory Domain & Algorithmic Constraints

1. **Strictly Ordinary Non-Special Genus-5 Curves Only:**
   Every curve $C_5 : y^2 = f_{11}(x)$ over $\mathbb{F}_p$ is programmatically certified before execution (`assert_ordinary_nonspecial_curve`):
   - Squarefree monic degree-11 polynomial ($\Delta(f_{11}) \not\equiv 0 \pmod p$),
   - Asymmetric coefficients (rejecting isotrivial $x^{11} + a$, $x^{11} + a x$, and odd-symmetric models with extra automorphisms, enforcing $\operatorname{Aut}(C_5) = \{\pm 1\}$),
   - Full Cartier-Manin / Hasse-Witt rank $\operatorname{rank}(M_{\mathrm{HW}}) = 5$ (ordinary Jacobian),
   - Exact Kedlaya $p$-adic cohomology Jacobian order $\#\operatorname{Jac}(C_5)(\mathbb{F}_p)$ cross-checked against $N_1 = \#C_5(\mathbb{F}_p)$, $\operatorname{tr}(M_{\mathrm{HW}}) \equiv -a_1 \pmod p$, and random-divisor annihilation,
   - Non-anomalous ($r \ne p$, $\#J \ne p^5$) and high embedding degree ($k > 12$),
   - For all $\Phi_5$ resolvent models, depressed cubic $h(x) = x^3 + a x + b$ satisfies `assert_nonspecial_elliptic_or_cubic(p, a, b)` ($a \ne 0$, $b \ne 0$, $4 a^3 + 27 b^2 \not\equiv 0 \pmod p$, excluding $j \in \{0, 1728\}$),
   - Factor-base bound $|\mathcal{B}| < 0.5 \sqrt{r}$ enforced on every HECDLP rung.

2. **Pure Index Calculus Only (IC-vs-IC Benchmarking):**
   Zero generic-group collision, random-walk, baby-step/giant-step, kangaroo, subgroup-decomposition, or meet-in-the-middle algorithms exist anywhere in the codebase. Every solver follows the pure Index Calculus pipeline (explicit algebraic factor base $\mathcal{B}$ + optional structured large-prime base $\mathcal{L}$, algebraic relation collection, 2-core/$D_{\mathrm{cap}}$ sparse linear algebra, and algebraic target descent). All Round-3 leads are benchmarked strictly IC-vs-IC against frozen Round-2 pure-IC champions.

3. **Coordinate-Only Interface & Cold Cost Accounting:**
   Every solver accepts ONLY public coordinates `(curve, d1, d2_or_targets, r_or_none, seed)` with zero access to any secret scalar, checks $[ \hat{d} ] D_1 == D_2$ directly on $\operatorname{Jac}(C_5)(\mathbb{F}_p)$, and charges every cold stage (`setup_ops`, `rel_ops`, `ind_ops`, `la_ops`, `verify_ops`) honestly into `OpCounter` using $\mathrm{FPM} = \mathrm{fmul} + \mathrm{fsqr} + 10 \cdot \mathrm{finv}$ (including every auxiliary-prime NTT butterfly, pointwise multiply, inverse scale, and CRT multiply at $1\,\mathrm{fmul}$).

## 2. Four Round-3 Leads & Six Benchmark Suites

1. **Lead R3-L1 (`src/ntt_remtree.rs`, Suite 2 + Suite 1 E2E):** Two-prime NTT ($P_1 = 998{,}244{,}353$, $P_2 = 1{,}004{,}535{,}809$, CRT $\bmod p$) + Newton-reciprocal `div_rem_ntt` subproduct/remainder tree (`O(M \log^2 M)`), checking `100%` classification parity against `Frozen-R2-Schoolbook-RemTree`, `Frozen-R2-Karatsuba-RemTree`, and `Frozen-R2-SingleGCD` across $p \in \{257, 509, 733, 1009, 1277\}$, $M \in \{16, 64, 256, 512\}$, and direct polynomial arithmetic degrees $32 \dots 2048$.
2. **Lead R3-L2 (`src/even_pade.rs`, `src/solvers.rs`, Suite 1):** Fused split-even ($Y^2 = F_{12}(X)$) 4-point binary-reflected Gray-code Padé norm sieve (`FusedEvenGray4`), sharing one fused $4 m_{\mathrm{FB}}$ batch inversion across both $\pm Y_i$, sweeping all $2^4 = 16$ sign states at $1\,\mathrm{fadd}, 0\,\mathrm{fmul}, 0\,\mathrm{finv}$ per signed FB point, harvesting both $t = 0$ exact degree-$\le 5$ Padé residuals and $t \ne 0$ degree-6 residuals vs `Frozen-R2-SplitEvenPade-IC` and `Frozen-R2-GrayCodeSieve-IC` across $p \in \{73, 131, 257, 509, 733\}$ (5 seeds/arm).
3. **Lead R3-L3 (`src/phi5_nodal.rs`, Suite 3):** Node-anchored ($\deg 6 \to \deg 4$, $1/24$ split rate), 4-node conic ($\deg 4$), Cremona 3-node conic ($\deg 6$, unlocking $p < 720$), and pointed-line ($0\mathrm{LP}/1\mathrm{LP}/2\mathrm{LP}$) pencil sieve on strictly ordinary non-special $\Phi_5$ 5-nodal plane sextics ($d(5) = 6, \delta = 5, j(h) \ne 0, 1728$), evaluated end-to-end on $\operatorname{Jac}(C_5)(\mathbb{F}_p)$ across $p \in \{509, 733, 853, 997\}$ (3 seeds/prime) against `Frozen-R2-Phi5-PlaneSextic` and hyperelliptic `R3-L4-BlockWiedemann4-IC`.
4. **Lead R3-L4 (`src/block_wiedemann.rs`, `src/solvers.rs`, Suites 4 & 5):**
   - **Part A (Suite 4):** Pure-Rust Block Wiedemann ($b = 4$) using Beckermann-Labahn right $\sigma$-basis over $\mathbb{F}_r^{4 \times 4}[z]$ + single-vector Horner Pass-2 evaluation, benchmarked head-to-head against `Frozen-R2-ScalarWiedemann-Dcap` ($b = 1$) on identical $D_{\mathrm{cap}} = 3$ contracted $\operatorname{Jac}(C_5)$ matrices across $p \in \{131, 257, 509, 733\}$ (3 seeds/prime).
   - **Part B (Suite 5):** Order-free ($r = \mathrm{None}$) full-kernel multi-target HECDLP across $K \in \{1, 4, 16\}$ targets at $p \in \{73, 131, 257\}$ (2 seeds/prime), recovering exact prime subgroup order $r = \operatorname{ord}(D_1)$ via multi-prime CRT Wiedemann + Wang rational reconstruction and solving all $K$ targets from one Block Wiedemann ($b = 4$) FB discrete-log vector $\ell \in (\mathbb{Z}/r\mathbb{Z})^{|\mathcal{B}|}$ plus $K$ Padé degree-$\le 5$ descents.
5. **Scientific Controls (Suite 6):** Independent-seed 5-pair A/A control at $p = 257$, 10/10 negative and special-curve rejections, and exact identical-seed deterministic replay verification (plus bitwise `--out` JSON parity check).
