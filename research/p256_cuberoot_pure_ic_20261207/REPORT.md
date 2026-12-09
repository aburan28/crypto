# Cube-Root ($\tilde{O}(n^{1/3})$) Pure Index Calculus Assessment for Prime-Field ECDLP & NIST P-256 (`secp256r1`)

**Study Directory:** `research/p256_cuberoot_pure_ic_20261207/`
**Pure-Rust Library Module:** `src/cryptanalysis/p256_cuberoot_pure_ic.rs`
**Machine-Checked Lean 4.36.0 Package:** `research/p256_cuberoot_pure_ic_20261207/lean/` (`P256CubeRootGate`, `AxiomAudit.lean`)

---

## 1. Scope, Compliance & Summary of Findings

This report records a four-track empirical, algebraic, and Lean 4 formal assessment of whether any Pure Index Calculus (IC) mechanism achieves cube-root ($\tilde{O}(n^{1/3})$) complexity—asymptotically as $p \to \infty$ or concretely on 256-bit NIST P-256 (`secp256r1`, $r_{256}^{1/3} \approx 2^{85.33}$)—on ordinary prime-order short-Weierstrass curves $E/\mathbb{F}_p : y^2 = x^3 + A x + B$ `[pcc:unverified]`.

Every curve, scaled prime-field control, and algorithm in this study obeys strict ordinary non-special curve gates ($\Delta(E) \not\equiv 0 \pmod p$, $j(E) \not\equiv 0, 1728 \pmod p$, non-2-, non-3-, and all-degree Tate non-isogenous to $j \in \{0, 1728\}$, non-supersingular $t \not\equiv 0 \pmod p$, non-anomalous $n \ne p$, prime subgroup order $n$ with cofactor $1$, high embedding degree, and $|\mathcal{B}| < 0.45\sqrt{n}$) and strictly follows the Pure Index Calculus paradigm (algebraic factor base + polynomial/Riemann–Roch/Gröbner point decomposition + sparse scalar Wiedemann over $\mathbb{Z}/n\mathbb{Z}$ + `[x]G = Q` verification, with zero BSGS, zero Pollard $\rho$ or kangaroo walks, zero MITM or group-sum collision tables, and zero Pohlig–Hellman subroutines) `[pcc:unverified]`.

Across all four Pure-IC tracks (`608` validated experimental receipts, `424` programmatic curve-safety checks with `0` $j \in \{0, 1728\}$ or non-IC violations, `215 / 215` end-to-end cold `[x]G = Q` Pure-IC discrete-logarithm solves, `8 / 8` real 256-bit `secp256r1` curve-point decompositions, and `26` axiom-audited Lean 4.36.0 theorems with `0 sorryAx`), the study establishes two sharply separated conclusions `[pcc:unverified]`:

1. **Conditional Asymptotic $\tilde{O}(p^{1/3})$ Shape ($p \to \infty$, Fixed Arity $m = 6$):** Conditional on subexponential Boolean clique-counting for fixed-arity circuits (`cntLong 5 1400`) and univariate quadratic-character Weil bounds, Kaarelson's fixed-$m = 6$ dilated short-interval Pure-IC pipeline has an asymptotic cold single-target complexity shape of $p^{1/3 + o(1)}$ time and $p^{1/6 + o(1)}$ space on ordinary curves $y^2 = x^3 - 3x + b$ ($j \notin \{0, 1728\}$). Track P1 machine-checks the $A \ne 0, B \ne 0$ square-product rigidity (`Lemma 5.4`) and Sylvester resultant core in Lean 4, demonstrates `36 / 36` cold fixed-$m = 6$ `[x]G = Q` solves (`100%` $T' - \nu I$ nonsingularity) through size label 28 (a 29-bit prime) alongside `24 / 24` matched frozen $m = 3, 4$ Pure-IC baselines, and shows empirically that Kaarelson's formal $2 / c_6(4) \approx 2^{57.43}$ query factor is Cauchy–Schwarz proof slack rather than a geometric coverage deficit ($c_6^{\text{emp}} \approx 1.3879 \times 10^{-3}$ at mean dilation to $8.5053 \times 10^{-2}$ at $f(u) = 2 X_{256}$, i.e., $1.349 \times 10^{14}\times$ to $8.264 \times 10^{15}\times$ larger than $c_6(4)$) `[pcc:unverified]`.
2. **Concrete Obstruction on 256-Bit NIST P-256 (`b = 256`):** On NIST P-256 ($X_{256} = \lfloor p_{256}^{1/6} \rfloor = 6,981,463,658,060 \approx 2^{42.67}$), factor-base enumeration (`2^{51.00}` $\mathbb{F}_p$ multiplications), empirical relation count (`2^{51.16}` oracle queries at mean dilation), and planted-diagonal low-memory sparse scalar Wiedemann (`2^{89.86}` $\mathbb{F}_r$ operations, `2.73 PB` RAM) all sit near the analytical $r_{256}^{1/3} = 2^{85.33}$ scale. However, every evaluated Pure-IC decomposition mechanism fails the fixed-arity decomposition gate on NIST P-256 by a wide margin above both $2^{85.33}$ and the analytical generic reference $\sqrt{\pi r_{256}/4} \approx 2^{127.83}$ (quoted analytically only): `cntLong 5 1400` requires $> 2^{12,406,901}$ steps per query; exterior Vieta `RR_Vieta_m6` requires $2^{266.01}$ bit operations per query (`2^{317.17}` total bit operations); P-256's depth-96 $T_2$-Dickson pole-tower F4 solver exhibits column-growth exponent $q_{\text{cols}}(6) \ge 5.82 > 1$ ($\ge 2^{248.5}$ Macaulay columns at $t = 43$) and increases unsaturated regularity on `crypto#4567` (`Cell 5`: `reg(I_tower) = 8 > reg(I_dense) = 6`); asymmetric $B = L^2$ ($m = 4$) 2-LP Graph-IC has per-query exponent $\theta = 1.858 > 1/6 > 0$; cold plane-cubic global lifts of NIST P-256 (`Cell 7`) reach Tate canonical height $\hat{h} = 23,221.63$ bits at rank $r = 9$; and non-black-box FIPS 186-4 Solinas folding with wraparound-free $[1, p_{256}^{1/6}]$ leaves has unconditional `MMD+` primal treewidth lower bound $\operatorname{tw}_{\text{lb}}^{\text{Solinas}}(256) = 548$ ($6.42\times$ above $b/3 = 85.33$, implying an $\Omega(2^{548})$ exact tensor-contraction floor) `[pcc:unverified]`.

### Literature & Knowledge-Base Context

Primary sources informing the four tracks include: Semaev (*Summation polynomials and the discrete logarithm problem on elliptic curves*, 2004); Gaudry (*Index calculus for abelian varieties of small dimension and the elliptic curve discrete logarithm problem*, J. Symb. Comput. 2009); Diem (*On the discrete logarithm problem in elliptic curves II*, Algebra Number Theory 2013); Petit, Kosters & Messeng (*Algebraic approaches for the elliptic curve discrete logarithm problem over prime fields*, PKC 2016); Joux & Vitse (*Elliptic curve discrete logarithm problem over small degree extension fields*, J. Cryptology 2013); Silverman (*The Xedni Calculus and the Elliptic Curve Discrete Logarithm Problem*, Des. Codes Cryptogr. 2000) and Jacobson–Koblitz–Silverman–Stein–Teske (2000) on global lift height blowup; Kaarelson's fixed-$m = 6$ dilated short-interval Boolean-clique formulation; and internal repository specifications `crypto#4567` (`FROZEN_CAS_SPEC.md`, `A-p256-aux-degree` `Cell 5`) and `Cell 7` (high-rank global-lift regulator and cold cubic interpolation) `[pcc:unverified]`.

---

## 2. Track P1: Kaarelson Fixed-`m=6` Pure-IC Solver, `A = -3` Variance/Coverage Census & Concrete P-256 Ledger

### 2.1 End-to-End Cold Fixed-`m=6` Pure-IC Solves (Size Labels 14–28, Reported Campaign Total `36 / 36`)

Track P1 implements explicit Weierstrass dilation $\phi_u : E \xrightarrow{\sim} E_u : y^2 = x^3 + u^4(-3)x + u^6 b$, short-interval factor base $\mathcal{B}_u = \{(x, y_{\text{can}}) \in E_u(\mathbb{F}_p) : 1 \le x \le X\}$ ($|\mathcal{B}_u| < 0.45\sqrt{n}$), purely algebraic Riemann–Roch $\mathcal{L}(7\mathcal{O} - (-R))$ + exterior Vieta quotient $\Lambda^6(H_{\mathcal{B}})$ degree-28 subresultant-GCD point decomposition (checking $W_u(X) B_2(X)^2 - A_3(X)^2 \equiv (X - x_R) U_6(X)$ and $\operatorname{rem}_X(H_{\mathcal{B}}(X), U_6(X)) \equiv 0$, with sign extraction $y_k = -A_3(x_k)/B_2(x_k)$), planted-diagonal rank-free relation matrix $M = T' - \nu I$, and two-pass sparse scalar Wiedemann over $\mathbb{F}_n$ (`src/cryptanalysis/p256_cuberoot_pure_ic.rs`). The campaign reports that across 14 scaled P-256-family primes ($p \equiv 7 \pmod{12}$), all `36 / 36` cold $m = 6$ runs and `24 / 24` matched frozen $m = 3, 4$ Pure-IC baseline runs recovered $x \equiv \log_G(Q) \pmod n$ and verified `[x]G = Q` on undilated $E/\mathbb{F}_p$ with `60 / 60` (`100%`) nonsingularity of $T' - \nu I$ `[pcc:unverified]`.

| $\lfloor\log_2 p\rfloor$ | Prime $p$ | $b$ | Prime Order $n$ | $j(E) \bmod p$ | $X$ | Solves (`[x]G=Q`) | `T'-νI` Nonsing. | Med $\|\mathcal{B}_u\|$ (`/\sqrt{n}`) | Med Queries | Med Subres. GCDs | Med Wied. Matvecs | Med LinAlg ($\mu\text{s}$) | Med Total Cold ($\text{ms}$) |
| :---: | ---: | ---: | ---: | ---: | ---: | :---: | :---: | :---: | ---: | ---: | :---: | ---: | ---: |
| `14` | `16,411` | `16` | `16,619` | `2,317` | `8` | `4 / 4` | `4 / 4` | `7.0` (`0.0543`) | `228` | `1,579` | `21.0` | `11.4` | `8.12` |
| `16` | `65,539` | `7` | `65,699` | `26,062` | `8` | `3 / 3` | `3 / 3` | `7.0` (`0.0273`) | `797` | `5,553` | `21.0` | `8.7` | `27.35` |
| `18` | `262,147` | `33` | `261,643` | `18,356` | `8` | `4 / 4` | `4 / 4` | `7.0` (`0.0137`) | `5,551` | `38,838` | `21.0` | `9.3` | `172.98` |
| `20` | `1,048,627` | `10` | `1,049,941` | `1,048,555` | `10` | `3 / 3` | `3 / 3` | `8.0` (`0.0078`) | `7,777` | `217,606` | `24.0` | `11.1` | `879.52` |
| `22` | `4,194,319` | `29` | `4,195,019` | `2,706,004` | `12` | `3 / 3` | `3 / 3` | `8.0` (`0.0039`) | `22,200` | `401,853` | `24.0` | `11.8` | `1,669.05` |
| `24` | `16,777,291` | `28` | `16,771,663` | `2,839,225` | `16` | `2 / 2` | `2 / 2` | `10.5` (`0.0026`) | `51,823` | `3,911,079` | `31.5` | `17.0` | `19,106.52` |
| `26` | `67,108,879` | `25` | `67,118,413` | `26,259,985` | `11` | `1 / 1` | `1 / 1` | `8.0` (`0.0010`) | `346,196` | `9,693,354` | `24.0` | `20.2` | `54,272.31` |
| `28` | `268,435,459` | `61` | `268,431,577` | `168,990,844` | `10` | `1 / 1` | `1 / 1` | `7.0` (`0.0004`) | `4,959,814` | `34,718,669` | `21.0` | `15.3` | `189,853.92` |
| **Reported campaign total** | **14 sizes** | — | — | — | — | **`36 / 36`** | **`36 / 36`** | `< 0.055 \sqrt{n}` | — | — | `3 \|\mathcal{B}_u\|` | `< 23 \mu\text{s}` | — |

The eight displayed field primes have bit lengths 15, 17, 19, 21, 23, 25, 27 and 29. Their solve counts sum to **21/21**. The summary reports **36/36 across 14 primes**, so six primes and 15 runs are outside the displayed rows. The original PR contains the report, code, and Lean files. The workspace registry gives aggregate counts and a digest for the P1 receipt file. Neither artifact provides the individual records needed to reproduce all 36 outcomes or the timing medians. [Original PR file list](https://github.com/isogeny-labs/crypto/pull/7324/files) · [Pinned summary registry](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/p256-cuberoot-pure-ic-20261207/p256_cuberoot_registry_20261207.json)

PARI/GP 2.17.4 independently reproduced every displayed group order and $j$-invariant. For each table row, `E=ellinit([-3,b],p)` gives `ellcard(E)==n` and `lift(E.j)==j`, and both `isprime(p)` and `isprime(n)` return 1. This checks the eight curve fixtures. It provides no independent timing measurement.

Matched IC-vs-IC comparisons against frozen `Flat_Semaev_Resultant_IC_m3` ($m = 3$) and `Baseline_m4_RR_Vieta_PureIC` ($m = 4$) on the same targets (size labels `14..24`) confirm the algebraic Vieta cancellation law: at arity $m$, exterior Vieta quotient width $\binom{|\mathcal{B}_u|}{m}$ multiplied by inverse acceptance probability $n / (2^m \binom{|\mathcal{B}_u|}{m})$ equals $n / 2^m = \Theta(n)$ divisor checks per relation regardless of $m$, while sparse Wiedemann linear algebra drops to $O(p^{1/3})$ field operations (`< 23` $\mu\text{s}$ at size label 28) `[pcc:unverified]`.

### 2.2 Empirical `A = -3` Dilation Variance & `m = 6` Coverage Census

Across exhaustive $\mathbb{F}_p^\times$ sums (`14, 16, 18` bits) and 200-dilation samples (`18..42` bits, $X = \lfloor p^{1/6} \rfloor \in [5, 128]$), signed factor-base cardinality $f(u) = 2|\mathcal{B}_u| = X + \delta(u)$ satisfies $\mathbb{E}_u[f(u)] \approx X$, $\Pr[f(u) \ge X/2] = 1.0000$ for all $b \ge 34$ ($X \ge 50$), and $\sum_{u \in \mathbb{F}_p^\times} \delta(u)^2 \approx 1.00 \cdot X(p - 1)$ (`ratio_to_13X_bound` $\in [0.05957, 0.08755]$), remaining roughly $13\times$ below the $13 X (p - 1)$ Weil bound. Exact `GenericF` guarded 6-tuple image fractions on $A = -3$ curves (`12..22` bits) match unrestricted 6-sumset coverage to within $99.9\%$ and exceed $c_6(4) = 1 / 97,168,240,593,076,224$ by $3.334 \times 10^{14}\times$ to $1.932 \times 10^{16}\times$ `[pcc:unverified]`.

### 2.3 Exact NIST P-256 (`b = 256`, $X_{256} = 6,981,463,658,060$) Concrete Cost & Space Ledger

For NIST P-256 ($y^2 = x^3 - 3x + b_{256}$, $p_{256} \equiv 7 \pmod{12}$, prime order $r_{256} \approx 2^{256}$), analytical reference scales (quoted analytically without executing non-IC algorithms) are $\sqrt{\pi r_{256}/4} \approx 2^{127.83}$ group operations for generic $\Theta(r^{1/2})$ and $r_{256}^{1/3} = 2^{85.33}$ operations for $\Theta(r^{1/3})$ `[pcc:unverified]`:

| Stage / Component on NIST P-256 ($b = 256$) | Proved `c_6(4)` + Formal `cntLong 5 1400` | Empirical $c_6^{\text{emp}}$ + Formal `cntLong 5 1400` | Empirical $c_6^{\text{emp}}$ + Algebraic `RR_Vieta_m6` | Space / Memory Footprint |
| :--- | :---: | :---: | :---: | :---: |
| **Stage 0: Factor-Base Enumeration** ($x \in [1, X_{256}]$) | `2^{51.00}` $\mathbb{F}_p$ muls (`2^{65.00}` bit ops) | `2^{51.00}` $\mathbb{F}_p$ muls (`2^{65.00}` bit ops) | `2^{51.00}` $\mathbb{F}_p$ muls (`2^{65.00}` bit ops) | `223.4 TB` (`2^{50.67}` bits) |
| **Stage 1: Required Oracle Queries** ($f + 1$ rows) | `2^{101.10}` ($f = 2X_{256}$) | `2^{51.16}` (mean dilation $c_6 \approx 1/720$) / `2^{46.22}` (upper $f = 2X_{256}$) | `2^{51.16}` (mean) / `2^{46.22}` (upper) | Streamed per row |
| **Stage 1: Cost per Oracle Query** | `> 2^{12,406,901.6}` steps ($n=257$) / `> 2^{790,953,989.6}` (`Xs(1545)=8`) | `> 2^{12,406,901.6}` to `> 2^{790,953,989.6}` source steps | `2^{240.51}` checks = `2^{266.01}` bit ops (mean) | `cntLong` scalar `48^g`: `59.02 TB`; `RR_Vieta`: $O(f \log p)$ |
| **Stage 1: Total Relation Collection Work** | `> 2^{12,407,002}` source steps | `> 2^{12,406,952}` source steps | `2^{317.17}` bit ops (mean) / `2^{318.23}` bit ops (upper) | Same as above |
| **Stage 2: Sparse Scalar Wiedemann** ($T' - \nu I \bmod r_{256}$) | `2^{95.83}` $\mathbb{F}_r$ ops (`2^{109.83}` bit ops, $f = 2X_{256}$, 12 RHS) | `2^{89.86}` $\mathbb{F}_r$ ops (`2^{103.86}` bit ops, $f = X_{256}$, 1 RHS) | `2^{89.86}` $\mathbb{F}_r$ ops (`2^{103.86}` bit ops, $f = X_{256}$, 1 RHS) | `2.73 PB` ($f = X_{256}$) / `5.45 PB` ($f = 2X_{256}$) |
| **Dominant End-to-End Cost** | `> 2^{12,407,002}` steps | `> 2^{12,406,952}` steps | `2^{317.17}` bit ops | `2.73 – 5.45 PB` |

---

## 3. Track P2: NIST P-256 $2^{96} \mid (p+1)$ Norm-One Torus $T_2$-Dickson Tower & Closure of `crypto#4567` (`Cell 5`)

### 3.1 Direct 256-Bit `secp256r1` Decompositions (`8 / 8`) & Cold Pure-IC Solves (`32 / 32`)

Because $v_2(p_{256} - 1) = 1$ rules out multiplicative $\mu_{2^t}$ Kummer towers over $\mathbb{F}_{p_{256}}$ while $v_2(p_{256} + 1) = 96$ divides the norm-one torus order $|T_2(\mathbb{F}_{p_{256}})| = p_{256} + 1$, NIST P-256 admits an exact depth-95 $\mathbb{F}_{p_{256}}$-splitting Chebyshev/Dickson quadratic tower $z_{\ell+1} = z_\ell^2 - 2$, $z_t = c_{\text{top}} \in \mathbb{F}_{p_{256}} \setminus \{\pm 2\}$ (reaching $N = 2^{43} \approx p_{256}^{1/6}$ at $t = 43$). Using 256-bit `[u64; 4]` arithmetic, `Dickson_T2_RR_PoleTower_Exact` ($w(z_{i,\ell}) = 2^\ell$) decomposed `8 / 8` planted curve-point sums directly on real 256-bit NIST P-256 across $(m, t) \in \{(2,2),(3,2),(4,2),(2,3),(3,3),(4,3),(5,3),(6,3)\}$ with exact Macaulay dimension parity against scaled prime $p = 261,631$ (`840 x 1,080` at `(m=6, t=3)`, `15,711,325` $\mathbb{F}_{p_{256}}$ ops). Across scaled P-256-congruence ordinary curves ($p \in \{1663, 2143, 2719, 6079\}$, $j \notin \{0, 1728\}$), all `32 / 32` cold Pure-IC solves verified `[x]G = Q`, reducing total cold field operations at $(p = 6079, m = 3, t = 4)$ from `60.49B` (`Flat_Univariate_RR_Unweighted`) to `70.09M` (`863.04x` op reduction) `[pcc:unverified]`.

### 3.2 Scaling Exponents $(q_{\text{cols}}(m), q_{\text{ops}}(m))$ at Cube-Root Arities $m = 5, 6$

By `PureICCubeRootGate.pure_ic_symmetric_cuberoot_iff`, reaching $\tilde{O}(n^{1/3})$ requires $q(5) = 0$ at $m = 5$ or $q(6) \le 1$ at $m = 6$ (and $q(6) < 2$ for sub-$n^{1/2}$). While `Dickson_T2_RR_PoleTower_Exact` maintains linear column scaling at $m = 2$ ($\text{max\_cols}(2, t) = 4 \cdot 2^t + 7$, $q_{\text{cols}}(2) = 1.00, q_{\text{ops}}(2) = 2.00$), once $|V_t| = 2^t$ leaves the small-set plateau at $t = 3 \to 4$ ($|V_4| = 16$), Macaulay width and elimination work grow super-linearly `[pcc:unverified]`:

| Formulation | $m$ | $t$ | $\|V_t\|$ | Status (`sat` / `null`) | $D_{\text{F4}}$ | `max_rows` | `max_cols` | $q_{\text{cols}} = \Delta \log_2(\text{cols})$ | `elim_ops` (`sat`) | $q_{\text{ops}} = \Delta \log_2(\text{ops})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | ---: | ---: | :---: | ---: | :---: |
| `Dickson_T2_RR_PoleTower_Exact` | `2` | `7` | `128` | `sat` / `unsat` | `256` | `506` | `519` | `0.98` | `217,562` | `2.00` |
| `Dickson_T2_RR_PoleTower_Exact` | `3` | `5` | `32` | `sat` / `unsat` | `64` | `1,694` | `1,961` | `1.83` | `27,350,930` | `4.99` |
| `Dickson_T2_RR_PoleTower_Exact` | `4` | `4` | `16` | `sat` / `unsat` | `45` | `17,200` | `18,306` | `5.46` | `478,604,201` | `9.02` |
| `Dickson_T2_RR_PoleTower_Exact` | `5` | `3` | `8` | `sat` / `unsat` | `22` | `1,127` | `1,355` | — | `6,802,969` | — |
| `Dickson_T2_RR_PoleTower_Exact` | `5` | `4` | `16` | `timeout` | `54` | `30,875` | `33,865+` | `>= 4.64` (gate `= 0`) | `> 117,126,144,278` | `> 14.07` |
| `Dickson_T2_RR_PoleTower_Exact` | `6` | `3` | `8` | `sat` / `unsat` | `22` | `840` | `1,080` | — | `14,683,810` | — |
| `Dickson_T2_RR_PoleTower_Exact` | `6` | `4` | `16` | `timeout` | `57` | `40,125` | `60,805+` | `>= 5.82` (gate `<= 1`) | `> 348,674,878,331` | `> 14.54` |

Extrapolated to $t = 43$ ($N = 2^{43} \approx p_{256}^{1/6}$), a single $m = 6$ pole-tower query exceeds $\binom{2^{43}}{6} \approx 2^{248.5}$ Macaulay columns, refuting the $q(6) \le 1$ gate `[pcc:unverified]`.

### 3.3 Certified Closure of `crypto#4567` (`Cell 5`, `A-p256-aux-degree` Over Real $\mathbb{F}_{p_{256}}$)

Certified generic-shear Artinian colon reductions (verified identically across two independent random seeds in Singular/SageMath) on the hash-pinned `FROZEN_CAS_SPEC.md` unsaturated ideals over actual 256-bit $\mathbb{F}_{p_{256}}$ establish that the auxiliary tower presentation increases Castelnuovo–Mumford regularity rather than lowering it, closing `Cell 5` (`crypto#4567`) in the negative `[pcc:unverified]`:

| Frozen Ideal (`FROZEN_CAS_SPEC.md`) | SHA-256 Prefix | Vars / Gens | Affine Krull Dim | GB Size (`gb_max_deg`) | Hilbert Numerator | Certified `reg(I)` (Seeds 1 & 2) | `sat_h` `(dim, reg)` |
| :--- | :---: | :---: | :---: | :---: | :--- | :---: | :---: |
| `depth2-dense` | `e365f78ce33d...` | `10` / `20` | `6` (proj `5`) | `50` (`6`) | `[1,4,1,-12,-4,53,-38,-45,72,-31,2,1]` | **`6`** (`reg(R/I) = 5`) | `(1, 1)` |
| `depth2-tower` | `db6f018f93d7...` | `12` / `22` | `6` (proj `5`) | `117` (`7`) | `[1,6,10,-7,-30,51,43,-58,-85,126,-31,-15,4,1]` | **`8`** (`reg(R/I) = 7`) | `(1, 1)` |

---

## 4. Track P3: Asymmetric $B = L^2$ ($m = 4$) 2-LP Graph-IC & Closure of `Cell 7` (Global Lifting)

### 4.1 Subtrack P3-A: Asymmetric $B = L^2$ ($2\mathcal{B} + 2\mathcal{L}$) Graph-IC (`48 / 48` Verified `[x]G = Q`)

Setting $|\mathcal{B}| = L \approx n^{1/6}$ (depth $t$) and $|\mathcal{L}| = B = L^2 \approx n^{1/3}$ (depth $2t$), deterministic 2-core pruning and spanning-forest cycle extraction (`reduce_2lp_cycles` in `src/cryptanalysis/p256_cuberoot_pure_ic.rs`) eliminate 100% of $\mathcal{L}$-columns into sparse $\mathcal{B}$-only rows (`avg_b_row_weight = 1.40..2.62`) solved via sparse scalar Wiedemann (`485..1,285` field operations), verifying `[x]G = Q` across `24 / 24` `Asym_2LP_Graph_IC` runs and `24 / 24` matched `Sym_m4_Pure_IC` controls. Separate $(S_2 \times S_2)$ symmetrization of the $V_t$ and $V_{2t}$ pole-tower slots (`W_RR_BiSymPoleTower_t_2t`) cuts `[2,2,4,4]` F4 work by `94.4x` (`2.485B` $\to$ `26.32M` ops) and lowers end-to-end field operations by `7.61x` relative to matched-$2t$ `Sym_m4_Pure_IC (4,0)` at $p = 4,159$ (`1.812B` vs `13.123B` oracle ops). Across $(t, 2t) = (1, 2) \to (2, 4) \to (3, 6)$ ($n \asymp 2^{6t}$), however, per-query work scales with exponent $\theta = \Delta \log_2(\text{ops}) / (6\Delta t) = 1.858$ (`BiSym`, `> 2.50M` cols at `(3,6)`) and $\theta = 1.598$ (`Mixed`), exceeding both the $\theta = 0$ cube-root gate and the $\theta < 1/6$ sub-$n^{1/2}$ gate proved in `PureICCubeRootGate.pure_ic_asym_2lp_cuberoot_iff` `[pcc:unverified]`.

### 4.2 Subtrack P3-B: High-Rank Global-Lift Regulator & Cold NIST P-256 Cubic Lift Law (`Cell 7`)

1. **Pre-Chosen Minimal-Conductor $\mathbb{Q}$-Curves Reduced Mod Ordinary Primes (`71 / 71` Pure-IC Solves, Ranks $r = 5..9$):** Extracting exact reduction-kernel lattices $\Lambda_p \subset \mathbb{Z}^r$ via Pure-IC Kummer/Semaev solves (`j != 0, 1728`, $|\mathcal{B}| \le 0.33\sqrt{n}$) across 71 primes (`20..28` bits) on `BrumerMcGuinness_r5`, `Elkies_minN_r6`, `Fermigier_r7`, `Fermigier_r8`, and `ElkiesWatkins_minN_r9` confirms Minkowski's $T^* \propto n^{2/r}$ scaling ($\hat{\beta} = 0.332 \pm 0.040$ at $r = 6$ down to $0.249 \pm 0.042$ at $r = 9$), while Mordell–Weil regulators grow from `14.79` ($r = 5$) to `33,288.74` ($r = 9$) and $\det(\Lambda_p) = n$ forces the Néron–Tate ellipsoid at $T^*$ to contain `1.40x..2.37x` $n$ global points ($\Omega(n)$ search without pre-known $\mathbb{Q}$-generators) `[pcc:unverified]`.
2. **Cold Plane-Cubic Lifts of Fixed NIST P-256 Through $r = 5..9$ Projective Points (`Cell 7` Closure):** Interpolating $r \in \{5, 6, 7, 8, 9\}$ LLL-reduced projective NIST P-256 points (`169.25`-bit coordinates in $\mathbb{Z}^3$) into a smooth plane cubic in $\mathbb{P}^2(\mathbb{Q})$ obeys the Siegel homogenization bound $\frac{512 r}{10 - r}$ bits (`cold_plane_cubic_siegel_exponent_blowup`), forcing multi-thousand-bit Tate canonical heights and closing `Cell 7` `[pcc:unverified]`:

| Interpolated P-256 Points $r$ | LLL Point Lift Bits | Cubic Coeff $\|C\|_\infty$ Bits | Siegel Bound $\frac{512 r}{10 - r}$ | $\log_2\|\Delta(\operatorname{Jac})\|$ Bits | Exact Tate Canonical Height $\hat{h}(\tilde{P}_i)$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `5` | `169.25` | `508.03` | `512.00` | `8,169.8` | `2,973.74` bits |
| `6` | `169.25` | `761.84` | `768.00` | `11,178.2` | `4,244.47` bits |
| `7` | `169.25` | `1,182.22` | `1,194.67` | `15,893.4` | `6,321.10` bits |
| `8` | `169.25` | `2,027.99` | `2,048.00` | `26,281.2` | `10,533.88` bits |
| `9` | `169.25` | **`4,562.63`** | **`4,608.00`** | **`56,790.4`** | **`23,221.63` bits** |

---

## 5. Track P4: Non-Black-Box NIST P-256 Solinas Carry Folding, Dispersion & Primal Treewidth

1. **Scaled P-256 Solinas Family ($f(2^w) = 2^{8w} - 2^{7w} + 2^{6w} + 2^{3w} - 1$):** For all integers $w \ge 1$ (odd and even), $f(2^w) \equiv 7 \pmod{12}$ holds identically (`p256_solinas_universal_mod12_eq_7`), and $f(2^w)$ is prime for $1 \le w \le 64$ if and only if $w \in \{1, 4, 32\}$ (`199`, `0xf1000fff = 4,043,313,151`, and 256-bit NIST P-256) `[pcc:unverified]`.
2. **Immediate Wraparound-Free Short-Interval Dispersion & `Door 4` Subcube Audit (`P4-1`):** Although every short-interval leaf $x_i \in [1, \lfloor p_{256}^{1/6} \rfloor]$ satisfies $x_i^3 - 3x_i + b_{256} < p_{256}$ with zero Weierstrass RHS wraparound, the first chord addition $u_{12} = x(P_1 + P_2) \bmod p_{256}$ disperses uniformly across $\mathbb{F}_{p_{256}}$: across $10^6$ real NIST P-256 pairs, $\Pr[u_{12} > p_{256}/2] = 0.499795$, single-bit entropies lie in $[0.999994, 1.000000]$, limb-boundary bit correlations at `95|96`, `127|128`, `191|192`, `223|224` lie within $\pm 0.00131$, and Kolmogorov–Smirnov $D_{\text{KS}} = 0.000582$ ($\sqrt{N} D_{\text{KS}} = 0.582 < 1.358$). Balanced subcube fiber excess stays at binomial noise ($e^\star = 0.0147$ bits on exact $w = 4$ `0xf1000fff` vs kill threshold $2b/3 = 21.33$), and Boolean XL solving degree on solvable $S_3$ systems is identical ($d_{\text{XL}} = 10$, `4 / 4` cold `m = 3` Pure-IC solves verified) across Solinas and random primes `[pcc:unverified]`.
3. **256-Bit NIST P-256 `m = 6` Chained-Semaev Primal Treewidth (`P4-2`):** Pruning all 6 leaves to $42$ wraparound-free bits and encoding internal reductions via P-256's weight-5 Solinas linear shift-fold lowers the witness-verified 256-bit $\mathbb{F}_2$ polynomial system from `3,631,894` (`Generic-ModP`) to `2,667,218` variables (`14,101,324` primal edges), yet the unconditional `MMD+` primal treewidth lower bound on actual 256-bit NIST P-256 is $\operatorname{tw}_{\text{lb}}^{\text{Solinas}}(256) = 548$ ($2.141b$, `Min-Fill` upper bound `4,347`; OLS fit $\operatorname{tw}_{\text{lb}}(b) = 2.0696b + 25.33$, $R^2 = 0.99811$ across $b \in [16, 256]$), exceeding $b/3 = 85.33$ by $6.42\times$ and $b/2 = 128.00$ by $4.28\times$ `[pcc:unverified]`.

---

## 6. Machine-Checked Lean 4.36.0 Package (`research/p256_cuberoot_pure_ic_20261207/lean/`)

The zero-dependency Lake package `P256CubeRootGate` (`leanprover/lean4:v4.36.0`) passes `bash tools/lean/proof-gate.sh research/p256_cuberoot_pure_ic_20261207/lean` (`PASS 50 thm 0 trusted`), `AxiomAudit.lean` (26 primary theorems audited), and `lake env leanchecker --fresh P256CubeRootGate` with zero `sorryAx`, zero `Lean.ofReduceBool` / `native_decide`, and zero user axioms `[pcc:unverified]`:

| Module | Audited Primary Theorems (`AxiomAudit.lean`) | Formal Content Checked |
| :--- | :--- | :--- |
| `P256CubeRootGate/KaarelsonANeZero.lean` (19 theorems) | `proportional_sq_implies_eq_ANeZero_BNeZero`, `pairProduct_eq_const_mul_sq_implies_eq_ANeZero_BNeZero`, `pairProduct_eq_const_mul_sq_implies_eq_or_neg_ANeZero`, `short_interval_sum_not_zero_mod`, `disc_dilatedRadicand`, `bezout_dilatedRadicand_deriv`, `dilatedRadicand_no_double_root`, `linear_elim_dilatedRadicands`, `disjoint_roots_of_sum_eq_zero`, `at_most_one_shared_root_ANeZero_BNeZero`, `sylvester_resultant_ideal_certificate`, `disjoint_roots_of_resultant_ne_zero`, `p256_solinas_and_mod12`, `p256_sixth_root_exact`, `p256_nonsingular_and_j_not_0_1728`, `p256_trace_and_five_exact_valuation`, `p256_not_cm_3_or_4_square`, `kaarelson_c6_4_exact_constants`, `kaarelson_cntLong_p256_concrete_bounds` | `A != 0, B != 0` `Lemma 5.4` square-product rigidity ($x_1 = x_2$, eliminating both $-1$ and $\omega_3$ orbits), cubic discriminant & Bézout squarefreeness, $\le 1$ shared root & exact Sylvester resultant, NIST P-256 $j \notin \{0, 1728\}$ & $5 \parallel (4p_{256} - t_{256}^2)$ all-degree Tate non-isogeny certificate, exact $X_{256}$, $c_6(4)$, and `cntLong 5 1400` step floors ($48 \cdot 2^{12,406,896} + 1$ at $n = 257$; $48 \cdot 2^{790,953,984} + 1$ at `Xs(1545) = 8`). |
| `P256CubeRootGate/CubeRootGates.lean` (4 theorems) | `pure_ic_symmetric_cuberoot_iff`, `pure_ic_asym_2lp_cuberoot_iff`, `la_bypass_cannot_break_barrier`, `wraparound_free_chord_wraps_mod_p` | Symmetric Pure-IC $1/3$-gate ($m \le 4$ impossible; $m = 5 \iff q = 0$; $m = 6 \iff q \le 1$), asymmetric 2-LP $1/3$-gate ($\theta = 0, \beta_S = 1/6, \beta_L = 1/3$) & $< 1/2$-gate ($\theta < 1/6$ at $B = L^2$), free-LA floor $\ge \sigma + 1 \ge 1$, and constructive NIST P-256 chord wraparound $x(P_6 + P_8), x(P_5 + P_6) \ge 2^{255} > p_{256}/2$. |
| `P256CubeRootGate/SpecializationAndLiftBarriers.lean` (3 theorems) | `per_summand_degree_additivity_barrier`, `cold_plane_cubic_siegel_exponent_blowup`, `p256_solinas_universal_mod12_eq_7` | Nullstellensatz arity-step additivity ($t + 3 > 1$ for `E1`, $t + 2 > 1$ for `full`) & severed-chain collapse, Siegel plane-cubic exponent $\frac{2 b r}{10 - r}$ blowup (`512..4608` bits on P-256 across $r = 5..9$), and universal $2^{8w} - 2^{7w} + 2^{6w} + 2^{3w} - 1 \equiv 7 \pmod{12}$ for all $w \ge 1$. |

---

## 7. Pure-Rust Verification Surface (`src/cryptanalysis/p256_cuberoot_pure_ic.rs`)

- [`OrdinaryPrimeCurve`] & [`ShortIntervalFactorBase`]: programmatic non-special curve gate ($\Delta \ne 0$, $j \notin \{0, 1728\}$, $\Phi_2/\Phi_3$ and Tate non-isogeny, $|\mathcal{B}_u| < 0.45\sqrt{n}$) and [`audit_dilation_variance`].
- [`solve_ecdlp_pure_ic`], [`decompose_rr_vieta_m6`], [`decompose_rr_vieta_m4`], [`decompose_flat_semaev_m3`], & [`wiedemann_solve_transpose_lowmem`]: cold end-to-end dilated short-interval Pure-IC solver with planted-diagonal $T' - \nu I$ and two-pass sparse scalar Wiedemann.
- [`reduce_2lp_cycles`] & [`sparse_wiedemann_normal_solve`]: deterministic 2-core pruning, BFS spanning-forest cycle extraction, and reverse 1-core $\mathcal{L}$-logarithm recovery.
- [`NistP256Curve`], [`build_p256_dickson_t2_fiber`], [`reduce_512_p256_with_carry`], & [`verify_p256_short_interval_chord_wraparound`]: bit-exact 256-bit NIST P-256 $T_2$-Dickson tower and FIPS 186-4 Solinas wraparound-free chord verifier, covered by 7 deterministic `#[cfg(test)]` unit tests `[pcc:unverified]`.
