# Genus-2 Point Splitting and Hyperelliptic Curve Index Calculus Protocol

## 1. Scope and Objectives
This study evaluates four algorithmic leads for divisor point splitting, Jacobian arithmetic, function-pencil sieving, and sparse linear algebra for the discrete logarithm problem on genus-2 hyperelliptic Jacobians $\operatorname{Jac}(C_2)(\mathbb{F}_p)$ (`HECDLP`) in standalone dependency-free Rust (`edition = "2021"`). [pcc:unverified]

Two smooth imaginary genus-2 curve families over odd prime fields $\mathbb{F}_p$ ($\deg f_5 = 5$, $\gcd(f_5, f_5') = 1$) are studied across five prime rungs $p \in \{131, 251, 521, 1031, 2081\}$ (all $p \equiv 1 \pmod 5$, 6 independent deterministic challenge seeds per rung):
1. **General monic quintics**: $C_2 : y^2 = x^5 + f_4 x^4 + f_3 x^3 + f_2 x^2 + f_1 x + f_0$.
2. **Cyclic $\zeta_5$-automorphism quintics**: $C_2 : y^2 = x^5 + a$ ($a \in \mathbb{F}_p^\times$) admitting the $\mathbb{F}_p$-rational order-5 automorphism $\phi_\omega(x, y) = (\omega x, y)$ with $\omega^5 \equiv 1 \pmod p$, $\omega \neq 1$.

## 2. Exact Jacobian Order Certification
For each curve $C_2 / \mathbb{F}_p$, we enumerate $N_1 = \#C_2(\mathbb{F}_p)$ and $N_2 = \#C_2(\mathbb{F}_{p^2})$ (over $\mathbb{F}_p[\sqrt{\nu}]$) including the Weierstrass point $\infty$, compute the Weil $L$-polynomial coefficients $a_1 = N_1 - (p + 1)$ and $a_2 = (a_1^2 + N_2 - p^2 - 1)/2$, and obtain:
$$\#\operatorname{Jac}(C_2)(\mathbb{F}_p) = L(1) = 1 + p^2 + (p + 1)a_1 + a_2 = \frac{N_1^2 + N_2}{2} - p.$$
Every curve order is cross-checked by scalar annihilation $[\#J] D = \mathcal{O}$ on 16 independent random divisors $D \in \operatorname{Jac}(C_2)(\mathbb{F}_p)$, and factored as $\#J = h \cdot r$ with prime $r > 5$ and $\gcd(h, r) = 1$. [pcc:unverified]

## 3. Cost Accounting and Coordinate-Only Gate
- **Cost Metric**: Every field operation in $\mathbb{F}_p$ and $\mathbb{F}_r$ is tallied via `OpCount { fmul, fsqr, fadd, finv }` with primary cost `FPM = fmul + fsqr + 10 * finv`. Setup tables, jump precomputations, rejected smoothness candidates, root extractions, sieve updates (`3 fadd` per bucket link), graph reductions, sparse Wiedemann iterations, and final scalar verification are all charged.
- **Coordinate-Only Contract**: Public and internal solvers accept only `(curve, d1, d2, r, seed)` — never the planted scalar $d$ — and return `Some(d_hat)` only after confirming `[d_hat] d1 == d2` on $\operatorname{Jac}(C_2)(\mathbb{F}_p)$ and `[r] d1 == [r] d2 == 0`. [pcc:unverified]

## 4. Preregistered Arms and Controls
- **Baselines**:
  - `Baseline-Rho-Neg2`: Distinguished-point Pollard $\rho$ with Cantor arithmetic, Brent cycle guard, and $\pm 1$ hyperelliptic involution canonicalization.
  - `Baseline-Rho-Auto10`: Distinguished-point Pollard $\rho$ on $y^2 = x^5 + a$ folding orbits of size 10 under $\langle -1, \phi_\omega \rangle$.
  - `Baseline-IC-Full` and `Baseline-IC-2LP-Tree`: Single-lane Cantor walk, Pellet pseudo-remainder character prefilter, Frobenius $x^p \bmod u(x)$ smoothness test, probabilistic Cantor-Zassenhaus root extraction, BFS spanning-tree 2LP elimination, and sparse Wiedemann modulo $r$.
- **Candidate Leads**:
  - **Lead G2-L1**: Zero-Frobenius quadratic Vieta discriminant splitting ($\Delta = u_1^2 - 4u_0$ character + $(-u_1 \pm \sqrt{\Delta})/2$ and Vieta complement $-u_1 - r_1$, evaluated in both `O(p)`-table and `O(1)`-memory Tonelli-Shanks forms).
  - **Lead G2-L2**: Explicit affine Harley chord-and-tangent genus-2 addition and doubling with $W = 32$ parallel walk lanes sharing one Montgomery batch inversion (`1 finv + 3(W - 1) fmul`).
  - **Lead G2-L3**: Nagao cubic-residual function-pencil sieve $R_t(x) = (f_5(x) - (v(x) + t u(x))^2)/u(x)$ with factor-base batch inversion, Vieta symmetric-sum (`e_1, e_2`) extraction of `0LP`, `1LP`, and `2LP` cofactors without polynomial factoring, and two-row generator/target individual-logarithm bridging.
  - **Lead G2-L4**: Implicit 2-core unmaterialized gain-graph operator `[A_FB | B_LP]` sparse Wiedemann modulo $r$ (compared against spanning-tree path substitution) and $\zeta_5$ automorphism-equivariant factor-base folding (`5x` column reduction via $\ell(\phi_\omega P) \equiv \lambda \ell(P) \pmod r$).
- **Controls**:
  1. **A/A Control**: Paired runs of `Lead-G2-L2-HarleyBatch32-Full` under two independent PRNG seed streams across all 5 primes.
  2. **Negative Controls**: Off-curve mutated Mumford divisors ($v_0 \mapsto v_0 + 1 \pmod p$) and non-subgroup cofactor-shifted divisors ($[r] D_2 \neq \mathcal{O}$ when $h > 1$) must return `None`.
  3. **Bitwise Deterministic Replay**: Re-executing any `(curve, d1, d2, r, seed, arm)` tuple must produce identical `recovered` scalars and identical `OpCount` totals.
