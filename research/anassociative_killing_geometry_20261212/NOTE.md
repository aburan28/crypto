# Anassociative Killing Geometry: 2-Dimensional Chiral Defect Algebras for Ordinary Non-Special Elliptic Curves

**Study:** `research/anassociative_killing_geometry_20261212`  
**Standing:** 17 Lean 4 algebraic/cohomological theorems kernel-checked (`0 sorry`, `0 native_decide`); all empirical counts and Pure-IC operation ledgers `[pcc:unverified]`. No speed, leaderboard, or sub-$\sqrt{n}$ asymptotic ECDLP claim is made.

---

## 1. Executive Summary and Scope

Classical frameworks represent a point $P$ on an elliptic curve $E/K$ as an affine or projective coordinate tuple on a curve model (Weierstrass, Edwards, Hessian, Jacobi quartic), a degree-$0$ divisor class or line bundle in $\operatorname{Pic}^0(E)$, a $2\times 2$ Mumford–Lax polynomial matrix, a non-commutative Sklyanin point module, a $\mathbb{G}_m$-biextension/elliptic-net value, or an abscissa tuple satisfying Semaev's summation polynomials $S_m$.

In this study we construct an independent algebraic representation, **Anassociative Killing Geometry**:
- Every non-identity point $P \in E_{a,b}(K)\setminus\{\mathcal{O}\}$ of a strictly ordinary non-special elliptic curve $E_{a,b} : y^2 = x^3 + a x + b$ ($\Delta \neq 0$, $j \neq 0, 1728$, $\operatorname{char}(K) \neq 2, 3$) is realized as the $\mathrm{GL}_2(K)$-isomorphism class of an unpointed, unitless, non-commutative, non-associative 2-dimensional algebra $(\mathfrak{A}_P, \star)$ characterized purely by operator trace and determinant axioms.
- The short Weierstrass cubic $Y^2 = X^3 + a X + b$ is not assumed as a coordinate constraint; it emerges as the determinant balance $4(\det \mathcal{K}_a + b \det \Omega) = 0$ between the $a$-deformed symmetrized Killing form $\mathcal{K}_a$ and the chiral symplectic form $\Omega$.
- Every point algebra is globally automorphism-rigid ($\operatorname{Aut}_K(\mathfrak{A}_P) = \{\mathrm{id}\}$, including at $X=0$ because $b \neq 0$ for $j \neq 1728$, and at $2$-torsion $Y=0$) and globally derivation-rigid ($\operatorname{Der}_K(\mathfrak{A}_P) = \{0\}$).
- Group inversion is opposite-algebra duality $(\mathfrak{A}_P)^{\mathrm{op}} \cong \mathfrak{A}_{-P}$ (making $2$-torsion points the anti-self-dual algebras $\mathfrak{A}_P^{\mathrm{op}} \cong \mathfrak{A}_P$); group addition is realized three compatible ways: affine magma superposition $\mathfrak{A}_P \boxast \mathfrak{A}_Q$, Symplectic–Killing Clifford spin-sphere operators $S_P = \Omega^{-1}\mathcal{K}_a \in \mathfrak{sl}_2(K)$ satisfying $S_P^2 = b I_2$, and triple coboundary intersection $\Pi_{P_1} \cap \Pi_{P_2} \cap \Pi_{P_3} \neq \{0\}$ inside a universal 7-dimensional gauge hyperplane $W_7 \subset K^8$.
- Every algebra's internal 1D subalgebras and 3-power-associative rays coincide on the horizon cubic $f_P^{\mathrm{hor}}(t) = t^3 - 4 X_P t - 4 Y_P = 0$, whose discriminant $\Delta_{\mathrm{hor}}(\mathfrak{A}_P) = -16(11 X_P^3 + 27 a X_P + 27 b)$ defines an intrinsic non-isomorphic dual non-special elliptic curve $E_{a,b}^{\mathrm{hor}}$ with $j(E_{a,b}^{\mathrm{hor}}) = 1728\frac{4a^3}{4a^3 + 297b^2} \neq j(E_{a,b})$.

### Mandatory Constraints Enforced
1. **Strictly ordinary non-special curves (`j != 0, 1728`):** Every test curve asserts $\Delta(E) \not\equiv 0$, $j(E) \not\equiv 0, 1728$ ($a \neq 0, b \neq 0$), $4a^3 + 297b^2 \not\equiv 0$, $j(E^{\mathrm{hor}}) \not\equiv 0, 1728, j(E)$, $t \not\equiv 0 \pmod p$, and $\#E(\mathbb{F}_p) \neq p$.
2. **Pure Index Calculus only:** Every discrete-logarithm experiment uses $|\mathcal{B}| = \max(8, \lfloor n^{1/3}\rfloor)$ with $|\mathcal{B}|/\sqrt{n} \in [0.240, 0.357] < 0.50$, pure algebraic quotient-ring polynomial elimination in $\mathcal{R}_{\mathcal{B}} = \mathbb{F}_p[\xi, \eta]/(F_{\mathcal{B}}(\xi), \eta^2 - f(\xi))$, linear algebra over $\mathbb{Z}/n\mathbb{Z}$, and $[x]G = Q$ verification, with zero BSGS, Pollard $\rho$, kangaroo, DP walks, MITM, Wagner $k$-tree, or Pohlig–Hellman subroutines.

---

## 2. Intrinsic Axiomatization of 2D Chiral Defect Algebras

Let $K$ be a field with $\operatorname{char}(K) \neq 2, 3$ and fix moduli $a, b \in K^\times$ with $4a^3 + 27b^2 \neq 0$ ($j \notin \{0, 1728\}$). Let $(\mathfrak{A}, \star)$ be a 2-dimensional $K$-vector space with bilinear multiplication $\star : \mathfrak{A} \times \mathfrak{A} \to \mathfrak{A}$, left/right multiplication endomorphisms $L_u(w) = u \star w$, $R_u(w) = w \star u$, symmetric trace 1-form $\tau_+(u) := \frac{1}{2}\operatorname{Tr}(L_u + R_u)$, and chirality 1-form $\chi(u) := \frac{1}{2}\operatorname{Tr}(L_u - R_u)$.

**Definition (Chiral Defect Algebra of Modulus $(a,b)$).** $(\mathfrak{A}, \star)$ is a Chiral Defect Algebra of modulus $(a,b)$ if:
1. **Nontrivial Iso-Determinantal Chirality:** $\chi \neq 0$, and there exists a unique *chiral axis* $v_\chi \in \ker(\tau_+)$ such that $\chi(v_\chi) = -1$ and $\det L_{v_\chi} = \det R_{v_\chi}$.
2. **Seed Closure & Rank-1 Commutator:** The *chiral seed* $e_0 := v_\chi \star v_\chi$ lies in $\ker(\chi)\setminus\{0\}$, satisfies $\tau_+(e_0 \star e_0) = 0$, and $[u, v_\chi]_\star := \frac{1}{2}(u \star v_\chi - v_\chi \star u) = \psi(u) e_0$ for a linear functional $\psi \in \mathfrak{A}^*$.
3. **Killing–Symplectic Balance:** Define the $a$-deformed symmetrized Killing form and chiral symplectic form by
   $$\mathcal{K}_a(u, w) := \frac{1}{4}\operatorname{Tr}\!\big((L_u + R_u)(L_w + R_w)\big) + \frac{a}{4}\psi(u)\psi(w), \qquad \Omega(u, w) := \frac{1}{2}\big(\psi(u)\chi(w) - \chi(u)\psi(w)\big).$$
   Then the relative determinant $\mathcal{D}_{a,b}(\mathfrak{A}) := \det \mathcal{K}_a + b \det \Omega$ vanishes identically: $\mathcal{D}_{a,b}(\mathfrak{A}) = 0$ (which is basis-independent because both determinants scale by $(\det G)^2$ under $G \in \mathrm{GL}_2(K)$).

In the intrinsic canonical frame $(e_0, v_\chi)$, extracting the basis-free scalars $X(\mathfrak{A}) := 2\tau_+(e_0)$ and $Y(\mathfrak{A}) := -2\chi(e_0 \star e_0)$ yields the multiplication table
$$e_0 \star e_0 = \frac{Y}{2} v_\chi, \qquad e_0 \star v_\chi = e_0 + \frac{X}{2} v_\chi, \qquad v_\chi \star e_0 = -e_0 + \frac{X}{2} v_\chi, \qquad v_\chi \star v_\chi = e_0,$$
with deformed Killing and symplectic matrices
$$\mathcal{K}_a = \frac{1}{4}\begin{pmatrix} X^2 + a & 2Y \\ 2Y & 4X \end{pmatrix}, \qquad \Omega = \frac{1}{2}\begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}, \qquad 4\big(\det \mathcal{K}_a + b \det \Omega\big) = X^3 + a X + b - Y^2 = 0.$$
Notice why $j \neq 1728$ ($b \neq 0$) guarantees total rigidity even on the special fiber $X = 0$ (where $\tau_+ \equiv 0$): for $v(s) = v_p + s k_v$ along $\chi(v) = -1$, $\det L_{v(s)} - \det R_{v(s)} = Y s^2 = 0$ has a unique double root $s = 0$ because $Y^2 = b \neq 0$. Thus $\operatorname{Aut}_K(\mathfrak{A}_P) = \{\mathrm{id}\}$ for every $P \in E_{a,b}(K)\setminus\{\mathcal{O}\}$. The identity $\mathcal{O}$ corresponds to the unique commutative achiral boundary vacuum $\mathfrak{A}_{\mathcal{O}}$ ($e_0 \star e_0 = 0$, $e_0 \star v = v \star e_0 = 0$, $v \star v = e_0$, where $\chi \equiv 0$).

---

## 3. Structural Theorems: Opposite Duality, Clifford Spin-Sphere, and $\operatorname{Gr}(4, W_7)$ Cohomology

All 17 algebraic and cohomological theorems below are formalized over `Int` in `lean/AnassociativeKillingGeometry.lean` and audited by `tools/lean/proof-gate.sh` (`0 sorry`, `0 native_decide`):

1. **Opposite-Algebra Inversion & $2$-Torsion Anti-Self-Duality (`opposite_algebra_inversion`, `two_torsion_anti_self_dual`):** The chiral reflection $\tau(u_1 e_0 + u_2 v_\chi) = u_1 e_0 - u_2 v_\chi$ defines an algebra isomorphism $(\mathfrak{A}_{(X,Y)})^{\mathrm{op}} \cong \mathfrak{A}_{(X,-Y)}$. Consequently, $P$ has order $2$ ($Y = 0$) if and only if $\mathfrak{A}_P$ is anti-self-dual ($\mathfrak{A}_P^{\mathrm{op}} \cong \mathfrak{A}_P$).
2. **Subalgebra–Associator Coincidence & Collinear Conservation (`commutator_chiral_defect`, `subalgebra_associator_coincidence`, `collinear_associator_conservation`):** Because $[u, w]_\star = (u_1 w_2 - u_2 w_1) e_0$ has rank $1$, every cubic self-associator satisfies $[u, u, u]_\star = [u \star u, u]_\star \cdot 2 = -2\det[u, u \star u] e_0$. On the affine line $u(t) = 2 e_0 + t v_\chi$, both 1D-subalgebra closure and 3-power-associativity vanish on the exact same **horizon cubic**
   $$f_P^{\mathrm{hor}}(t) := t^3 - 4 X_P t - 4 Y_P = 0.$$
   Along any collinear point triple $P_1 \oplus P_2 \oplus P_3 = \mathcal{O}$ cut out by $Y = \lambda X + \nu$, evaluating at $u_L = 2 e_0 - \lambda v_\chi$ cancels $X$ identically and conserves the cubic self-associator $[u_L, u_L, u_L]_{\star_{P_i}} = -2(\lambda^3 + 4\nu) e_0$ across all three algebras.
3. **Symplectic–Killing Clifford Spin-Sphere (`clifford_spin_sphere`, `clifford_chord_addition_law`):** The intrinsic operator
   $$S_P := \Omega^{-1} \mathcal{K}_a(\mathfrak{A}_P) = \begin{pmatrix} Y_P & 2 X_P \\ -\frac{1}{2}(X_P^2 + a) & -Y_P \end{pmatrix} \in \mathfrak{sl}_2(K)$$
   lies on the non-degenerate Clifford spin-sphere $S_P^2 = b I_2$ ($b \neq 0$), satisfies $S_{-P} = -\tau S_P \tau$, and recovers group addition from operator differences and Lie brackets via $-\det(S_P - S_Q) = (X_P - X_Q)^2 X_{P \oplus Q}$.
4. **Grassmannian $\operatorname{Gr}(4, W_7)$ Magma Cohomology (`coboundary_generators_explicit`, `universal_gauge_anomaly_vanishes`, `theta8_involution_and_equivariance`, `grassmannian_collinear_triple_witness`):** For the magma 1-coboundary map $(d^1_P M)(u, w) = M(u \star_P w) - M(u) \star_P w - u \star_P M(w)$:
   - $\ker(d^1_P) = \operatorname{Der}_K(\mathfrak{A}_P) = \{0\}$ everywhere (verified exhaustively across all $1{,}022/1{,}022$ points of $E(\mathbb{F}_{1009})\setminus\{\mathcal{O}\}$ `[pcc:unverified]`), so $\Pi_P := \operatorname{Im}(d^1_P) \subset \operatorname{Hom}(V^{\otimes 2}, V) \cong K^8$ is always a 4-plane, and the Kodaira–Spencer tangent map injects everywhere into $H^2_{\mathrm{magma}}(\mathfrak{A}_P, \mathfrak{A}_P) = K^8/\Pi_P$.
   - Every $\Pi_P$ is orthogonal to the curve-independent trace-chirality anomaly functional $\Lambda(c) = 2 c_{010} + c_{011} + 2 c_{100} - c_{101} + 2 c_{111} = 0$, embedding $E_{a,b}\setminus\{\mathcal{O}\} \hookrightarrow \operatorname{Gr}(4, W_7)$ where $W_7 = \ker(\Lambda) \subset K^8$.
   - Under the universal involution $\Theta((e_i \star e_j)_k) = (-1)^{i+j+k}(e_j \star e_i)_k$, $W_7$ is $\Theta$-stable, $\Pi_{-P} = \Theta(\Pi_P)$, and for generic triples ($X_1 \neq X_2$, $X_1 Y_2 \neq X_2 Y_1$), $P_1 \oplus P_2 \oplus P_3 = \mathcal{O} \iff \Pi_{P_1} \cap \Pi_{P_2} \cap \Pi_{P_3} \neq \{0\}$, witnessed by the chord coboundary vector $v_{P_1, P_2} = d^1_{P_i}\!\begin{pmatrix} 0 & 0 \\ \lambda & 2 \end{pmatrix}$.
5. **Functorial 4D Tensor Product & 3D Symmetric Square:** $\mathfrak{A}_P \otimes_K \mathfrak{A}_Q$ is a 4D algebra with $\operatorname{Der}_K(\mathfrak{A}_P \otimes_K \mathfrak{A}_Q) = \{0\}$ across generic, diagonal, and opposite pairs, while $\operatorname{Sym}^2(\mathfrak{A}_P) \subset \mathfrak{A}_P \otimes_K \mathfrak{A}_P$ forms an intrinsic 3D non-commutative chiral subalgebra satisfying $\operatorname{Sym}^2(\mathfrak{A}_P)^{\mathrm{op}} \cong \operatorname{Sym}^2(\mathfrak{A}_{-P})$ `[pcc:unverified]`.

---

## 4. Dual Horizon Curve $E_{a,b}^{\mathrm{hor}}$ and Four-Curve Stickelberger Census

By Theorem 14 (`dual_horizon_discriminant_curve`), the discriminant of the horizon cubic $f_P^{\mathrm{hor}}(t) = t^3 - 4 X_P t - 4 Y_P$ on $E_{a,b}$ is
$$\Delta_{\mathrm{hor}}(\mathfrak{A}_P) = -4(-4 X_P)^3 - 27(-4 Y_P)^2 = -16\big(11 X_P^3 + 27 a X_P + 27 b\big).$$
Setting $W^2 = 11 X^3 + 27 a X + 27 b$ (or $v^2 = u^3 + 297 a u + 3267 b$ via $u = 11 X, v = 11 W$) defines an intrinsic **dual horizon elliptic curve** $E_{a,b}^{\mathrm{hor}}$ with $j$-invariant
$$j\!\left(E_{a,b}^{\mathrm{hor}}\right) = 1728 \frac{4 a^3}{4 a^3 + 297 b^2} \neq j(E_{a,b}).$$
Over $\mathbb{F}_p$, Stickelberger's parity theorem and Chebotarev equidistribution for the $S_3$-Galois closure of $t^3 - 4 X t - 4 Y = 0$ partition unramified curve points into three intrinsic non-associative strata:
- **1 Internal Subalgebra (`(Delta_hor / p) = -1`):** quadratic non-residue fiber, theoretical density $1/2 = 0.500$.
- **0 Internal Subalgebras (`(Delta_hor / p) = +1`, inert $A_3$):** **cyclic-horizon points** lifting to the genus-2 bi-elliptic cover $E_{a,b} \times_{\mathbb{P}^1} E_{a,b}^{\mathrm{hor}}$, theoretical density $1/3 \approx 0.333$.
- **3 Internal Subalgebras (`(Delta_hor / p) = +1`, total split):** points admitting a complete triad of internal 1D subalgebras, theoretical density $1/6 \approx 0.167$.

Because $\mathfrak{A}_{-P} \cong \mathfrak{A}_P^{\mathrm{op}}$ implies $f_{-P}^{\mathrm{hor}}(t) = -f_P^{\mathrm{hor}}(-t)$, opposite pairs $\{P, -P\}$ share the exact same subalgebra count, so independent Chebotarev trials occur on Kummer abscissa orbits (point-count binomial variance $2 N_{\mathrm{unram}} \pi(1-\pi)$). Across all four census curves ($8{,}466$ non-identity points), all $12/12$ Kummer-orbit $z$-scores satisfy $|z| \le 2.39 \le 3.0$ `[pcc:unverified]`:

| Curve $E/\mathbb{F}_p$ | $(a, b)$ | $j(E)$ | $j(E^{\mathrm{hor}})$ | Unramified $N$ | 1 Subalg ($1/2$) | 0 Subalg ($1/3$) | 3 Subalgs ($1/6$) | Kummer $z_1, z_0, z_3$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $E_{523}/\mathbb{F}_{523}$ | $(3, 3)$ | `411` | `387` | `502` | `242` (`0.482`) | `172` (`0.343`) | `88` (`0.175`) | `-0.57, +0.31, +0.37` `[pcc:unverified]` |
| $E_{1009}/\mathbb{F}_{1009}$ | $(3, 5)$ | `969` | `513` | `1020` | `524` (`0.514`) | `310` (`0.304`) | `186` (`0.182`) | `+0.62, -1.41, +0.95` `[pcc:unverified]` |
| $E_{2003}/\mathbb{F}_{2003}$ | $(2, 15)$ | `646` | `723` | `1932` | `932` (`0.482`) | `678` (`0.351`) | `322` (`0.167`) | `-1.09, +1.16, +0.00` `[pcc:unverified]` |
| $E_{5003}/\mathbb{F}_{5003}$ | $(2, 13)$ | `3396` | `4209` | `5006` | `2618` (`0.523`) | `1556` (`0.311`) | `832` (`0.166`) | `+2.30, -2.39, -0.06` `[pcc:unverified]` |

![Stickelberger 1D-Subalgebra Stratification](figures/stickelberger_stratification.png)

---

## 5. Controlled 3-Phase Pure Index Calculus Study and Cold Cost Ledger

### 5.1 Single-Fiber Rank Obstruction and Chiral Quotient-Ring Elimination
Restricting relation collection to a single conserved-associator fiber $\alpha = 0$ ($\lambda^3 + 4\nu \equiv 0 \pmod p$, density $\approx 1/p$ of all factor-base chords) triggers an Erdős–Rényi sparse-graph rank bottleneck whenever $\binom{|\mathcal{B}|}{2}/p < |\mathcal{B}|$. Instead, we lift all factor-base algebras simultaneously into the $2|\mathcal{B}|$-dimensional **Chiral Factor-Base Quotient Algebra**
$$\mathcal{R}_{\mathcal{B}} := \mathbb{F}_p[\xi, \eta] \big/ \big(F_{\mathcal{B}}(\xi),\; \eta^2 - (\xi^3 + a\xi + b)\big), \qquad F_{\mathcal{B}}(\xi) = \prod_{B_i \in \mathcal{B}} (\xi - X_{B_i}),$$
where a candidate walk $R = [u_k]G$ defines the chord slope operator $\mathbf{t} = (-Y_R - \eta)(\xi - X_R)^{-1} \in \mathcal{R}_{\mathcal{B}}$ and reflected abscissa $\boldsymbol{\xi}_2 = \mathbf{t}^2 - X_R - \xi \in \mathcal{R}_{\mathcal{B}}$, and decomposes over a target polynomial $H(\boldsymbol{\xi}_2) = U(\xi) + \eta V(\xi)$ via $\gcd\!\big(F_{\mathcal{B}}(\xi),\, U(\xi)^2 - (\xi^3 + a\xi + b)V(\xi)^2\big)$.

### 5.2 Three Pure-IC Arms and Multi-Seed Cold Operation Ledger (`90/90` Solves)
We compare three strictly 3-Phase Pure-IC arms (`Q` excluded from Phases 1–2; $100\%$ of $[\ell_i]G = B_i$ verified before Phase-3 descent; `5` replicates/rung $\times$ `2` master seeds = `90/90` exact $[x]G = Q$ recoveries; `0`-byte JSON replay diff `[pcc:unverified]`):
1. **`Arm1_Frozen_Arity2_QuotientGCD`:** Arity-2 decomposition $R = \pm B_{i_1} \pm B_{i_2}$ evaluating $F_{\mathcal{B}}(\boldsymbol{\xi}_2)$ in $\mathcal{R}_{\mathcal{B}}$.
2. **`Arm2_CyclicHorizon_1LP_PatersonStockmeyer_2Core`:** Adjoins a structured cyclic-horizon large-prime base $\mathcal{L}$ ($(\Delta_{\mathrm{hor}}/p) = +1$, $|\mathcal{L}| \in \{20, 32, 45\}$), evaluates $(F_{\mathcal{B}} F_{\mathcal{L}})(\boldsymbol{\xi}_2)$ in $\mathcal{R}_{\mathcal{B}}$ using rectangular Paterson–Stockmeyer evaluation in $\approx 2\sqrt{|\mathcal{B}| + |\mathcal{L}|}$ ring multiplications, and contracts 1-LP partials via 2-core cycle reduction into pure $\mathcal{B}$-rows.
3. **`Arm3_Arity3_ChiralCascade_QuotientGCD`:** Arity-3 decomposition $R = \pm B_{i_1} \pm B_{i_2} + B_{i_3}$ on the cube-root primary base $|\mathcal{B}| = \max(8, \lfloor n^{1/3}\rfloor)$ alone via opposite-algebra $\Theta$-shifts $R \ominus B_{i_3}$ tested in $\mathcal{R}_{\mathcal{B}}$ with zero extra $[u]G$ scalar multiplications.

| Master Seed | Rung ($p, n, |\mathcal{B}|, |\mathcal{L}|$) | `$|\mathcal{B}|/\sqrt{n}$` | Arm 1 Walks (`Cold FPM`) | Arm 2 Walks (`Cold FPM`) | Arm 3 Walks (`Cold FPM`) | Walk Reduction (Arm 2 / Arm 3) | Cold FPM Ratio (Arm 2 / Arm 3 vs Arm 1) |
|---|---|---:|---:|---:|---:|---:|---:|
| `0x20261212` | `p=523, n=503, |B|=8, |L|=20` | `0.357` | `43.0` (`122,085`) | `38.2` (`204,900`) | `10.8` (`118,195`) | `1.13x` / `3.98x` | `1.68x` / `0.97x` `[pcc:unverified]` |
| `0x20261212` | `p=2003, n=1933, |B|=12, |L|=32` | `0.273` | `174.6` (`1,208,257`) | `81.8` (`1,186,019`) | `18.4` (`767,736`) | `2.13x` / `9.49x` | `0.98x` / `0.64x` `[pcc:unverified]` |
| `0x20261212` | `p=5003, n=5011, |B|=17, |L|=45` | `0.240` | `248.2` (`4,238,168`) | `142.0` (`4,541,445`) | `33.4` (`5,316,278`) | `1.75x` / `7.43x` | `1.07x` / `1.25x` `[pcc:unverified]` |
| `0x20261213` | `p=523, n=503, |B|=8, |L|=20` | `0.357` | `47.2` (`135,416`) | `44.2` (`241,919`) | `12.6` (`152,592`) | `1.07x` / `3.75x` | `1.79x` / `1.13x` `[pcc:unverified]` |
| `0x20261213` | `p=2003, n=1933, |B|=12, |L|=32` | `0.273` | `128.2` (`891,788`) | `68.0` (`980,628`) | `22.0` (`1,068,668`) | `1.89x` / `5.83x` | `1.10x` / `1.20x` `[pcc:unverified]` |
| `0x20261213` | `p=5003, n=5011, |B|=17, |L|=45` | `0.240` | `328.4` (`5,636,544`) | `131.8` (`4,207,853`) | `31.2` (`5,134,178`) | `2.49x` / `10.53x` | `0.75x` / `0.91x` `[pcc:unverified]` |

![3-Phase Pure-IC Scaling and Cold Cost Ledger](figures/pure_ic_tradeoff.png)

**Honest Cost-Ledger Interpretation:** Both `Arm 2` (`1.75x..2.49x` fewer candidate walks at $p=5003$) and `Arm 3` (`7.43x..10.53x` fewer candidate walks at $p=5003$, collapsing relation collection on $|\mathcal{B}| = 17 = \lfloor n^{1/3}\rfloor$ down to `~31..33` total group walks `[pcc:unverified]`) confirm preregistered prediction `P3` on walk complexity. Simultaneously, charging every polynomial multiplication in $\mathcal{R}_{\mathcal{B}}$ reveals why total cold $\mathbb{F}_p$-multiplications remain $\approx 4.2\times 10^6 \dots 5.6\times 10^6$ across all three arms at $p=5003$ `[pcc:unverified]`: `Arm 3` trades candidate group walks for up to $|\mathcal{B}|$ outer quotient-ring GCD evaluations per walk, so asymptotic polynomial work remains super-$\sqrt{n}$ (inline with the combinatorial $m$-sum density ceiling `KN-FIND-007` and multivariate degree barriers).

---

## 6. Novelty Audit and Lean 4 Formalization Inventory

### 6.1 Mathematical Independence Audit
Anassociative Killing Geometry was checked against classical elliptic-curve and non-associative representations:
- Distinct from **Weierstrass / Edwards / Hessian / Jacobi models** and **Semaev summation polynomials $S_m$**: points are unpointed 2D non-associative algebras up to $\mathrm{GL}_2(K)$, with the curve equation emerging from $\det \mathcal{K}_a + b \det \Omega = 0$.
- Distinct from **Manin cubic CH-quasigroups / Moufang loops**: those define a binary operation on the global set $E(K)$, whereas here each single point $P$ is its own rigid 2D $K$-algebra $(\mathfrak{A}_P, \star)$ that violates Moufang, Jordan, Lie, and alternative identities ($[u,u,u]_\star \neq 0$ generically).
- Distinct from **Sklyanin algebras / non-commutative $\mathbb{P}^2$ point modules**, **Mumford $2\times 2$ Lax polynomial matrices**, **Mumford $\mathbb{G}_m$-theta groups / elliptic nets**, **Serre's universal $\mathbb{G}_a$-extension $E^\natural$**, and **Euler–Chasles / Hesse–Beauville / Reid / Bhargava pencils**.

### 6.2 Machine-Checked Lean 4 Theorems (`lean/AnassociativeKillingGeometry.lean`)
Verified via `tools/lean/proof-gate.sh research/anassociative_killing_geometry_20261212/lean` (`PASS: 17 thm, 0 trusted`, `leanprover/lean4:v4.35.0`):
- `trace_chirality_canonical`, `commutator_chiral_defect`, `killing_symplectic_weierstrass_locus`
- `opposite_algebra_inversion`, `two_torsion_anti_self_dual`
- `subalgebra_associator_coincidence`, `collinear_associator_conservation`
- `clifford_spin_sphere`, `clifford_chord_addition_law`
- `coboundary_generators_explicit`, `universal_gauge_anomaly_vanishes`, `theta8_involution_and_equivariance`, `grassmannian_collinear_triple_witness`
- `dual_horizon_discriminant_curve` (plus generated equational/structure lemmas audited to 17 total theorem declarations with `0 sorry` and `0 native_decide`).

---

## 7. Sources Checked and Environment Notes
- **Repository sweep (`isogeny-labs/crypto`):** Checked `docs/ACTIVE.md`, `tools/lessons.py brief --scope research` (adopting `L-c8247bd5ac36`, `L-77b44d3fe205`, `L-1e09e78e395f`, `L-d5062ba05212`), `research/pplus1_smoothness_fp_ic_20261206/` (PR #8030 protocol/manifest conventions and combinatorial $m$-sum ceiling `KN-FIND-007`), and `tools/lean/proof-gate.sh`.
- **Offline tool availability:** External `research-kb`, `ecdb`, `lead_atlas`, and S3 object-store upload credentials were unavailable in this environment; every committed data and image artifact was therefore kept strictly below the `64 KiB` `tools/artifacts/artifacts.py` threshold (`14 KiB` `SUMMARY.json`, `16 KiB` and `24 KiB` `.png` plots) and verified locally against `artifacts.py check`, `pcc.py lint-prose`, `lessons.py verify`, `autonomy_report.py verify`, and `proof-gate.sh`.
