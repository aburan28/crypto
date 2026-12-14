# Stage-V Anassociative Killing Geometry: Global Enveloping Simplicity, Dual Barycentric Magma Isogeny Composition, 2-Prime NTT Remainder Trees, and 22-Bit Sparse Wiedemann Pure Index Calculus

**Study:** `research/akg_s5_dual_isogeny_ntt_wiedemann_20261213` (follow-up to PR #8097 and PR #8099)  
**Standing:** 9 Lean 4 theorems kernel-checked (`0 sorry`, `0 native_decide`); standalone pure-Rust crate `native/akg-s5-ntt-wiedemann` (`7/7` tests, `0` clippy warnings); all empirical counts `[pcc:unverified]`. No speed, leaderboard, or sub-$\sqrt{n}$ asymptotic ECDLP claim is made.

---

## 1. Executive Summary and Open Problems Resolved from PR #8097 & PR #8099

PR #8097 (`research/anassociative_killing_geometry_20261212`) and PR #8099 (`research/akg_barycentric_isogeny_etale_ic_20261213`) established **Anassociative Killing Geometry** for strictly ordinary non-special elliptic curves $E_{a,b} : y^2 = x^3 + a x + b$ ($\Delta \neq 0$, $j \neq 0, 1728$, $\operatorname{char}(K) \neq 2, 3$), associating to each non-identity point $P$ a rigid 2-dimensional Chiral Defect Algebra $(\mathfrak{A}_P, \star_P)$ and proving that separable odd-degree isogenies lift to affine **Barycentric Magma Superpositions** while the Chiral Quotient Ring $\mathcal{R}_{\mathcal{B}}$ splits into an étale product of $2|\mathcal{B}|$ chiral idempotent fibers. Three structural and algorithmic questions remained open at the end of PR #8099:

1. **Global Enveloping Simplicity & Dual Magma Isogeny Composition:** Does the multiplication enveloping algebra $\operatorname{Env}(\mathfrak{A}_P) \subset \operatorname{End}_K(\mathfrak{A}_P)$ equal the full matrix algebra $\mathfrak{gl}_2(K)$ — forcing scalar centroid $\Gamma(\mathfrak{A}_P) = K \cdot I_2$ and complete simplicity (no nontrivial two-sided ideals) — for **every** $P \in E_{a,b}(K)\setminus\{\mathcal{O}\}$, including the degenerate fiber $X = 0$ where $\{L_2(e_0), R_2(e_0), L_2(v_\chi), R_2(v_\chi)\}$ drops rank from $4$ to $3$? Furthermore, does composing two pure affine Barycentric Magma Superpositions $\widehat{\phi}_{\widehat{G}_\ell} \circ \phi_{G_\ell}$ along an odd-prime kernel $G_\ell$ and its dual kernel $\widehat{G}_\ell \subset E_{a',b'}[\ell]$ recover the multiplication-by-$\ell$ point algebra $\mathfrak{A}_{[\ell]P}$ up to homogeneous weight-6 Killing–Symplectic scaling?
2. **Closing Stage-IV's Subproduct Remainder-Tree Constant Factor (`PROTOCOL_ERRATA.md` of PR #8099):** In PR #8099, `S4_Arm3_EtaleCRT_RemTree` used schoolbook polynomial arithmetic inside its binary subproduct tree, running `~2.11x` slower than Monic Horner at $|\mathcal{B}| = 63$. What is the exact crossover degree $|\mathcal{B}|$ once schoolbook tree arithmetic is replaced by a **64-bit 2-Prime NTT + Cyclic Hensel/Newton-Reciprocal Chunked Remainder Tree** under full `1 mul = 1 fmul` accounting?
3. **22-Bit Prime-Order Scaling via Sparse Scalar Wiedemann & Truncated Chiral Cones:** Beyond 18-bit prime order ($|\mathcal{B}| = 63$), dense $O(|\mathcal{B}|^3)$ Gaussian elimination over $\mathbb{Z}/n\mathbb{Z}$ and full-$|\mathcal{B}|$ arity-3 cone scans ($O(|\mathcal{B}|^3)$ leaves/walk) become bottlenecked. Can **Cayley–Hamilton Sparse Scalar Wiedemann** ($O(|\mathcal{B}|^2)$ $\mathbb{Z}/n\mathbb{Z}$-multiplications per Krylov pass) and **Truncated Width-$K_*$ Chiral Cones** ($K_* = \min(6, \lceil \sqrt{|\mathcal{B}|}/2 \rceil)$) extend cold 3-Phase Pure Index Calculus cleanly across a 6-rung high-field ladder up to 22-bit prime order ($p = 4194319, n = 4194599, |\mathcal{B}| = 161$)?

Stage V resolves all three questions formally in Lean 4 (`lean/EnvelopingSimplicityDualIsogeny.lean`, 9 theorems, `0 sorry`) and empirically in `native/akg-s5-ntt-wiedemann` (`108/108` cold 22-bit Pure-IC solves, `0`-byte replay diff `[pcc:unverified]`).

---

## 2. Global Enveloping Simplicity, Intrinsic Doubling, and Dual Barycentric Magma Isogeny Composition

Work in the intrinsic 2-scaled canonical chiral frame $(e_0, v_\chi)$ of $(\mathfrak{A}_P, \star_P^{(2)})$ over any ordinary non-special curve $E_{a,b}$ ($a \neq 0, b \neq 0, \Delta \neq 0$):
$$L_2(e_0) = \begin{pmatrix} 0 & 2 \\ Y & X \end{pmatrix}, \quad R_2(e_0) = \begin{pmatrix} 0 & -2 \\ Y & X \end{pmatrix}, \quad L_2(v_\chi) = \begin{pmatrix} -2 & 2 \\ X & 0 \end{pmatrix}, \quad R_2(v_\chi) = \begin{pmatrix} 2 & 2 \\ X & 0 \end{pmatrix}.$$

**Theorem 17 (Global Enveloping Simplicity $\operatorname{Env}(\mathfrak{A}_P) = \mathfrak{gl}_2(K)$ & Centroid Rigidity; Lean `enveloping_linear_generators_explicit`, `enveloping_4x4_determinant_16X2`, `enveloping_X0_quadratic_completion`, `centroid_scalar_rigidity`).**
1. **Generic Linear Generation ($X \neq 0$):** The $4 \times 4$ matrix flattening $(R_2(v_\chi), L_2(v_\chi), L_2(e_0), R_2(e_0))$ in the standard basis $(E_{00}, E_{01}, E_{10}, E_{11})$ has determinant **$-16 X^2$**, recovering $(4 E_{00}, 4 E_{01}, 2 X E_{10}, 2 X^2 E_{11})$ directly as linear combinations of $\{L_2(e_0), R_2(e_0), L_2(v_\chi), R_2(v_\chi)\}$ whenever $X \neq 0$.
2. **Quadratic Completion on the Degenerate $X = 0$ Fiber ($b \neq 0$):** When $X = 0$, the non-speciality invariant $j \neq 1728 \implies b \neq 0$ forces $Y^2 = b \neq 0$ ($Y \neq 0$). Linear spans recover $R_2(v_\chi) - L_2(v_\chi) = 4 E_{00}$, $L_2(e_0) - R_2(e_0) = 4 E_{01}$, and $L_2(e_0) + R_2(e_0) = 2 Y E_{10}$, while the quadratic enveloping product completes $E_{11}$:
   $$\big(L_2(e_0) + R_2(e_0)\big)\big(L_2(e_0) - R_2(e_0)\big) = \begin{pmatrix} 0 & 0 \\ 2 Y & 0 \end{pmatrix}\begin{pmatrix} 0 & 4 \\ 0 & 0 \end{pmatrix} = \begin{pmatrix} 0 & 0 \\ 0 & 8 Y \end{pmatrix} = 8 Y E_{11}.$$
3. **Universal Scalar Centroid & Simplicity:** Because $\operatorname{Env}(\mathfrak{A}_P) = \mathfrak{gl}_2(K)$ for all $P \neq \mathcal{O}$, any endomorphism $C \in \Gamma(\mathfrak{A}_P)$ commuting with all $L_2(u), R_2(u)$ satisfies $4 C_{01} = 4 C_{10} = 4(C_{00} - C_{11}) = 0$ (`centroid_scalar_rigidity`), forcing $\Gamma(\mathfrak{A}_P) = K \cdot I_2$ and complete algebra simplicity (zero proper nonzero two-sided ideals).

**Theorem 18 (Intrinsic Killing–Clifford Doubling & Weight-6 Dual Barycentric Magma Isogeny Composition; Lean `intrinsic_killing_clifford_doubling_balance`, `dual_isogeny_modulus_scaling_invariance`).**
1. **Intrinsic Tangent Doubling $\mathfrak{D}_2(\mathfrak{A}_P) = \mathfrak{A}_{[2]P}$:** Setting $m := 3(4\mathcal{K}_a)_{00} - 2 a = 3 X^2 + a$ and $s := (2 S_P)_{00} = 2 Y$, the homogeneous doubled invariants $(X_{2, s^2}, Y_{2, s^3}) = (m^2 - 2 X s^2,\, m(X s^2 - X_{2, s^2}) - Y s^3)$ satisfy $\det(4\mathcal{K}_{s^4 a}(X_{2,s^2}, Y_{2,s^3})) + 4 s^6 b \det \Omega = 0$ universally over `Int`.
2. **Dual Barycentric Magma Isogeny Composition $\widehat{\phi}_{\widehat{G}_\ell} \circ \phi_{G_\ell} = [\ell]$:** Applying Stage-IV's affine Barycentric Magma Superposition first along $G_\ell \subset E_{a,b}[\ell]$ (producing $(a', b')$ on $E/G_\ell$) and then along the dual kernel $\widehat{G}_\ell = \phi_{G_\ell}(E[\ell]) \subset E_{a',b'}[\ell]$ produces $(a'', b'') = (\ell^4 a, \ell^6 b)$ and superposed invariants $(X'', Y'') = (\ell^2 X_{[\ell]P}, \ell^3 Y_{[\ell]P})$, satisfying the exact weight-6 homogeneous Killing–Symplectic identity:
   $$\det\big(4\mathcal{K}_{\ell^4 a}(X'', Y'')\big) + 4 \ell^6 b \det \Omega = \ell^6 \Big(\det\big(4\mathcal{K}_a(X_{[\ell]P}, Y_{[\ell]P})\big) + 4 b \det \Omega\Big) = 0.$$

Exhaustive verification on $E_{1009}^{(1,18)} : y^2 = x^3 + x + 18/\mathbb{F}_{1009}$ ($j = 117 \notin \{0, 1728\}$, $\#E(\mathbb{F}_{1009}) = 1044$, full $\mathbb{F}_{1009}$-rational $E[3] \cong (\mathbb{Z}/3\mathbb{Z})^2$ with $4$ distinct cyclic order-3 subgroups) confirms **`1,043/1,043` simple algebras** (including `2/2` on $X = 0$), **`1,042` Killing–Clifford doublings**, and **`4,140/4,140` dual Barycentric Magma Isogeny `[3]` compositions** (`0` failures) `[pcc:unverified]`.

---

## 3. 2-Prime 64-Bit NTT + Cyclic Newton-Reciprocal Chunked Remainder Tree

**Theorem 19 (Quadratic Hensel/Newton Power-Series Reciprocal & Exact 2-Prime CRT Lift; Lean `hensel_newton_reciprocal_quadratic_convergence`, `two_prime_crt_reconstruction_soundness`).**
1. Over any commutative ring, $g_1 = g_0(2 - f g_0)$ satisfies $1 - f g_1 = (1 - f g_0)^2$, doubling power-series precision modulo $Z^{2^k}$ at each step. Exploiting $f_{2L} g_0 = 1 + Z^L h + Z^{2L} w$ ($\deg w \le L - 2$), reducing modulo $Z^{2L} - 1$ isolates $h$ in indices $[L, 2L)$ with zero wraparound while reusing $\operatorname{NTT}_{2L}(g_0)$ for $(g_0 h) \bmod Z^L$.
2. Using the 64-bit NTT-friendly primes $P_1 = 998244353 = 119 \cdot 2^{23} + 1$ and $P_2 = 1004535809 = 479 \cdot 2^{21} + 1$ (primitive root $g = 3$, $P_1 P_2 \approx 1.0028 \times 10^{18}$), every cyclic convolution sum of length $N \le 2048$ over $\mathbb{F}_p$ ($p = 4194319$) satisfies $0 \le c_k \le N(p-1)^2 \approx 3.60 \times 10^{16} \ll P_1 P_2$, so 2-prime Garner/CRT reconstructs exact integer coefficients before reducing modulo $p$.
3. Moreover, monic subproduct nodes $A(Z) = Z^{d_A} + \tilde{A}(Z)$ and $B(Z) = Z^{d_B} + \tilde{B}(Z)$ multiply via $\tilde{A}\tilde{B}$ at exact power-of-two NTT size $d_A + d_B$, and monic remainder recovery $R(Z) = A(Z) - Q(Z)B(Z)$ ($\deg R < d_B$) folds directly into $\mathbb{F}_p[Z]/(Z^{n_{\mathrm{rem}}} - 1)$ at $n_{\mathrm{rem}} = 2^{\lceil \log_2 d_B \rceil}$.

Across $|\mathcal{B}| \in \{32, 64, 128, 256, 512, 1024\}$ ($M = 2|\mathcal{B}|$, **`4,032/4,032` query leaves verified in 3-way parity with `0` mismatches** over $\mathbb{F}_{4194319}$ `[pcc:unverified]`), charging **every** NTT butterfly, twiddle setup, inverse-NTT scaling, and 2-prime CRT lift multiplication (`1 mul = 1 fmul`) locates the exact crossover at $|\mathcal{B}| = 1024$:

| `$|\mathcal{B}|$` | Query Batch $M$ | Monic Horner FPM/leaf | Schoolbook RemTree FPM/leaf | 2-Prime NTT+Newton RemTree FPM/leaf | NTT Speedup vs Schoolbook / Horner |
|---:|---:|---:|---:|---:|---:|
| `32` | `64` | `32.0` | `44.4` | `44.4` | `1.00x` / `0.72x` `[pcc:unverified]` |
| `64` | `128` | `64.0` | `85.5` | `85.5` | `1.00x` / `0.75x` `[pcc:unverified]` |
| `128` | `256` | `128.0` | `166.5` | `333.2` | `0.50x` / `0.38x` `[pcc:unverified]` |
| `256` | `512` | `256.0` | `327.5` | `505.5` | `0.65x` / `0.51x` `[pcc:unverified]` |
| `512` | `1024` | `512.0` | `648.5` | `706.6` | `0.92x` / `0.72x` `[pcc:unverified]` |
| `1024` | `2048` | `1,024.0` | `1,289.5` | **`933.2`** | **`1.38x`** / **`1.10x`** `[pcc:unverified]` |

![2-Prime NTT + Newton-Reciprocal Remainder-Tree Crossover and Dual Magma Isogeny Verification](figures/ntt2_crossover_and_dual_isogeny.png)

---

## 4. Six-Rung 22-Bit Prime-Order Pure-IC Benchmark (`108/108` Cold Instances)

**Theorem 20 (Inhomogeneous Scalar Wiedemann Minimal-Polynomial Certificate; Lean `wiedemann_minimal_polynomial_solution_certificate`).**  
For an overdetermined weight-$\le 3$ relation system $M \boldsymbol{\ell} \equiv \mathbf{u} \pmod n$ ($n$ prime), choose nonzero random diagonal preconditioner $D \in (\mathbb{Z}/n\mathbb{Z})^{m \times m}$ and projection $\mathbf{w} \in (\mathbb{Z}/n\mathbb{Z})^{|\mathcal{B}|}$, and set $A := M^T D M$, $\mathbf{b} := M^T D \mathbf{u}$. When Berlekamp–Massey on $s_k = \langle \mathbf{w}, A^k \mathbf{b}\rangle \bmod n$ ($0 \le k < 2|\mathcal{B}|+2$) yields recurrence polynomial $C(Z) = 1 + c_1 Z + \dots + c_L Z^L$ of full degree $L = |\mathcal{B}|$ with $c_{|\mathcal{B}|} \not\equiv 0 \pmod n$, Cayley–Hamilton forces $\min\mathrm{poly}_A = \chi_A$ and $\det(M^T D M) = (-1)^{|\mathcal{B}|} c_{|\mathcal{B}|} \not\equiv 0 \pmod n$, and
$$\boldsymbol{\ell} := -c_{|\mathcal{B}|}^{-1} \sum_{j=0}^{|\mathcal{B}|-1} c_j A^{|\mathcal{B}| - 1 - j} \mathbf{b} \pmod n$$
recovers the unique factor-base logarithm vector in $O(|\mathcal{B}|^2)$ sparse matrix–vector operations (`0` dense fill-in).

Combining Sparse Scalar Wiedemann with **Truncated Chiral Cones** ($K_* = \min(6, \lceil \sqrt{|\mathcal{B}|}/2 \rceil)$ outer shifts batched into two Montgomery inversions per walk) across `6` prime-order rungs ($p \in \{5003..4194319\}$, $|\mathcal{B}|/\sqrt{n} \in [0.0786, 0.2402] < 0.50$) $\times$ `3` arms $\times$ `3` replicates $\times$ `2` master seeds yields **`108/108` cold 3-Phase Pure-IC solves** (`0`-byte JSON replay diff `[pcc:unverified]`):

| Seed | Rung ($p, n, |\mathcal{B}|$) | `$|\mathcal{B}|/\sqrt{n}$` | S4-Frozen Walks (`Cold FPM` / `LA Muls`) | S5-Wiedemann Walks (`Cold FPM` / `LA Muls`) | S5-TruncCone Walks (`Cold FPM` / `LA Muls`) | LA Cut / Walk Cut |
|---|---|---:|---:|---:|---:|---:|
| `primary` | `p=5003, n=5011, |B|=17` | `0.2402` | `295.0` (`213,647` / `4,374`) | `304.7` (`221,164` / `3,384`) | `71.3` (`237,710` / `4,124`) | `1.29x` / `4.14x` `[pcc:unverified]` |
| `primary` | `p=16411, n=16339, |B|=25` | `0.1956` | `446.3` (`640,405` / `7,377`) | `743.3` (`1,087,523` / `6,569`) | `123.0` (`948,774` / `7,251`) | `1.12x` / `3.63x` `[pcc:unverified]` |
| `primary` | `p=65539, n=65423, |B|=40` | `0.1564` | `1,555.3` (`5,403,657` / `23,354`) | `1,413.0` (`4,912,098` / `38,568`) | `189.3` (`4,545,379` / `18,802`) | `0.61x` / `8.21x` `[pcc:unverified]` |
| `primary` | `p=262147, n=262111, |B|=63` | `0.1231` | `6,998.7` (`58,311,452` / `119,548`) | `5,872.3` (`48,988,246` / `52,331`) | `576.7` (`37,537,334` / `46,377`) | `2.28x` / `12.14x` `[pcc:unverified]` |
| `primary` | `p=1048583, n=1048799, |B|=101` | `0.0986` | `12,642.3` (`265,307,471` / `246,103`) | `11,563.7` (`242,281,064` / `632,881`) | `1,110.0` (`260,805,786` / `129,838`) | `0.39x` / `11.39x` `[pcc:unverified]` |
| `primary` | `p=4194319, n=4194599, |B|=161` | `0.0786` | `35,637.3` (`1,877,172,372` / `794,364`) | `34,674.7` (`1,825,603,970` / `353,694`) | `3,594.0` (`2,254,674,087` / `381,762`) | **`2.25x`** / **`9.92x`** `[pcc:unverified]` |
| `aa_replicate` | `p=5003, n=5011, |B|=17` | `0.2402` | `319.0` (`232,392` / `3,942`) | `305.3` (`221,797` / `3,314`) | `58.0` (`199,547` / `5,660`) | `1.19x` / `5.50x` `[pcc:unverified]` |
| `aa_replicate` | `p=16411, n=16339, |B|=25` | `0.1956` | `758.0` (`1,097,347` / `12,817`) | `844.0` (`1,220,970` / `13,039`) | `145.7` (`1,145,617` / `7,959`) | `0.98x` / `5.20x` `[pcc:unverified]` |
| `aa_replicate` | `p=65539, n=65423, |B|=40` | `0.1564` | `1,601.3` (`5,542,833` / `31,751`) | `1,176.0` (`4,071,779` / `38,554`) | `234.3` (`5,879,607` / `42,233`) | `0.82x` / `6.83x` `[pcc:unverified]` |
| `aa_replicate` | `p=262147, n=262111, |B|=63` | `0.1231` | `4,469.0` (`37,226,907` / `89,830`) | `4,397.3` (`36,624,137` / `136,848`) | `582.3` (`37,930,130` / `46,945`) | `0.66x` / `7.67x` `[pcc:unverified]` |
| `aa_replicate` | `p=1048583, n=1048799, |B|=101` | `0.0986` | `13,193.3` (`276,768,495` / `255,238`) | `14,814.0` (`310,598,042` / `139,669`) | `1,245.3` (`295,877,423` / `325,411`) | `1.83x` / `10.59x` `[pcc:unverified]` |
| `aa_replicate` | `p=4194319, n=4194599, |B|=161` | `0.0786` | `37,358.0` (`1,968,329,004` / `916,781`) | `31,885.3` (`1,679,573,436` / `327,395`) | `3,632.3` (`2,274,371,506` / `395,313`) | **`2.80x`** / **`10.29x`** `[pcc:unverified]` |

![Stage-V 3-Phase Pure Index Calculus Scaling Up to 22-Bit Prime Order](figures/high_field_22b_wiedemann_ic.png)

**Asymptotic & Structural Verdict:**
- Truncated width-$K_*$ chiral cones (`S5-TruncCone`) keep total cold $\mathbb{F}_p$-multiplications within **`0.64x..1.20x`** of Arity-2 all the way to 22-bit prime order (`2.25B` vs `1.88B..1.97B FPM` at $|\mathcal{B}| = 161$, whereas an untruncated $|\mathcal{B}|$-wide cone would cost $\sim 27\times$ more leaves per walk) while cutting candidate group walks by **`9.92x..10.29x`** at 22-bit (`3.63x..12.14x` across all 12 seed-rung cells) `[pcc:unverified]`.
- Sparse Scalar Wiedemann cuts Phase-2 $\mathbb{Z}/n\mathbb{Z}$-multiplications on both seeds at 22-bit ($|\mathcal{B}| = 161$) by **`2.25x..2.80x`** (`2.08x..2.32x` on `S5-TruncCone`), with the `~2x` constant-factor gap against the preregistered `5x` threshold analyzed in `PROTOCOL_ERRATA.md` (zero-skipping sparse pivots in `S4-Frozen` plus pre-connectivity rejected Krylov checks; coupling 2-core connected-component prefiltering before launching Krylov is the natural Stage-VI refinement).
- Prime-field Pure-IC scaling remains super-$\sqrt{n}$ as expected, and no speed or sub-$\sqrt{n}$ ECDLP claim is made.

---

## 5. Sources Checked and Environment Notes
- **Repository sweep (`isogeny-labs/crypto`):** Built directly on merged PR #8097 (`research/anassociative_killing_geometry_20261212/`) and PR #8099 (`research/akg_barycentric_isogeny_etale_ic_20261213/`), checked `docs/ACTIVE.md` and adopted lessons `L-c8247bd5ac36`, `L-77b44d3fe205`, and `L-1e09e78e395f`.
- **Offline tool availability:** External `research-kb`, `ecdb`, `lead_atlas`, and S3 upload credentials were unavailable offline; all committed data and PNG figure files stay strictly under `25 KiB` (`< 64 KiB` `artifacts.py` gate) and pass all six local CI merge gates.
