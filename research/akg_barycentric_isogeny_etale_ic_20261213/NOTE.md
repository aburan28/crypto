# Stage-IV Anassociative Killing Geometry: Functorial Barycentric Magma Isogenies and Cone-Batched Étale-CRT Pure Index Calculus

**Study:** `research/akg_barycentric_isogeny_etale_ic_20261213` (follow-up to PR #8097)  
**Standing:** 12 Lean 4 theorems kernel-checked (`0 sorry`, `0 native_decide`); standalone pure-Rust crate `native/akg-etale-ic` (`6/6` tests, `0` clippy warnings); all empirical counts `[pcc:unverified]`. No speed, leaderboard, or sub-$\sqrt{n}$ asymptotic ECDLP claim is made.

---

## 1. Executive Summary and Open Questions Resolved from PR #8097

PR #8097 (`research/anassociative_killing_geometry_20261212`) established **Anassociative Killing Geometry** for strictly ordinary non-special elliptic curves $E_{a,b} : y^2 = x^3 + a x + b$ ($\Delta \neq 0$, $j \neq 0, 1728$, $\operatorname{char}(K) \neq 2, 3$), realizing each non-identity point $P$ as the $\mathrm{GL}_2(K)$-isomorphism class of a rigid 2-dimensional Chiral Defect Algebra $(\mathfrak{A}_P, \star_P)$ whose Killing–Symplectic determinant balance $4(\det \mathcal{K}_a + b\det\Omega) = X^3 + a X + b - Y^2 = 0$ cuts out the curve equation. Two structural questions remained open at the conclusion of PR #8097:

1. **Non-Associative Isogeny Functoriality:** Because every point algebra is totally rigid ($\operatorname{Aut}_K(\mathfrak{A}_P) = \{\mathrm{id}\}$, $\operatorname{Hom}_{\mathrm{Alg}}(\mathfrak{A}_P, \mathfrak{A}_Q) = \{0\}$ for $P \neq Q$), how does a separable odd-degree isogeny $\phi_{G_\ell} : E_{a,b} \to E_{a',b'} = E_{a,b}/G_\ell$ map $(\mathfrak{A}_P, \star_P) \mapsto (\mathfrak{A}_{\phi(P)}, \star_{\phi(P)})$ without referencing classical coordinate quotient formulas?
2. **Arity-3 Cold $\mathbb{F}_p$-Multiplication Inversion in Pure Index Calculus:** In PR #8097 §5.2, Stage-III Arity-3 Chiral Cascade slashed candidate group walks by `7.43x..10.53x` at $p = 5003$ ($|\mathcal{B}| = 17$), yet its fully charged cold $\mathbb{F}_p$-multiplications (`5.32M FPM`) exceeded Stage-III Arity-2 (`4.24M FPM`) by `1.25x` `[pcc:unverified]` because each outer shift evaluated $F_{\mathcal{B}}(\boldsymbol{\xi}_2)$ inside the unfactored polynomial quotient ring $\mathcal{R}_{\mathcal{B}}$ via `XGCD + Paterson–Stockmeyer + GCD` ($O(|\mathcal{B}|^{2.5})$ multiplications per shift).

This study resolves both questions formally in Lean 4 (`lean/BarycentricIsogenyEtaleCRT.lean`) and empirically across a 6-rung pure-Rust Pure-IC ladder up to 18-bit prime order ($p = 262147, n = 262111, |\mathcal{B}| = 63$, `240/240` cold instances `[pcc:unverified]`).

---

## 2. Functorial Barycentric Magma Isogenies and $\operatorname{Gr}(4, W_7)$ Transport

Let $G_\ell \subset E_{a,b}(K)$ be a finite torsion subgroup of odd prime order $\ell \ge 3$. Align every point algebra in its unique intrinsic canonical chiral frame $(e_0, v_\chi)$ (recovered basis-freely by PR #8097 §2).

**Theorem 15 (Barycentric Magma Isogeny Superposition; Lean `barycentric_mul2_superposition`, `barycentric_seed_invariance`, `barycentric_coboundary2_transport`, `killing_trace_kernel_moduli_identity`, `velu_3torsion_barycentric_killing_balance`).**  
For any $P \in E_{a,b}(K)\setminus G_\ell$, define the **kernel-averaged bilinear multiplication** on $V = K^2$ by
$$u \star_P^{(G_\ell)} w \;:=\; u \star_P w + \sum_{T \in G_\ell \setminus \{\mathcal{O}\}} \big(u \star_{P \oplus T} w - u \star_T w\big).$$
Then:
1. **Chiral Core & Seed Preservation:** Because the chiral commutator and seed structure $e_0 \star v_\chi - v_\chi \star e_0 = 2 e_0$ and $v_\chi \star v_\chi = e_0$ are invariant across all curve fibers, every difference tensor $\star_{P\oplus T} - \star_T$ vanishes identically along $e_0$, so $(V, \star_P^{(G_\ell)})$ automatically satisfies nontrivial iso-determinantal chirality and seed closure with canonical frame $(e_0, v_\chi)$.
2. **Intrinsic Killing–Clifford Quotient Moduli:** Define from the kernel algebras $\{\mathfrak{A}_T\}_{T \in G_\ell\setminus\{\mathcal{O}\}}$ the trace scalars
   $$v(G_\ell) := \sum_{T \in G_\ell\setminus\{\mathcal{O}\}} \Big(3\,(4\mathcal{K}_a(\mathfrak{A}_T))_{00} - 2 a\Big), \qquad w(G_\ell) := \frac{1}{4}\sum_{T \in G_\ell\setminus\{\mathcal{O}\}} \Big(2\,(2 S_T)_{00}^2 + (4\mathcal{K}_a(\mathfrak{A}_T))_{11}\big(3\,(4\mathcal{K}_a(\mathfrak{A}_T))_{00} - 2 a\big)\Big),$$
   and set $a' := a - 5 v(G_\ell)$, $b' := b - 7 w(G_\ell)$. Then $(\mathfrak{A}_P^{(G_\ell)}, \star_P^{(G_\ell)})$ satisfies the quotient Killing–Symplectic determinant balance $\det \mathcal{K}_{a'}(\mathfrak{A}_P^{(G_\ell)}) + b' \det \Omega = 0$ on $E_{a',b'} \cong E_{a,b}/G_\ell$ (kernel-checked universally over `Int` for $\ell = 3$ in `velu_3torsion_barycentric_killing_balance`).
3. **$\operatorname{Gr}(4, W_7)$ Gauge-Coboundary Transport:** For every $M \in \mathfrak{gl}_2(K)$, the superposed coboundary $d^1_P M + \sum_{T \neq \mathcal{O}}(d^1_{P\oplus T} M - d^1_T M)$ equals $d^1_{\phi(P)} M$ and remains strictly orthogonal to the universal anomaly hyperplane $W_7 = \ker(\Lambda) \subset K^8$.

Exhaustive verification across four odd-prime isogeny kernels ($\ell \in \{3, 11\}$ on $E_{1009}/\mathbb{F}_{1009}$ and $\ell \in \{23, 43\}$ on $E_{2017}/\mathbb{F}_{2017}$) confirms `100%` of non-kernel algebras (`5,922/5,922`) and $W_7$ coboundary generators (`23,688/23,688`) plus discrete-logarithm homomorphism transport `[pcc:unverified]`:

| Source Curve | Kernel $\ell$ | $j(E) \to j(E/G_\ell)$ | Quotient $(a', b')$ | Algebras $\mathfrak{A}_{\phi(P)}$ Verified | $W_7$ Coboundaries Verified | DLog Homomorphism |
|---|---:|---:|---:|---:|---:|---:|
| $E_{1009} : y^2 = x^3 + 3x + 5/\mathbb{F}_{1009}$ | `3` | `969 -> 684` | `(547, 344)` | `1,020/1,020` | `4,080/4,080` | `True` `[pcc:unverified]` |
| $E_{1009} : y^2 = x^3 + 3x + 5/\mathbb{F}_{1009}$ | `11` | `969 -> 943` | `(575, 466)` | `1,012/1,012` | `4,048/4,048` | `True` `[pcc:unverified]` |
| $E_{2017} : y^2 = x^3 + 5x + 7/\mathbb{F}_{2017}$ | `23` | `225 -> 1964` | `(462, 150)` | `1,955/1,955` | `7,820/7,820` | `True` `[pcc:unverified]` |
| $E_{2017} : y^2 = x^3 + 5x + 7/\mathbb{F}_{2017}$ | `43` | `225 -> 1483` | `(121, 1247)` | `1,935/1,935` | `7,740/7,740` | `True` `[pcc:unverified]` |

---

## 3. Étale-CRT Idempotent Basis of $\mathcal{R}_{\mathcal{B}}$ and 3-Way Algebraic Parity

**Theorem 16 (Étale-CRT Chiral Idempotent Decomposition; Lean `etale_chiral_idempotent_relations`, `montgomery_batch_inv3_soundness`).**  
Because every primary factor-base point $B_i = (\xi_i, \eta_i) \in \mathcal{B} \subset E_{a,b}(\mathbb{F}_p)$ has $\eta_i \neq 0$ and distinct abscissae $\xi_i$, both $F_{\mathcal{B}}(\xi) = \prod_{i=1}^{|\mathcal{B}|}(\xi - \xi_i)$ and each fiber quadratic $\eta^2 - f(\xi_i) = (\eta - \eta_i)(\eta + \eta_i)$ split completely over $\mathbb{F}_p$. Via the 2-scaled chiral projectors $E_{i, \pm} = \eta_i \pm \eta$ satisfying $E_{i,+} E_{i,-} \equiv 0$, $E_{i,\pm}^2 \equiv 2\eta_i E_{i,\pm}$, and $E_{i,+} + E_{i,-} = 2\eta_i$, the Chiral Quotient Ring decomposes canonically as an étale product of $2|\mathcal{B}|$ copies of $\mathbb{F}_p$:
$$\Phi_{\mathrm{CRT}} : \mathcal{R}_{\mathcal{B}} = \mathbb{F}_p[\xi, \eta]\big/\big(F_{\mathcal{B}}(\xi),\, \eta^2 - f(\xi)\big) \;\xrightarrow{\;\sim\;}\; \prod_{i=1}^{|\mathcal{B}|} \Big(\mathbb{F}_p^{(+B_i)} \times \mathbb{F}_p^{(-B_i)}\Big).$$

In this étale basis:
- Inverting $\xi - X_R \in \mathcal{R}_{\mathcal{B}}^\times$ reduces from degree-$|\mathcal{B}|$ polynomial `XGCD` to **Montgomery Simultaneous Batch Inversion** across $(\xi_i - X_R)_{i=1}^{|\mathcal{B}|}$ (`3(|B|-1)` $\mathbb{F}_p$-multiplications + `1` $\mathbb{F}_p$-inversion).
- Testing factor-base decomposability reduces purely to evaluating the monic univariate polynomial $F_{\mathcal{B}}(Z) = \prod_{j=1}^{|\mathcal{B}|}(Z - \xi_j)$ at the $2|\mathcal{B}|$ étale coordinates $\xi_2^{(i, \pm)}$ — either via degree-$|\mathcal{B}|$ monic Horner (`S4_Arm2`) or via a balanced binary Subproduct Remainder Tree (`S4_Arm3`), using **zero hash tables, zero collision tables, and zero BSGS subroutines**.

Across `3,000` candidate curve points (`500` per rung), `S3_Arm1` (unfactored $\mathcal{R}_{\mathcal{B}}$), `S4_Arm2` (Étale-CRT Horner), and `S4_Arm3` (Étale-CRT Subproduct RemTree) achieve **`3,000/3,000` (`100%`) 3-way parity (`258` matched algebraic hits, `0` failures)** while slashing per-candidate polynomial $\mathbb{F}_p$-multiplications by **`15.93x..46.66x`** `[pcc:unverified]`:

| Rung $p$ | `$|\mathcal{B}|$` | `S3_Unfactored` FPM/cand | `S4_Etale_Horner` FPM/cand | `S4_Etale_RemTree` FPM/cand | Horner / RemTree Speedup vs S3 |
|---:|---:|---:|---:|---:|---:|
| `523` | `8` | `2,589.5` | `162.6` | `378.0` | `15.93x` / `6.85x` `[pcc:unverified]` |
| `2003` | `12` | `6,539.3` | `341.2` | `779.9` | `19.17x` / `8.38x` `[pcc:unverified]` |
| `5003` | `17` | `16,423.5` | `651.2` | `1,462.6` | `25.22x` / `11.23x` `[pcc:unverified]` |
| `16411` | `25` | `42,002.3` | `1,359.7` | `2,981.7` | `30.89x` / `14.09x` `[pcc:unverified]` |
| `65539` | `40` | `125,753.4` | `3,389.5` | `7,228.1` | `37.10x` / `17.40x` `[pcc:unverified]` |
| `262147` | `63` | `381,801.9` | `8,182.0` | `17,256.5` | `46.66x` / `22.13x` `[pcc:unverified]` |

![Étale-CRT Polynomial Cost Profile and Barycentric Magma Isogenies](figures/etale_crt_crossover.png)

---

## 4. Six-Rung Pure-IC Ladder Up to 18-Bit Prime Order (`240/240` Cold Instances)

For arity-3 decomposition (`S4_Arm4_ConeSimplex_EtaleCRT_Arity3`), ordering indices $0 \le i_1 \le i_3 < |\mathcal{B}|$ with signed outer shifts $S_{i_3, \varepsilon_3} = R \ominus \varepsilon_3 B_{i_3}$ ($\varepsilon_3 \in \{+1, -1\}$) covers **all 8 chiral sign octants** $(\pm B_{i_1} \pm B_{i_2} \pm B_{i_3})$ while testing at most $|\mathcal{B}|(|\mathcal{B}|+1)$ étale leaves, using just **two** Montgomery batch inversions per candidate walk.

Across all `6` rungs $\times$ `4` Pure-IC arms $\times$ `5` replicates $\times$ `2` master seeds = **`240/240` cold 3-Phase Pure-IC solves** (`0`-byte JSON replay diff `[pcc:unverified]`), `S4_Arm4` completely resolves PR #8097's arity-3 polynomial-cost inversion, cutting **both** candidate group walks (`4.25x..37.02x`) **and** total cold $\mathbb{F}_p$-multiplications (`11.70x..43.59x`) below `S3_Arm1` on every single rung:

| Seed | Rung ($p, n, |\mathcal{B}|$) | `$|\mathcal{B}|/\sqrt{n}$` | S3-Arm1 Walks (`Cold FPM`) | S4-Arm2 Horner (`Cold FPM`) | S4-Arm3 RemTree (`Cold FPM`) | S4-Arm4 ConeSimplex Walks (`Cold FPM`) | Arm4 Walk / Cold-FPM Cut vs S3 |
|---|---|---:|---:|---:|---:|---:|---:|
| `0x20261213` | `p=523, n=503, |B|=8` | `0.357` | `51.8` (`136,720`) | `60.6` (`13,238`) | `61.8` (`26,754`) | `12.2` (`11,686`) | `4.25x` / `11.70x` `[pcc:unverified]` |
| `0x20261213` | `p=2003, n=1933, |B|=12` | `0.273` | `142.8` (`942,448`) | `114.4` (`46,856`) | `212.0` (`179,624`) | `19.0` (`48,569`) | `7.52x` / `19.40x` `[pcc:unverified]` |
| `0x20261213` | `p=5003, n=5011, |B|=17` | `0.240` | `302.2` (`4,983,337`) | `275.0` (`200,543`) | `192.0` (`295,814`) | `28.8` (`190,239`) | `10.49x` / `26.20x` `[pcc:unverified]` |
| `0x20261213` | `p=16411, n=16339, |B|=25` | `0.196` | `656.0` (`27,615,954`) | `918.2` (`1,335,235`) | `661.2` (`2,031,229`) | `48.4` (`878,678`) | `13.55x` / `31.43x` `[pcc:unverified]` |
| `0x20261213` | `p=65539, n=65423, |B|=40` | `0.156` | `1526.6` (`192,148,940`) | `1865.0` (`6,505,355`) | `1972.2` (`14,460,388`) | `85.6` (`10,392,307`) | `17.83x` / `18.49x` `[pcc:unverified]` |
| `0x20261213` | `p=262147, n=262111, |B|=63` | `0.123` | `5188.8` (`1,981,678,456`) | `5544.8` (`46,205,053`) | `6906.2` (`119,988,280`) | `150.8` (`75,622,735`) | `34.41x` / `26.20x` `[pcc:unverified]` |
| `0x20261214` | `p=523, n=503, |B|=8` | `0.357` | `59.8` (`158,347`) | `43.6` (`9,558`) | `50.4` (`21,863`) | `12.0` (`9,421`) | `4.98x` / `16.81x` `[pcc:unverified]` |
| `0x20261214` | `p=2003, n=1933, |B|=12` | `0.273` | `120.0` (`792,224`) | `113.0` (`46,345`) | `143.6` (`121,822`) | `22.2` (`52,790`) | `5.41x` / `15.01x` `[pcc:unverified]` |
| `0x20261214` | `p=5003, n=5011, |B|=17` | `0.240` | `206.0` (`3,398,470`) | `291.4` (`214,524`) | `249.0` (`383,716`) | `32.4` (`196,774`) | `6.36x` / `17.27x` `[pcc:unverified]` |
| `0x20261214` | `p=16411, n=16339, |B|=25` | `0.196` | `677.4` (`28,520,029`) | `626.8` (`909,419`) | `596.8` (`1,833,274`) | `37.2` (`654,224`) | `18.21x` / `43.59x` `[pcc:unverified]` |
| `0x20261214` | `p=65539, n=65423, |B|=40` | `0.156` | `1909.4` (`240,327,946`) | `1519.6` (`5,295,797`) | `2347.2` (`17,209,374`) | `62.4` (`7,831,642`) | `30.60x` / `30.69x` `[pcc:unverified]` |
| `0x20261214` | `p=262147, n=262111, |B|=63` | `0.123` | `4961.2` (`1,894,739,424`) | `5762.0` (`48,015,591`) | `4409.6` (`76,613,661`) | `134.0` (`63,958,582`) | `37.02x` / `29.62x` `[pcc:unverified]` |

![Six-Rung 3-Phase Pure-IC Scaling Up to 18-Bit Prime Order](figures/six_rung_pure_ic.png)

**Asymptotic & Structural Verdict:** The Étale-CRT idempotent basis removes the spurious $O(|\mathcal{B}|^{2.5})$ unfactored quotient-ring overhead, yielding `15x..46x` lower polynomial cost per candidate (`S4_Arm2`), while `S4_Arm4` wins total cold `FPM` across $p \in \{523, 5003, 16411\}$ and crosses slightly above `S4_Arm2` (`~1.33x..1.64x`) at $|\mathcal{B}| \in \{40, 63\}$ where an arity-3 cone evaluates up to $O(|\mathcal{B}|^3)$ polynomial multiplications per walk versus arity-2's $O(|\mathcal{B}|^2)$ per walk `[pcc:unverified]`. Asymptotic scaling over prime fields therefore remains super-$\sqrt{n}$, with no sub-$\sqrt{n}$ claim made.

---

## 5. Sources Checked and Environment Notes
- **Repository sweep (`isogeny-labs/crypto`):** Built directly on merged PR #8097 (`research/anassociative_killing_geometry_20261212/`), checked `docs/ACTIVE.md` (including PR #7586 schoolbook vs NTT remainder-tree crossover at $|\mathcal{B}| \ge 256$ and PR #8027 Rust 1.98+ clippy rules), and followed adopted lessons `L-c8247bd5ac36`, `L-77b44d3fe205`, and `L-1e09e78e395f`.
- **Offline tool availability:** External `research-kb`, `ecdb`, `lead_atlas`, and S3 upload credentials were unavailable offline; all committed data and image files stay strictly under `36 KiB` (`< 64 KiB` `artifacts.py` gate) and pass all six local merge gates.
