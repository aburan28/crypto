# Round-2 Pure-IC Genus-4 (`g = 4`) Point-Splitting & HECDLP Protocol

## 1. Scope & Non-Special Curve Admission Rules

This study evaluates strictly pure Index Calculus (IC) point-splitting, relation-collection, cover-correspondence, and sparse linear-algebra algorithms on general, ordinary, non-special Genus-4 hyperelliptic curves $C_4 : y^2 = f_9(x)$ over prime fields $\mathbb{F}_p$ in standalone zero-dependency pure Rust (`edition = "2021"`). [pcc:unverified]

Every curve instance and subgroup challenge is programmatically gated before execution by `Curve4::new_general_ordinary`, `validate_nonspecial_depressed_cubic`, and `validate_subgroup_order_nonspecial`:
1. **Strictly general asymmetric nonics (`Aut(C_4) = {+-1}`)**: Monic squarefree $f_9(x) \in \mathbb{F}_p[x]$ ($\gcd(f_9, f_9') = 1$) requiring $\ge 4$ non-zero interior coefficients of mixed parity, programmatically rejecting isotrivial $y^2 = x^9 + a$, semi-isotrivial $y^2 = x^9 + a x + b$, shifted depressed isotrivial $(x - s)^9 + a(x - s) + b$, and odd-symmetric $x \mapsto -x$ families.
2. **Non-special cubic cover invariant (`j != 0, 1728`)**: Every depressed cubic $h(x) = x^3 + a x + b$ used in the Recillas-Smith $\Phi_4$ trigonal-tetragonal correspondence asserts $a \not\equiv 0 \pmod p$, $b \not\equiv 0 \pmod p$, $4a^3 + 27b^2 \not\equiv 0 \pmod p$, and $j(E_h) = 1728 \cdot \frac{4a^3}{4a^3 + 27b^2} \not\equiv 0, 1728 \pmod p$.
3. **Ordinary Jacobian & non-degenerate prime subgroup**: The $4 \times 4$ Hasse-Witt / Cartier-Manin matrix $M_{i,j} = [x^{i p - j}] f_9(x)^{(p-1)/2} \pmod p$ must have full rank $4$ ($\det(M_p) \not\equiv 0 \pmod p$), $\#\operatorname{Jac}(C_4)(\mathbb{F}_p) \neq p^4$, prime subgroup order $r \neq p$ ($p \nmid r$), embedding degree $k > 12$ ($p^k \not\equiv 1 \pmod r$ for $1 \le k \le 12$), and sub-square-root factor-base ratio $|\mathcal{B}| / \sqrt{r} < 0.5$.
4. **Pure Index Calculus exclusivity**: Zero non-index-calculus group-walk collision, stride-table, or subgroup-decomposition methods appear anywhere in `src/` (including for Jacobian order counting or empirical baselines); all comparisons are strictly IC-vs-IC against frozen Round-1 Pure-IC baselines, with generic $\sqrt{r}$ group-step magnitudes quoted analytically only for reference.

## 2. Prior-Art Anchors & KB Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Gaudry / Enge-Gaudry / Diem factor-base smoothness, double-large-prime (`2LP`) graph cycle formation, and $\mathbb{Z}$-lattice index relations on hyperelliptic and plane algebraic curves.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Hyperelliptic index calculus with endomorphisms (explaining why special cyclic automorphisms from Round 1 `crypto#6926` are excluded here to isolate general ordinary curve performance).
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao polynomial-decomposition fall-degree bounds and residual norm degree reduction.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Poincaré complete reducibility and abelian-variety cover embedding floors.
- `source:2d3669196affd19d5c651097061df1a6`: Genus-3/4 Recillas-Smith trigonal-tetragonal $(2^g)$-correspondences onto low-degree plane models ($d(4) = 5$ plane quintics).

## 3. Experimental Arms (Frozen Round-1 Baselines vs Round-2 Leads)

All arms implement a coordinate-only interface receiving `(curve, d1, d2, r_opt, seed)` (with zero access to the secret scalar $d \in [2, r - 2]$) and verify $[d_{\text{hat}}] D_1 = D_2$ on $\operatorname{Jac}(C_4)(\mathbb{F}_p)$ under exact counted field operations (`FPM = fmul + fsqr + 10 * finv`, decomposed into cold `setup_ops`, `relation_ops`, `la_ops`, and `verify_ops`):

- **Frozen Round-1 Pure-IC Baselines**:
  - `Frozen-R1-Cantor-IC`: Sequential Cantor walk + Pellet-Stickelberger $\chi(\Delta_u) = +1$ + Frobenius $x^p \bmod u$ + Cantor-Zassenhaus splitting + `0LP/1LP/2LP` BFS spanning-tree GTTD + Sparse Wiedemann.
  - `Frozen-R1-Ferrari-Quad1LP-IC`: `W = 32` batched-inversion Cantor walk + deterministic Zero-CZ Euler-Ferrari quartic splitting + `(1,1,2)` `Quad-1LP` irreducible-quadratic large primes + raw uncontracted 2-core (`D_cap = 0`) Sparse Wiedemann.
  - `Frozen-R1-OddPencilSieve-IC`: Fresh 4-point Lagrange + degree-4/3 Horner + per-line batch-inversion quintic-residual pencil sieve $R_t(x) = (f_9(x) - (v(x) + t u(x))^2) / u(x)$ (`0LP + 1LP + 2LP`) + BFS spanning-tree GTTD.
- **Round-2 Pure-IC Leads**:
  - **Lead R2-L1 (`R2-L1-SplitEvenPade-IC`)**: Birational transformation at a rational non-Weierstrass anchor $P_0 = (x_0, y_0)$ to the balanced split even model $Y^2 = F_{10}(X)$ ($\infty_\pm \in C_{\text{even}}(\mathbb{F}_p)$), truncated series $Y_\infty(X) = X^5 + \eta_4 X^4 + \dots + \eta_0$ ($\deg(F_{10} - Y_\infty^2) \le 4$), Half-GCD Padé approximants $r_k(X) \equiv B_k(X)(v_{\text{ev}}(X) - Y_\infty(X)) \pmod{u_{\text{ev}}(X)}$ ($k \in \{2, 1, 0\}$, $\deg B_k = k, \deg r_k \le 3 - k$) producing degree-$\le 4$ residual norms $R_{\text{Padé}}(X)$, and explicit regulator tracking via 1 dedicated sparse column $D_\infty = [\infty_+] - [\infty_-] = 2[P_0 - \infty_{\text{odd}}]$.
  - **Lead R2-L2 (`R2-L2-BernsteinRemTree-IC`)**: Precomputed factor-base subproduct tree $T_{\mathcal{B}}$ ($P_{\mathcal{B}}(x) = \prod_{x_c \in \mathcal{B}}(x - x_c)$) propagated down binary candidate subproduct trees $T_{\mathcal{U}}$ of batch size $M \in \{1, 4, 8, 16, 32, 64\}$, classifying `0LP`, `Deg1-1LP`, `Deg1-2LP`, and `Quad-1LP` from $g_j = \gcd(P_{\mathcal{B}} \bmod u_j, u_j)$ and $c_j = u_j / g_j$ with zero per-candidate $x^p \bmod u_j$ and zero Cantor-Zassenhaus loops.
  - **Lead R2-L3a (`R2-L3a-GrayCodeSieve-Dcap3-IC`)**: Rank-1 Gray-code sliding-window quintic-residual sieve fixing 3-point base blocks $(u_3, v_3)$ with $\tau_{\pm, c} = (\pm y_c - v_3(x_c)) u_3(x_c)^{-1}$ and stepping 4th points via $t_\pm = (\tau_{\pm, c} - s_m)(x_c - x_d)^{-1}$ (`2 fmul`/point using precomputed factor-base difference inverses, plus intra-block curve-root skip masks) paired with `D_cap = 3` bounded-degree 2-core Wiedemann.
  - **Lead R2-L3b (`R2-L3b-Phi4-PlaneQuintic-IC`)**: General asymmetric non-isotrivial Recillas-Smith $\Phi_4$ `(2^4)`-correspondence from $C_4$ (built over non-special depressed cubics $h(x) = x^3 + a x + b$ with $j(h) \not\equiv 0, 1728 \pmod p$) onto a Brill-Noether certified plane quintic $D'_4 : G_5(X_0, X_1, X_2) = 0$ (`d(4) = 5`, `quartic_rank == 15`, `quintic_rank == 20`), evaluated via Diem point-pencil `0LP + 1LP + 2LP` Vieta line sections and 8-point homomorphic divisor pushforward. [pcc:unverified]
  - **Lead R2-L4a (`Bounded-2Core-Dcap`)**: Real `Jac(C_4)` 2-core LP graph contraction sweep across `SpanningTree` and `D_cap in {0, 2, 3, 4}` subject to merged row-weight cap $\le 28$.
  - **Lead R2-L4b (`R2-L4b-OrderFree-CRT-IC`)**: Order-free coordinate-only HECDLP (`r_opt = None`) extracting division-free $\pm 1$ integer cycles over $\mathbb{Z}$ (`IntCycleExtractor`) and reconstructing exact sublattice determinants via Multi-Prime CRT (`30`-bit auxiliary primes + Garner mixed-radix + Stein `BigUint::gcd`) to discover $r = \operatorname{ord}(D_1)$ before modular `D_cap = 3` Sparse Wiedemann recovery.

## 4. Ladder Rungs & Controls

1. **Native General Ordinary 5-Rung Ladder**: $p \in \{53, 83, 131, 251, 509\}$ ($r$ from $1{,}012{,}771$ to $4{,}111{,}923{,}353$), $5$ deterministic seeds per rung ($25$ trials per arm, $175$ native trials total). [pcc:unverified]
2. **Recillas-Smith $\Phi_4$ Plane-Quintic 4-Rung Ladder**: $p \in \{131, 181, 251, 331\}$ (above the Chebotarev plane-quintic split-line density threshold $\frac{p^2 + p + 1}{5!} > \#D'_4(\mathbb{F}_p) \implies p > 120$), $5$ seeds per rung ($20$ plane-quintic trials compared head-to-head against native `Jac(C_4)` arms on the identical `model.odd_curve` challenges). [pcc:unverified]
3. **Mandatory Controls**:
   - `8/8` programmatic special-curve, cubic `j in {0, 1728}`, singular, anomalous, and low-embedding-degree rejections.
   - Small-$p$ ($p = 23$) ground-truth cross-check verifying that Pure-IC Multi-Prime CRT `#J(C_4)(F_p)` equals exact Newton-Girard $L(1)$ from $(N_1, N_2, N_3, N_4)$ over $\mathbb{F}_p \dots \mathbb{F}_{p^4}$.
   - `731/731` exact `Jac(C_4)` group-law principal-divisor identity verifications on `SplitEvenModel` Half-GCD Padé residuals ($k \in \{2, 1, 0\}$).
   - `2,560/2,560` exact decision-parity checks between `BernsteinRemTree` ($M \in \{1, 4, 8, 16, 32, 64\}$) and `Frozen-R1-Ferrari-Quad1LP`.
   - Paired same-curve, same-target A/A control at $p = 131$, `4/4` negative-control rejections, and `12/12` in-process plus cross-process JSON bitwise replay verification.
