# Frozen Experimental Protocol — Anassociative Killing Geometry (`anassociative_killing_geometry_20261212`)

## 1. Scope and Hard Constraints
This study formalizes and empirically verifies **Anassociative Killing Geometry** (2-dimensional Chiral Defect Algebras $\mathfrak{A}_P$ over $K$, $\operatorname{char}(K) \neq 2, 3$) as an intrinsic non-associative representation of points on ordinary non-special elliptic curves $E_{a,b} : y^2 = x^3 + a x + b$. No speed, leaderboard, or sub-$\sqrt{n}$ asymptotic ECDLP claim is made; all empirical counts carry `[pcc:unverified]`.

Mandatory curve and algorithm gates enforced programmatically before every run:
1. **Strictly ordinary non-special curves (`j != 0, 1728`):** Every test curve over $\mathbb{Q}$ and $\mathbb{F}_p$ asserts $\Delta(E) = -16(4a^3 + 27b^2) \not\equiv 0$, $j(E) \not\equiv 0, 1728$ ($a \neq 0, b \neq 0$), dual horizon discriminant $4a^3 + 297b^2 \not\equiv 0$, $j(E^{\mathrm{hor}}) \not\equiv 0, 1728, j(E)$, non-supersingularity ($t = p + 1 - \#E(\mathbb{F}_p) \not\equiv 0 \pmod p$), non-anomalous order ($\#E(\mathbb{F}_p) \neq p$), and high embedding degree on prime-order ECDLP rungs.
2. **Pure Index Calculus only (`|B| = o(n^{1/2})`):** Every discrete-logarithm experiment uses a primary factor base $|\mathcal{B}| = \max(8, \lfloor n^{1/3}\rfloor)$ satisfying $|\mathcal{B}|/\sqrt{n} \in [0.240, 0.357] < 0.50$, algebraic quotient-ring polynomial elimination (with optional structured cyclic-horizon large-prime base $\mathcal{L}$ and 2-core filtering), sparse/exact $\mathbb{Z}/n\mathbb{Z}$ linear algebra, and coordinate verification $[x]G = Q$. Zero BSGS, zero Pollard $\rho$ or kangaroo walks, zero distinguished-point collision tables, zero MITM / Wagner $k$-tree solvers, and zero Pohlig–Hellman reductions are permitted anywhere in the codebase.

## 2. Frozen Seed Manifest and Curves
Seeds are governed by `records/seed-manifest.json` (`experiment-seeds/v1`) using deterministic SHA-256 counter-mode streams derived from:
- Primary master seed: `0x0000000020261212`
- A/A replicate master seed: `0x0000000020261213`

Curve panel:
- Rational exactness check: $E_{\mathbb{Q}} : y^2 = x^3 - 2x + 4/\mathbb{Q}$ ($j = -3456/25 \notin \{0, 1728\}$, including $x=0$ point $(0,2)$ and $2$-torsion point $(-2,0)$).
- Structural and Stickelberger census curves:
  - $E_{523} : y^2 = x^3 + 3x + 3/\mathbb{F}_{523}$ ($n = 503$ prime, $t = 21$, $j = 411$, $j^{\mathrm{hor}} = 387$)
  - $E_{1009} : y^2 = x^3 + 3x + 5/\mathbb{F}_{1009}$ ($\#E = 1023$, $t = -13$, $j = 250$, $j^{\mathrm{hor}} = 307$)
  - $E_{2003} : y^2 = x^3 + 2x + 15/\mathbb{F}_{2003}$ ($n = 1933$ prime, $t = 71$, $j = 646$, $j^{\mathrm{hor}} = 723$)
  - $E_{5003} : y^2 = x^3 + 2x + 13/\mathbb{F}_{5003}$ ($n = 5011$ prime, $t = -7$, $j = 3396$, $j^{\mathrm{hor}} = 4399$)

## 3. Preregistered Predictions and Verification Checks
- **P1 (Exact Algebraic & Cohomological Identities):**
  1. Basis-free $\mathrm{GL}_2(K)$ frame recovery and $\operatorname{Aut}_K(\mathfrak{A}_P) = \{\mathrm{id}\}$ pass $100\%$ across $\mathbb{Q}$ and random $\mathrm{GL}_2(\mathbb{F}_{1009})$ scrambles (including $X=0$ and $Y=0$).
  2. Coordinate-free affine magma fusion $\mathfrak{A}_P \boxast \mathfrak{A}_Q \cong \mathfrak{A}_{P\oplus Q}$ and tangent self-fusion $\mathfrak{A}_P \boxast_{\mathrm{tan}} \mathfrak{A}_P \cong \mathfrak{A}_{[2]P}$ pass $100\%$ of tested pairs/points.
  3. Symplectic–Killing Clifford spin-sphere $S_P^2 = b I_2$ and $S_P - S_Q, [S_P, S_Q]$ point recovery pass $100\%$.
  4. Global derivation rigidity $\operatorname{Der}_K(\mathfrak{A}_P) = \{0\}$ and Kodaira–Spencer splitting inside $W_7 \subset \mathbb{F}_{1009}^8$ hold on all $1{,}022/1{,}022$ non-identity points of $E_{1009}$, and $\operatorname{Der}_K(\mathfrak{A}_P \otimes \mathfrak{A}_Q) = \{0\}$ holds across generic, diagonal, and opposite pairs.
  5. Grassmannian $\operatorname{Gr}(4, W_7)$ triple-intersection collinearity and 4-point zero-sum linear reconstruction pass $100\%$ of tested configurations.
- **P2 (Stickelberger / Chebotarev 1D-Subalgebra Stratification):** Across each of the four census curves ($8{,}466$ total non-identity points), the unramified fractions of points whose algebra $\mathfrak{A}_P$ admits $(1, 0, 3)$ internal 1D subalgebras match the Galois/Chebotarev densities $(1/2, 1/3, 1/6)$ within $|z| \le 3$ Kummer-orbit binomial standard deviations (accounting for the exact opposite-algebra pairing $\mathfrak{A}_{-P} \cong \mathfrak{A}_P^{\mathrm{op}}$ on $\{P, -P\}$).
- **P3 (3-Phase Pure-IC Sample vs Algebraic-Degree Trade-off):** Across the three prime-order rungs ($p \in \{523, 2003, 5003\}$, $|\mathcal{B}| \in \{8, 12, 17\}$), 5 independent target/walk replicates per rung, and both master seeds (`90/90` total cold end-to-end solves), all three Pure-IC arms strictly isolate target $Q$ from Phases 1–2, verify $100\%$ of factor-base logs $[\ell_i]G = B_i$ before Phase 3, and recover $[x]G = Q$:
  - `Arm1_Frozen_Arity2_QuotientGCD`: degree-$|\mathcal{B}|$ chiral quotient-ring GCD over $\mathcal{B} \times \mathcal{B}$.
  - `Arm2_CyclicHorizon_1LP_PatersonStockmeyer_2Core`: cyclic-horizon large-prime base $\mathcal{L}$ ($\Delta_{\mathrm{hor}}$ quadratic residue, $0$ internal subalgebras) + rectangular Paterson–Stockmeyer polynomial evaluation $H_{\mathcal{L}}(X_{R \ominus \mathbf{B}}) \bmod F_{\mathcal{B}}(\xi)$ + 2-core cycle contraction; predicted to reduce `ec_walks` below `Arm1` on all three rungs.
  - `Arm3_Arity3_ChiralCascade_QuotientGCD`: arity-3 chiral quotient-ring cascade over $|\mathcal{B}|$ alone; predicted to reduce `ec_walks` substantially below both `Arm1` and `Arm2` across all three rungs while charging higher cold polynomial `fp_muls` due to $|\mathcal{B}|$ outer shifts of degree-$|\mathcal{B}|$ quotient-ring GCDs.
- **P4 (A/A Repeatability & Bitwise Replay):** Primary and A/A master seeds agree on all qualitative arm orderings and pass $90/90$ exact solves, and re-running the verification command produces a $0$-byte JSON diff on `records/SUMMARY.json`.

## 4. Exact Execution Command
```bash
python3 research/anassociative_killing_geometry_20261212/scripts/verify_all.py \
  --manifest research/anassociative_killing_geometry_20261212/records/seed-manifest.json \
  --out research/anassociative_killing_geometry_20261212/records/SUMMARY.json \
  --replay-check
```
