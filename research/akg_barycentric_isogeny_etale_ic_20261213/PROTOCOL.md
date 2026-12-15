# Frozen Experimental Protocol — Stage-IV Anassociative Killing Geometry (`akg_barycentric_isogeny_etale_ic_20261213`)

## 1. Scope and Hard Constraints
This follow-up study to PR #8097 (`research/anassociative_killing_geometry_20261212`) extends **Anassociative Killing Geometry** (2-dimensional Chiral Defect Algebras $\mathfrak{A}_P$) in two directions:
1. **Functorial Barycentric Magma Isogenies:** Constructing separable odd-degree isogenies $\phi_{G_\ell} : E_{a,b} \to E_{a',b'} = E_{a,b}/G_\ell$ purely as affine barycentric superpositions of non-associative multiplication tensors $\star_P^{(G_\ell)} = \star_P + \sum_{T \in G_\ell\setminus\{\mathcal{O}\}}(\star_{P\oplus T} - \star_T)$ and $\operatorname{Gr}(4, W_7)$ coboundary planes, with quotient moduli $(a', b')$ extracted from the kernel algebras' Killing and Clifford traces.
2. **Étale-CRT Idempotent Basis & Cone-Batched Pure Index Calculus:** Resolving the polynomial-cost bottleneck identified in PR #8097 §5.2 by proving the Chinese Remainder isomorphism $\Phi_{\mathrm{CRT}} : \mathcal{R}_{\mathcal{B}} \xrightarrow{\sim} \prod_{i=1}^{|\mathcal{B}|}(\mathbb{F}_p^{(+B_i)} \times \mathbb{F}_p^{(-B_i)})$ and evaluating the algebraic factor-base polynomial $F_{\mathcal{B}}(Z) = \prod_{j=1}^{|\mathcal{B}|}(Z - X_{B_j})$ across Montgomery-inverted étale coordinates and ordered arity-3 chiral simplices ($0 \le i_1 \le i_3 < |\mathcal{B}|$).

No speed, leaderboard, or sub-$\sqrt{n}$ asymptotic ECDLP claim is made; all empirical measurements carry `[pcc:unverified]`.

Mandatory programmatic invariants enforced on every curve and quotient curve:
- **Strictly ordinary non-special curves (`j != 0, 1728`):** Every source curve $E_{a,b}$ and every barycentric isogeny quotient curve $E_{a',b'}$ asserts $\Delta \not\equiv 0$, $j \not\equiv 0, 1728$ ($a \neq 0, b \neq 0$), $4a^3 + 297b^2 \not\equiv 0$, $j(E^{\mathrm{hor}}) \not\equiv 0, 1728, j(E)$, $t \not\equiv 0 \pmod p$, and $\#E(\mathbb{F}_p) \neq p$.
- **Pure Index Calculus only (`|B| = o(n^{1/2})`):** Every discrete-logarithm solve uses $|\mathcal{B}| = \max(8, \lfloor n^{1/3}\rfloor)$ with $|\mathcal{B}|/\sqrt{n} \in [0.123, 0.357] < 0.50$, pure algebraic univariate polynomial root evaluation $F_{\mathcal{B}}(\xi_2) \equiv 0 \pmod p$ (zero hash/lookup collision tables, zero BSGS, zero Pollard $\rho$/kangaroo, zero MITM/Wagner $k$-trees, zero Pohlig–Hellman), strict isolation of target $Q$ from Phases 1–2, $100\%$ $[\ell_i]G = B_i$ verification before Phase 3, and $[x]G = Q$ verification.

## 2. Frozen Seed Manifest and Six-Rung Curve Ladder
Seeds follow `records/seed-manifest.json` (`experiment-seeds/v1`) via deterministic `SplitMix64(master XOR FNV1a64(domain))` streams under:
- Primary master seed: `0x0000000020261213`
- A/A replicate master seed: `0x0000000020261214`

Six-rung prime-order ordinary non-special ladder (`5` replicates/rung $\times$ `2` master seeds $\times$ `4` Pure-IC arms = `240/240` cold instances `[pcc:unverified]`):
1. $p = 523$, $E : y^2 = x^3 + 3x + 3$, $n = 503$ (`9b`), $|\mathcal{B}| = 8$ (`0.357 sqrt(n)`)
2. $p = 2003$, $E : y^2 = x^3 + 2x + 15$, $n = 1933$ (`11b`), $|\mathcal{B}| = 12$ (`0.273 sqrt(n)`)
3. $p = 5003$, $E : y^2 = x^3 + 2x + 13$, $n = 5011$ (`13b`), $|\mathcal{B}| = 17$ (`0.240 sqrt(n)`)
4. $p = 16411$, $E : y^2 = x^3 + 2x + 11$, $n = 16339$ (`14b`), $|\mathcal{B}| = 25$ (`0.196 sqrt(n)`)
5. $p = 65539$, $E : y^2 = x^3 + x + 4$, $n = 65423$ (`16b`), $|\mathcal{B}| = 40$ (`0.156 sqrt(n)`)
6. $p = 262147$, $E : y^2 = x^3 + x + 6$, $n = 262111$ (`18b`), $|\mathcal{B}| = 63$ (`0.123 sqrt(n)`)

## 3. Preregistered Predictions
- **P1 (Barycentric Magma Isogeny & $\operatorname{Gr}(4, W_7)$ Transport):** Across every non-kernel point $P \in E(\mathbb{F}_p)\setminus G_\ell$ on the torsion-subgroup panel, the superposed multiplication tensor $\star_P^{(G_\ell)}$ satisfies all Chiral Defect Algebra axioms and $\det \mathcal{K}_{a'} + b'\det\Omega = 0$ on $E_{a',b'}$, transports $\operatorname{Gr}(4, W_7)$ coboundaries identically, and preserves prime-subgroup discrete logarithms across $E_{a,b} \to E_{a',b'}$.
- **P2 (100% 3-Way Algebraic Parity):** Across at least $3{,}000$ candidate curve points spanning the rung panel, `S3_Arm1_Unfactored_Arity2_RB`, `S4_Arm2_EtaleCRT_Horner_Arity2`, and `S4_Arm3_EtaleCRT_RemTree_Arity2` agree $100\%$ on factor-base decomposability (`hit` vs `miss`, and exact curve sum $[e_1]B_{i_1} \oplus [e_2]B_{i_2} = R$).
- **P3 (Cold $\mathbb{F}_p$-Multiplication Reduction & Horner-to-RemTree Crossover):**
  - `S4_Arm2` and `S4_Arm3` cut cold `fp_muls` by at least `10x` below `S3_Arm1` at $p = 5003$ (`|B| = 17`) and at least `30x` at $p = 262147$ (`|B| = 63`) on identical candidate walk counts.
  - `S4_Arm4_ConeSimplex_EtaleCRT_Arity3` cuts both candidate group walks (`ec_walks`) AND total cold $\mathbb{F}_p$-multiplications (`cold_fp_muls`) substantially below `S3_Arm1` across all 6 rungs, resolving PR #8097's arity-3 polynomial-cost inversion.
- **P4 (A/A Repeatability & Bitwise Replay):** Primary and A/A master seeds agree on all arm rankings across all 6 rungs (`240/240` instances `[pcc:unverified]`), and `--replay-check` yields a `0`-byte JSON diff on `records/SUMMARY.json`.

## 4. Exact Execution Command
```bash
cargo test --manifest-path research/akg_barycentric_isogeny_etale_ic_20261213/native/akg-etale-ic/Cargo.toml --release
cargo run --manifest-path research/akg_barycentric_isogeny_etale_ic_20261213/native/akg-etale-ic/Cargo.toml --release -- \
  --manifest research/akg_barycentric_isogeny_etale_ic_20261213/records/seed-manifest.json \
  --out research/akg_barycentric_isogeny_etale_ic_20261213/records/SUMMARY.json \
  --replay-check
```
