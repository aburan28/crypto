# Round-5 Pure-IC Genus-4 (`g = 4`) Point-Splitting & HECDLP Protocol

## 1. Scope & Non-Special Curve Admission Rules

This study evaluates Round-5 Pure Index Calculus (IC) advances head-to-head against frozen Round-4 (`PR #8103`) Pure-IC baselines on strictly general, ordinary, asymmetric, non-special Genus-4 hyperelliptic curves $C_4 : y^2 = f_9(x)$ and irreducible 2-nodal Recillas-Smith plane quintics $D'_4 \subset \mathbb{P}^2$ over prime fields $\mathbb{F}_p$ extending to `p = 2053` (`~45`-bit prime subgroup order $r$) in standalone zero-dependency pure Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`, empty `[dependencies]`). [pcc:unverified]

Every target curve, cover cubic, singular plane quintic, and prime subgroup challenge is programmatically gated before execution:
1. **Strictly general asymmetric nonics (`Aut(C_4) = {+-1}`)**: Monic squarefree $f_9(x) \in \mathbb{F}_p[x]$ ($\gcd(f_9, f_9') = 1$) requiring $\ge 4$ nonzero interior coefficients across even and odd degrees, programmatically rejecting isotrivial $x^9 + a$, semi-isotrivial $x^9 + a x + b$, shifted depressed isotrivial, and odd-symmetric $x \mapsto -x$ families.
2. **Non-special cubic cover invariant (`j != 0, 1728`)**: Every depressed cubic $h(x) = x^3 + a x + b$ driving the Recillas-Smith $\Phi_4$ correspondence asserts $a \neq 0$, $b \neq 0$, $4a^3 + 27b^2 \not\equiv 0 \pmod p$, and $j(E_h) \not\equiv 0, 1728 \pmod p$.
3. **Ordinary Jacobian & non-degenerate prime subgroup**: Full $4 \times 4$ Hasse-Witt / Cartier-Manin rank $4$ ($\det M_p \not\equiv 0 \pmod p$), non-anomalous $\#\operatorname{Jac}(C_4)(\mathbb{F}_p) \neq p^4$, $r \neq p$, MOV embedding degree $k > 12$ ($p^k \not\equiv 1 \pmod r$ for $1 \le k \le 12$), and sub-square-root factor-base bound $|\mathcal{B}| / \sqrt{r} < 0.50$ asserted before every DLP solve.
4. **Pure Index Calculus exclusivity, zero group walks (`0 JOPS`), & honest operation accounting**: Zero non-index-calculus collision, stride-table, or subgroup-decomposition methods and zero random or sequential Jacobian group walks occur in relation harvesting or target descent (`relation_ops.jops == 0` and `descent_ops.jops == 0` enforced across all arms). All field multiplications are charged at `1 mul = 1 fmul` under `FPM = fmul + fsqr + 10 * finv`, with strictly IC-vs-IC comparisons against Frozen Round 4 (`PR #8103`).

## 2. Prior-Art Anchors & KB Citations

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Gaudry / Enge-Gaudry / Diem factor-base smoothness, double-large-prime (`2LP`) cycle graphs, and $\mathbb{Z}$-lattice index relations.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Hyperelliptic index calculus with endomorphisms (motivating strict exclusion of cyclic automorphisms to isolate general asymmetric ordinary scaling).
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao polynomial-decomposition fall-degree bounds.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Poincaré complete reducibility and abelian-variety cover embedding floors.
- `source:2d3669196affd19d5c651097061df1a6`: Genus-3/4 Recillas-Smith trigonal-tetragonal $(2^g)$-correspondences onto irreducible 2-nodal plane quintics $D'_4$ ($d(4) = 5$).
- Prior Lab Crates: Round 1 `PR #6926`, Round 2 `PR #7418`, Round 3 `PR #7588`, and Frozen Round 4 `PR #8103` (`research/hecdlp_pure_ic_r4_g4_20261210/`).

## 3. Round-5 Algorithmic Advances vs Frozen Round-4 (`PR #8103`)

All solver arms accept strictly coordinate-only public inputs `(curve, d1, d2, r_opt, seed)` (or `(curve, d1, &[Q_0..Q_{K-1}], seed)` with `r = None`, zero secret scalar access) and verify $[d_{\text{hat}}] D_1 = D_2$ on $\operatorname{Jac}(C_4)(\mathbb{F}_p)$:

1. **Sign-Split `+-1` Zero-Multiply CSR `U256` Delayed-Reduction Adaptive `b = 4 / b = 8 / b = 16` Block Wiedemann (`src/block_wiedemann_b8.rs`)**:
   - Partitions every CSR row into contiguous `+1`, `-1`, `+2`, `-2` unit-incidence slices (`0 fmul`, pure `U256` add/sub) and heavy `(col, w)` entries (`add_mul_u128`), pairs it with a zero-multiply sparse `{+-1}` row-mixing preconditioner `C` + `{+-1}` left projection `U^T` (with automatic random-`u128` fallback), evaluates compact Pass-2 candidate subsets, and implements an explicit `32 x 32` Beckermann-Labahn Popov `sigma`-basis generator (`b = 16`) alongside adaptive `b = 4 / 8 / 16` selection. [pcc:unverified]
2. **Fused `2D Bi-Gray Split-Even + D_cap = 3 + Markowitz SGE + Sign-Split +-1 Zero-Mul CSR BW` (`src/bi_gray_sieve.rs`, `src/odd_sieve_zerowalk.rs`)**:
   - Closes Round 4's uncapped `D_cap = 0` linear-algebra tail at `p >= 509` by running bounded `D_cap = 3` 2-core contraction immediately followed by reverse-backsubstituted Markowitz SGE and Sign-Split `+-1` Zero-Mul CSR Delayed Adaptive BW while preserving `100%` LP log propagation and `0 JOPS` algebraic target descent across all `6` rungs `p in {83, 131, 257, 509, 1031, 2053}`. [pcc:unverified]
3. **Scaled `Phi_4` Zero-Mul Cremona 2-Node Conic `deg 5 -> 3 -> 2` Bucket Sieve + `D_cap = 3 + SGE + Sign-Split BW` up to `p = 2053` (`src/phi4_cremona_conic.rs`) & Unimodular `+-1` `Z`-SGE Order-Free Multi-Target `K in {1, 4, 16, 32}`**:
   - Extends the 2-node Cremona conic $\Phi_4$ ladder to `p = 2053` alongside OLS log-log empirical FPM scaling exponent fits ($\beta_{R5}$ vs $\beta_{R4}$, $R^2$, 95% Student-$t$ CI) for both hyperelliptic $C_4$ and plane quintic $D'_4$, plus Order-Free (`r = None`) Unimodular `+-1` `Z`-SGE + Sign-Split BW multi-target descent up to `K = 32` at `p = 1031` (`41`-bit prime $r$). [pcc:unverified]

## 4. Campaign Tracks & Controls

1. **Track 1**: 6-rung general ordinary `Jac(C_4)` known-order scaling ladder `p in {83, 131, 257, 509, 1031, 2053}`, `3` disjoint seeds $\times 4$ arms = `72` disjoint solves + OLS log-log exponent fits. [pcc:unverified]
2. **Track 2**: 6-rung `Phi_4` Cremona 2-node conic scaling ladder `p in {131, 181, 257, 509, 1031, 2053}` (`3` seeds on `p <= 1031`, `2` seeds on `p = 2053` $\times 3$ arms = `51` disjoint solves + `6` smoothness profiles) + OLS log-log exponent fits. [pcc:unverified]
3. **Track 3**: 5-way identical-matrix LA sweep (`Scalar-b1`, `Frozen-R4-SGE+BW8`, `R5-SignSplit-BW8-Raw`, `R5-SignSplit-BW16-Raw`, `R5-SGE+SignSplit-AdaptiveBW`, `100%` 5-way FB log parity) across `p in {83, 131, 257, 509, 1031, 2053}` (`6` non-DLP runs). [pcc:unverified]
4. **Track 4**: Order-Free (`r = None`) Unimodular `+-1` `Z`-SGE + Sign-Split BW multi-target ladder across `p in {83, 131, 257, 509}` ($K \in \{1, 4, 16, 32\}$) and `p = 1031` ($K \in \{1, 32\}$) = `245` disjoint order-free solves. [pcc:unverified]
5. **Track 5**: `12/12` exclusion/sub-sqrt guards, `2/2` `p = 23` exact Newton-Girard order parity, `5`-pair independent-seed A/A control at `p = 131` (`10` disjoint control solves), `5/5` negative-control rejections, disjoint `"solve_accounting"` ledger (`378/378` disjoint DLP solves + `12` non-DLP runs), and cross-process `--out` `0`-byte bitwise replay. [pcc:unverified]
