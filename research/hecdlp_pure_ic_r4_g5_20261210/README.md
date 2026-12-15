# Genus-5 (`g = 5`) Pure Index Calculus — Round 4 (`hecdlp_pure_ic_r4_g5_20261210`)

Standalone zero-dependency pure-Rust crate (`edition = "2021"`, empty `[dependencies]`) implementing and benchmarking four Round-4 Pure Index Calculus leads for general ordinary non-special genus-5 hyperelliptic curves $C_5 / \mathbb{F}_p$ (`Aut(C_5) = {+-1}`, Cartier–Manin rank `5`, `j(h) != 0, 1728`, non-anomalous, MOV `k > 12`, `|B| / sqrt(r) < 0.50`) strictly IC-vs-IC against frozen Round-3 champions (`PR #7589`; prior rounds `PR #6927`, `PR #7419`) [pcc:unverified].

## Round-4 Pure-IC Leads Implemented

1. **Lead `R4-L1` (`src/pellet_ntt.rs`)**:
   - **`R4-L1a`**: Division-free subresultant pseudo-remainder Pellet–Stickelberger discriminant-parity prefilter (`0 finv`, zero-`fmul` binary integer Jacobi symbol $(\mathrm{disc}(u)/p)$) combined with a fixed-$p$ addition-chain Frobenius schedule $x^p \bmod u$. Rejects `43.36%..53.13%` of degree-`3..5` non-splits before Frobenius (`48.05%..49.22%` on genuinely mixed reduced `Jac(C_5)` degree-5 divisors) with `100%` (`6,144/6,144`) classification parity and `1.71x..3.38x` FPM speedup over `Frozen-R3-SingleGCD` [pcc:unverified].
   - **`R4-L1b`**: Scaled 2-prime / 3-prime Number-Theoretic Transform + cyclic Newton-reciprocal subproduct and remainder tree across $|\mathcal{B}| \in \{1024, 2048, 4096\}$ ($p \in \{2053, 4099, 8209\}$) and batch sizes $M \in \{256, 512, 1024\}$ under honest `1 mul = 1 fmul` auxiliary-prime charging (`100%` 4-way parity; up to `1.92x` batch / `1.93x` total speedup vs Schoolbook, `2.35x` vs `Frozen-R3-NTT`, and `1.03x` vs Karatsuba at $|\mathcal{B}| = 1024, M = 1024$) [pcc:unverified].
2. **Lead `R4-L2` (`src/phi5_adjoint.rs`)**:
   - 4-Node + 1-FB-Point Conic Pencils ($\deg 6 \to \deg 3$, $1/6$ split probability, with precomputed Cremona reduced conic-sextic resultant $Q(t, s)$ + synthetic division + Pellet $\deg 3$ discriminant audit) + 5-Node Double-Anchor Adjoint Cubic Nets ($3H - 2N_a - \sum_{j \neq a} N_j$) + Zero-Walk Homomorphic Target Pushforward + Markowitz SGE + Delayed-Reduction $b = 8$ Block Wiedemann on certified 5-nodal $\Phi_5$ plane sextics ($d(5) = 6, \delta = 5, j(h) \neq 0, 1728$) [pcc:unverified].
   - Unlocks live coordinate-only `[d_hat] D_1 == D_2` recovery at $p = 257 < 509$ (`5,151,677` mean FPM), beats `Frozen-R3-Phi5-NodalPencil` across all 5 rungs $p \in \{257, 509, 733, 853, 997\}$ (`1.29x..1.35x`), and narrows Round 3's `3.05x` hyperelliptic ratio down to `1.73x..2.32x` (`1.73x` at $p = 509$, where `12,840,607.50` FPM outperforms Frozen-R3's `15,512,098.33` hyperelliptic FPM outright) [pcc:unverified].
3. **Lead `R4-L3` (`src/sge_bigray.rs`, `src/block_wiedemann8.rs`)**:
   - 2D Bi-Gray Split-Even ($Y^2 = F_{12}(X)$) Padé Norm Sieve (`BiGrayEven3`: 8-state sign cube $\times$ orthogonal linear-shift axis, `0 fmul, 0 finv` sign flips, harvesting both $a = 0$ degree-$\le 6$ and $a \neq 0$ degree-$7$ relations; `1.78x..2.51x` lower relation FPM across all 5 ordinary ladder rungs) [pcc:unverified].
   - Exact Reverse-Backsubstituted Markowitz Structured Gaussian Elimination over $\mathbb{Z}/r\mathbb{Z}$ (`sge_compress_mod_r` + `backsubstitute_sge_mod_r`) and Unimodular $\pm 1$-Pivot Markowitz SGE over $\mathbb{Z}$ (`sge_compress_unimodular_int` + `backsubstitute_unimodular_mod_r`, `23.75%..32.31%` active factor-base shrink while preserving the exact integer relation lattice) [pcc:unverified].
4. **Lead `R4-L4` (`src/block_wiedemann8.rs`, `src/sge_bigray.rs`, `src/solvers.rs`)**:
   - CSR row-wise delayed-reduction (`U256Acc`) $b = 8$ Coppersmith Block Wiedemann (`16x16` Beckermann–Labahn over $\mathbb{F}_r^{8 \times 8}[z]$ + coordinate left-projection + single-vector Horner Pass-2, cutting sequential SpMV passes `8.78x..9.03x` vs Scalar $b = 1$ and `2.24x..2.28x` vs Block $b = 4$ on $p \in \{257, 509, 733\}$ while saving up to `7,163,282.67` `128`-bit modular reductions per solve) [pcc:unverified].
   - Zero-Walk Algebraic 2-Level `1LP` Tree Target Descent (`descend_target_zero_walk`: `0` group-walk steps across all `429` disjoint solves) + Order-Free (`r = None`) Unimodular-SGE Multi-Target CRT (`318/318` targets verified across $K \in \{1, 4, 16, 32\}$ on $p \in \{73, 131, 257\}$, up to `7.25x` amortization) [pcc:unverified].

##Crate Layout

- `src/field.rs`: $\mathbb{F}_p$ arithmetic, `OpCounter`, `SplitMix64`, zero-`fmul` binary `jacobi_symbol_u64`, 256-bit `U256Acc` delayed modular accumulator.
- `src/poly.rs`: Fixed-capacity `Poly` and arbitrary-degree `BigPoly`, Cantor–Zassenhaus splitting, `ModU`.
- `src/curve.rs`: `HyperCurve5`, `Div5` Mumford arithmetic, `5x5` Hasse–Witt rank-5 & `j != 0, 1728` certification.
- `src/kedlaya.rs`: Pure-Rust Monsky–Washnitzer $p$-adic cohomology Jacobian order computation for $g = 5$.
- `src/even_pade.rs`: Balanced split-even model $Y^2 = F_{12}(X)$, Padé degree-$\le 5$ residuals, frozen R3 `FusedEvenGray4`.
- `src/pellet_ntt.rs`: Lead `R4-L1a` division-free Pellet–Stickelberger + `FrobeniusChain`, Lead `R4-L1b` scaled 2-/3-prime NTT remainder tree.
- `src/block_wiedemann8.rs`: Lead `R4-L3` modular & unimodular $\pm 1$ Markowitz SGE with exact reverse back-substitution, Lead `R4-L4` CSR delayed-reduction $b = 8$ Block Wiedemann (`16x16` Beckermann–Labahn) & CRT order recovery.
- `src/phi5_adjoint.rs`: Lead `R4-L2` 5-nodal $\Phi_5$ 4-node pointed conic ($\deg 3$) + Cremona reduced resultant + 5-node double-anchor adjoint cubic net + zero-walk homomorphic pushforward.
- `src/sge_bigray.rs`: Lead `R4-L3` 2D Bi-Gray Split-Even sieve & Lead `R4-L4` `descend_target_zero_walk`.
- `src/solvers.rs`: Unified Frozen-R3 vs Round-4 solvers, 3-way identical-matrix LA benchmark, and Order-Free `K = 32` multi-target solver.
- `src/bin/r4_g5_campaign.rs`: Deterministic 6-suite campaign runner emitting `receipts/r4_genus5_campaign.json`.

## Knowledge-Base Citations

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`; prior rounds `PR #6927`, `PR #7419`, `PR #7589`.
