# Genus-5 (`g = 5`) Pure Index Calculus — Round 5 (`hecdlp_pure_ic_r5_g5_20261213`)

Zero-dependency pure-Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`) implementation and IC-vs-IC benchmark campaign advancing Genus-5 (`g = 5`) Pure Index Calculus strictly over Frozen Round-4 (`PR #8104`) baselines on strictly ordinary non-special curves ($\mathrm{Aut}(C_5) = \{\pm 1\}$, Cartier–Manin rank $5$, $j(h) \neq 0, 1728$, non-anomalous, MOV $k > 12$, $|\mathcal{B}|/\sqrt{r} < 0.50$, zero non-IC algorithms, zero group-walk steps).

## Round-5 Advances Implemented

1. **Lead `R5-L2` (`src/phi5_adjoint.rs`) — 2-Hit 4-Node Conic Slope Bucketing ($\deg 6 \to \deg 4 \to \deg 2$ Zero-Frobenius Pellet Splitting) on 5-Nodal Plane Sextics $\Phi_5$**:
   - On each of the $\binom{5}{4} = 5$ four-node conic pencils ($C_0 + t C_1 = 0$, Bezout residual degree $4$), precomputes the Cremona shifted reduced resultant $Q(t, s) = \sum_{j=0}^4 c_j(t) s^j$ once per quartet and buckets compact factor-base points `smooth_pts[..n_fb]` ($75\%$ for $p \le 509$, $72\%$ for $p \ge 733$) by Cremona slope $t_i = u_i / s_i$ in a single batched inversion:
     - **4-hit buckets** emit instant `0LP` conic relations;
     - **3-hit buckets** extract the 4th root via linear Vieta (`three_hit_vieta_root`, zero Frobenius, zero square root) and inverse Cremona map (`inverse_cremona_point`) for `1LP` conic relations;
     - **2-hit buckets** divide $Q(t, s)$ synthetically by $(s - s_a)(s - s_b)$ with zero `finv` and decide the degree-2 quadratic residual in zero Frobenius powers via `jacobi_symbol_u64(disc, p) == +1` (`two_hit_deg2_pellet_roots`, $1/2$ split rate) for `2LP` conic relations.
   - Paired with Markowitz SGE, Sign-Split $\pm 1$ Zero-Mul CSR $b = 8$ Block Wiedemann, and zero-walk homomorphic pushforward across $p \in \{257, 509, 733, 997, 1277\}$ (up to $52$-bit $\#J = 3{,}548{,}118{,}999{,}900{,}824$ and $44$-bit prime $r = 14{,}306{,}931{,}451{,}213$) [pcc:unverified].
2. **Leads `R5-L3` & `R5-L4` (`src/block_wiedemann8.rs`, `src/solvers.rs`, `src/field.rs`) — Sign-Split $\pm 1$ Zero-Multiply CSR Delayed-Reduction `b = 8` Block Wiedemann**:
   - `SignSplitCsr` partitions every sparse relation row into `+1` (`pos_cols`), `-1` (`neg_cols`, i.e., $r - 1$), and heavy (`heavy_cols`) entries, accumulating unit entries via zero-multiply `U256Acc::add_u128` in both $M x$ and $M^T w$ across all $B = 8$ lanes (`apply_normal_op_signsplit_block::<8>`, `apply_normal_op_signsplit_scalar`, `block_wiedemann_signsplit_b8_adaptive`).
   - Across `84.15%..91.39%` unit entries on live SGE-compressed cores, eliminates `364,364..34,013,520` `u128` modular multiplications per solve, slashing sparse LA FPM `2.3684x..3.3274x` vs Frozen Round-4 delayed-reduction `b = 8` BW [pcc:unverified].

## Headline Summary (`receipts/r5_genus5_campaign.json`)

- **Total Disjoint DLP Solves**: `224/224` verified coordinate-only `[d_hat] D_1 == D_2` recoveries (`57` known-order + `159` order-free + `8` control) plus `8` non-DLP oracle/SpMV benchmarks and `10/10` negative/special-curve rejections in `12.3s` wall time with `0`-byte bitwise `--out` JSON replay [pcc:unverified].
- **Suite 1 (`Jac(C_5)` 6-rung scaling $p = 73..997$)**: `R5-L3+L4-BiGray-SignSplitBW8-IC` cuts LA FPM `2.3684x..3.3005x` (mean `2.6971x`) and total FPM `1.3325x..2.3201x` (mean `1.8456x`; `18,337,795.0 -> 8,519,119.0` FPM at $p = 997$), lowering the OLS log-log exponent from $\beta_{\text{hyp,R4}} = 1.2874$ to $\beta_{\text{hyp,R5}} = 1.0955$ [pcc:unverified].
- **Suite 2 ($\Phi_5$ 5-rung scaling $p = 257..1277$)**: `R5-L2-Phi5-TwoHitDeg2-SignSplitBW8` beats `Frozen-R4-Phi5-AdjointConic-SGE-BW8` on `5/5` primes by `1.4926x..2.1939x` (`61,392,779.0 -> 27,983,020.0` FPM at $p = 1277$), lowers $\beta_{\Phi_5}$ from `1.5093` to `1.2733` ($\Delta\beta = 0.2360$), and at $p = 997$ (`17,765,024.0` FPM) crosses below `Frozen-R4-BiGray-SGE-BW8-IC` hyperelliptic (`18,337,795.0` FPM) while remaining `1.7612x..2.8343x` behind `R5-Hyp` (`8,519,119.0` FPM at $p = 997$) [pcc:unverified].
- **Suite 3 (4-way identical-matrix LA $p = 131..733$)**: `R5-SGE-SignSplitBW8` beats `Frozen-R4-SGE-BW8` by `2.4091x..3.3274x` (`9,989,999 -> 4,107,563` FPM at $p = 733$, `2.6423x` vs `ScalarB1`, `2.4081x` vs `BlockB4`) [pcc:unverified].
- **Suite 4 (Order-Free $r = \text{None}$, $K \in \{1, 4, 16, 32\}$)**: `159/159` exact prime-order recoveries and verified logs across $p \in \{73, 131, 257\}$ (`651,952.9` FPM/target at $p = 257, K = 32$) [pcc:unverified].

## Module Layout

- `src/field.rs`: Prime-field arithmetic, exact `OpCounter`, `jacobi_symbol_u64`, `U256Acc` (`add_u128`, `add_mul_u128`), `BigUint`.
- `src/poly.rs`, `src/curve.rs`, `src/kedlaya.rs`: Genus-5 Cantor arithmetic, ordinary non-special guards, Kedlaya Monsky–Washnitzer order counting.
- `src/even_pade.rs`, `src/pellet_ntt.rs`, `src/sge_bigray.rs`: Split-even model, Pellet–Stickelberger + scaled NTT remainder tree, 2D Bi-Gray sieve, zero-walk 2-level target descent.
- `src/block_wiedemann8.rs`: Markowitz SGE, unimodular $\pm 1$ $\mathbb{Z}$-SGE, `SignSplitCsr`, delayed-reduction `b = 8` Block Wiedemann, CRT order recovery.
- `src/phi5_adjoint.rs`: Certified 5-nodal plane sextic $\Phi_5$, `FourNodeReducedResultant` 2-hit `deg 2` Pellet & 3-hit Vieta conic bucketing, adjoint cubic nets, homomorphic pushforward.
- `src/solvers.rs`, `src/lib.rs`, `src/bin/r5_g5_campaign.rs`: Coordinate-only solvers, `16` unit/integration tests, deterministic campaign binary.

See [PROTOCOL.md](PROTOCOL.md) and [RESULTS.md](RESULTS.md) for full methodology and verbatim tables. Prior art: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, and `PR #6927`, `PR #7419`, `PR #7589`, `PR #8104`.
