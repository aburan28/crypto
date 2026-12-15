# Round-5 Pure Index Calculus Protocol — Genus 5 (`g = 5`)

## 1. Scientific Scope & Mandatory Constraints

- **Crate**: `research/hecdlp_pure_ic_r5_g5_20261213/` (`edition = "2021"`, `#![forbid(unsafe_code)]`, zero external `[dependencies]`).
- **Pure Index Calculus Only**: Zero non-index-calculus algorithms anywhere in the crate (no Pollard rho, no BSGS, no kangaroo, no Pohlig–Hellman, no MITM, no random or sequential group-walk relation collection or target descent).
- **Strictly Ordinary Non-Special Genus-5 Curves**: Every curve $C_5/\mathbb{F}_p$ (`y^2 = f_{11}(x)`) and every 5-nodal plane sextic $\Phi_5 : J(C_5) \to J(D'_5 \subset \mathbb{P}^2)$ must pass `assert_ordinary_nonspecial_curve` enforcing:
  1. Squarefree monic degree-11 polynomial ($\Delta(f) \not\equiv 0 \pmod p$);
  2. Trivial automorphism group $\mathrm{Aut}(C_5) = \{\pm 1\}$ (rejects isotrivial $x^{11} + a$, odd-symmetric $x \cdot g(x^2)$, and special elliptic/cubic $j \in \{0, 1728\}$);
  3. Full Cartier–Manin / Hasse–Witt rank $5$ (ordinary Jacobian);
  4. Non-anomalous ($r \neq p$, $\#J \neq p^5$) and MOV embedding degree $k > 12$;
  5. Pure-IC factor-base ratio $|\mathcal{B}| / \sqrt{r} < 0.50$.
- **Coordinate-Only API & Honest Accounting**: All solvers accept only public coordinates `(curve, d1, d2/targets, r_or_none, seed)` with zero access to any secret scalar, charge every cold stage (`setup_ops`, `rel_ops`, `ind_ops`, `la_ops`, `verify_ops`) under `FPM = fmul + fsqr + 10 * finv`, and independently verify `[d_hat] D_1 == D_2` on $\mathrm{Jac}(C_5)(\mathbb{F}_p)$.
- **Domain Verification**: On $p \in \{73, 131, 257\}$, `kedlaya_jacobian_order_g5` certifies exact $(\#J, r)$ live during campaign execution; on $p \in \{509, 733, 997, 1277\}$, Kedlaya-certified public domain parameters $(\text{seed}, \#J, r)$ are reconstructed deterministically and checked live via `assert_ordinary_nonspecial_curve`, `is_prime_u128(r)`, $r \mid \#J$, $[\#J] R_i = \mathcal{O}$ on $5$ independent random divisors, and $G \neq \mathcal{O}, [r] G = \mathcal{O}$ (proving $\mathrm{ord}(G) = r$ by Lagrange's theorem) [pcc:unverified].

## 2. Prior Art & KB Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Gaudry / Diem algebraic factor bases and plane-model index calculus.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Hyperelliptic curve index calculus and sparse linear algebra.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao fall-degree relation collection.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Poincare embedding floor and plane-model degree bounds.
- Prior merged genus-5 baselines: Round 1 (`PR #6927`), Round 2 (`PR #7419`), Round 3 (`PR #7589`), and Frozen Round 4 (`PR #8104`).

## 3. Round-5 Experimental Suites (`r5_g5_campaign`)

1. **Suite 1 (`suite1_r5_hyp_scaling_ladder`)**: 6-rung hyperelliptic scaling ladder across $p \in \{73, 131, 257, 509, 733, 997\}$ comparing `Frozen-R4-BiGray-SGE-BW8-IC` vs `R5-L3+L4-BiGray-SignSplitBW8-IC` (`2` seeds for $p \le 509$, `1` seed for $p \in \{733, 997\}$; `20` disjoint known-order solves) with OLS log-log FPM exponent fits ($\beta_{\text{hyp,R4}}$ vs $\beta_{\text{hyp,R5}}$) [pcc:unverified].
2. **Suite 2 (`suite2_r5_l2_phi5_twohit_deg2_ladder`)**: 5-rung 5-nodal plane sextic $\Phi_5$ ladder across $p \in \{257, 509, 733, 997, 1277\}$ (up to $52$-bit $\#J$ and $44$-bit prime $r$) comparing `Frozen-R4-Phi5-AdjointConic-SGE-BW8` vs `R5-L2-Phi5-TwoHitDeg2-SignSplitBW8` vs `R5-L3+L4-BiGray-SignSplitBW8-IC` (`2` seeds for $p \le 509$, `1` seed for $p \in \{733, 997, 1277\}$; `21` disjoint known-order solves) with OLS log-log exponent fits ($\beta_{\Phi_5,\text{R4}}$ vs $\beta_{\Phi_5,\text{R5}}$) [pcc:unverified].
3. **Suite 3 (`suite3_r5_signsplit_la_4way_head_to_head`)**: 4-way identical-matrix sparse linear algebra head-to-head (`ScalarB1`, `BlockB4`, `Frozen-R4-SGE-BW8`, `R5-SGE-SignSplitBW8`) across $p \in \{131, 257, 509, 733\}$ (`16` disjoint known-order solves) [pcc:unverified].
4. **Suite 4 (`suite4_r5_order_free_unimodular_k32`)**: Order-Free ($r = \text{None}$) unimodular $\pm 1$ $\mathbb{Z}$-SGE + CRT + Sign-Split $b = 8$ full-core kernel + zero-walk multi-target descent across $K \in \{1, 4, 16, 32\}$ on $p \in \{73, 131, 257\}$ (`159` disjoint order-free solves) [pcc:unverified].
5. **Suite 5 (`suite5_controls_and_oracles`)**: `3` independent-seed A/A pairs at $p = 257$ (`6` solves), `1` identical-seed deterministic replay pair at $p = 131$ (`2` solves), `10/10` negative/special-curve rejections, `4` `SignSplitCsr` bit-exact SpMV parity benchmarks (`N in {48, 72, 96, 128}`), and `4` Pellet–Stickelberger + Frobenius mixed-divisor oracle benchmarks (`p in {73, 131, 257, 509}`) [pcc:unverified].

## 4. Reproducibility & Replay Commands

```bash
cd research/hecdlp_pure_ic_r5_g5_20261213
CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-g5 TMPDIR=/Volumes/SSD990-2/tmp-r5 \
  cargo test --release --jobs 2 --config profile.test.debug=0 --config profile.release.debug=0
CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-g5 TMPDIR=/Volumes/SSD990-2/tmp-r5 \
  cargo clippy --all-targets --jobs 2 --config profile.dev.debug=0 --config profile.test.debug=0 -- -D warnings
rustfmt --edition 2021 --check src/*.rs src/bin/*.rs
/Volumes/SSD990-2/cargo-target-r5-g5/release/r5_g5_campaign --out /Volumes/SSD990-2/tmp-r5/verify_r5_g5.json
cmp -s receipts/r5_genus5_campaign.json /Volumes/SSD990-2/tmp-r5/verify_r5_g5.json
```
