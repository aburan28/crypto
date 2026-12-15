# Round-4 Pure Index Calculus Protocol — Genus 5 (`g = 5`, `2026-12-10`)

## 1. Scope & Mandatory Scientific Invariants

This standalone zero-dependency Rust crate (`hecdlp_pure_ic_r4_g5_20261210`, `edition = "2021"`, empty `[dependencies]`) evaluates four Round-4 Pure Index Calculus leads for the genus-5 hyperelliptic curve discrete logarithm problem (`HECDLP`) over prime fields $\mathbb{F}_p$, benchmarked strictly IC-vs-IC against frozen Round-3 champions (`PR #7589`, building on Round-1 `PR #6927` and Round-2 `PR #7419`) [pcc:unverified].

Every solver, polynomial-splitting oracle, and benchmark suite enforces the following invariants:

1. **Pure Index Calculus Only**: Zero non-index-calculus algorithms appear anywhere in `src/` (zero baby-step giant-step, zero kangaroo or cycle-walk collision methods, zero subgroup decomposition shortcuts, and zero random or sequential group-walk target descent). All target decompositions proceed via zero-walk deterministic algebraic divisor shifts and Padé/adjoint function-field interpolation.
2. **Strictly Ordinary Non-Special Genus-5 Curves**: Every hyperelliptic curve $C_5: y^2 = f_{11}(x)$ and every polynomial-cubic $\Phi_5$ base cubic $h(x) = x^3 + a x + b$ passes `assert_ordinary_nonspecial_curve` and `assert_nonspecial_elliptic_or_cubic` before execution:
   - $\Delta(f_{11}) \not\equiv 0 \pmod p$, asymmetric coefficients enforcing $\mathrm{Aut}(C_5) = \{\pm 1\}$,
   - $5 \times 5$ Cartier–Manin / Hasse–Witt matrix rank equal to $5$ (strictly ordinary, non-supersingular),
   - $a \not\equiv 0 \pmod p$ and $b \not\equiv 0 \pmod p$ so $\Delta(h) = -4a^3 - 27b^2 \not\equiv 0 \pmod p$ and $j(h) \not\equiv 0, 1728 \pmod p$,
   - Non-anomalous Jacobian and subgroup orders ($\#J(C_5)(\mathbb{F}_p) \neq p^5$, $r \neq p$) and high multiplicative embedding degree ($k > 12$),
   - Strict sub-birthday algebraic factor-base bound $|\mathcal{B}| / \sqrt{r} < 0.50$ across every tested prime (`0.000116..0.031423` in the Round-4 ladder) [pcc:unverified].
3. **Secret-Free Coordinate-Only Solver API & End-to-End Verification**: All solver entry points (`solve_hecdlp_g5_r4`, `solve_phi5_r4`, `compare_la_3way_on_same_matrix`, `solve_order_free_multi_target_r4`) accept only public coordinates `(curve, D_1, D_2_or_targets, r_or_None, seed)` with zero access to the secret scalar $d$, and certify recovery via `[d_hat] D_1 == D_2` on $\mathrm{Jac}(C_5)(\mathbb{F}_p)$ [pcc:unverified].
4. **Honest Cold-Start Operation Accounting**: Every stage (`setup_ops`, `rel_ops`, `ind_ops`, `la_ops`, `verify_ops`) charges exact $\mathbb{F}_p$ and $\mathbb{Z}/r\mathbb{Z}$ operations to `OpCounter` under the unified cost metric:
   $$\mathrm{FPM} = \mathrm{fmul} + \mathrm{fsqr} + 10 \cdot \mathrm{finv}.$$
   In `R4-L1b`, every 64-bit auxiliary-prime modular multiplication inside the 2-prime and 3-prime Number-Theoretic Transforms and Garner Chinese Remainder reconstructions is charged `1 mul = 1 fmul`.
5. **Audit-Grade Disjoint Solve Ledger**: Top-level `"solve_accounting"` in `receipts/r4_genus5_campaign.json` partitions every verified coordinate-only discrete logarithm recovery into strictly disjoint buckets (`disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves = total_disjoint_dlp_solves`), separating non-DLP polynomial oracle benchmarks into `non_dlp_benchmark_runs` with zero double counting [pcc:unverified].

## 2. Prior Art & Knowledge-Base Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Gaudry / Diem degree-1 algebraic factor-base index calculus and double-large-prime smoothness frameworks on higher-genus Jacobians.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Algebraic point decomposition and hyperelliptic index calculus over $\mathbb{F}_p$.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao fall-degree rational interpolation and Padé polynomial cancellation on hyperelliptic models.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Poincaré abelian variety decomposition and geometric projection floors for cover maps.
- Prior workspace rounds: Round 1 (`PR #6927`), Round 2 (`PR #7419`), Round 3 (`PR #7589`).

## 3. Verification & Reproducibility Commands

All builds and replays must direct artifacts and temporary files to `/Volumes/SSD990-2`:

```bash
cd /Volumes/SSD990/hecdlp-g5/research/hecdlp_pure_ic_r4_g5_20261210

CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g5 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g5 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --config profile.dev.debug=0 -- -D warnings

/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs src/bin/*.rs

CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g5 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Volumes/SSD990-2/cargo-target-r4-g5/release/r4_g5_campaign \
  --out /Volumes/SSD990-2/tmp-r4/verify_r4_g5.json
cmp -s receipts/r4_genus5_campaign.json /Volumes/SSD990-2/tmp-r4/verify_r4_g5.json
rm -f /Volumes/SSD990-2/tmp-r4/verify_r4_g5.json
```
