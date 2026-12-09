# Round-2 Pure Index Calculus (`IC-vs-IC`) Genus-7 (`g = 7`) Protocol

## 1. Mandatory Pure-IC & Ordinary General-Curve Constraints

This crate (`research/hecdlp_pure_ic_r2_g7_20261208/`, PR `#7421`) enforces strictly ordinary, non-special, general asymmetric genus-7 curves (`C_7 : y^2 = f_{15}(x)`, `Aut(C_7) = {+-1}`, Cartier-Manin / Hasse-Witt rank `= 7`) and **100% Pure Index Calculus** (zero generic collision-walk primitives anywhere in `src/`) [pcc:unverified].

- Programmatic guards (`Curve7::try_new_ordinary_general`, `Curve7::validate_order_non_degenerate`, `assert_ordinary_nonspecial_elliptic`) reject `j = 0`, `j = 1728`, singular (`Delta = 0`), isotrivial (`y^2 = x^{15} + a`, `y^2 = x^{15} + a x`, or `< 3` non-zero interior coefficients), non-ordinary (Cartier-Manin rank `< 7`), anomalous (`#J = p^7` or `r = p`), and low-embedding-degree (`p^k = 1 mod r` for `1 <= k <= 12`) inputs [pcc:unverified].
- Cited KB receipts: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`. Round-1 reference: `crypto#6929` (merged in `crypto#7208..7314`).

## 2. Four Round-2 Pure-IC Leads

1. **R2-L1 (`SplitEvenPadeSieve`)**: Birational transformation of general `y^2 = f_{15}(x)` via `(x_0, y_0)` (`y_0 != 0`) to monic split even-degree `Y^2 = F_{16}(X)` with Puiseux series `Y_inf(X) = X^8 + ... + c_0` (`deg(F_{16} - Y_inf^2) <= 7`) and Half-GCD / Pade reconstruction `r == B * (v - Y_inf) (mod u)` (`deg B <= 3`), producing residual norm `R_pade = (B^2 F_{16} - (B Y_inf + r)^2) / u` of degree `<= 7` [pcc:unverified].
2. **R2-L2 (`BernsteinRemainderTree`)**: Cold-setup product tree `P_B(x) = prod_{x_i in B} (x - x_i)` propagated down a binary subproduct tree `T_U` of `M in {8, 16, 32, 64}` candidate Mumford polynomials, benchmarked head-to-head against `Frozen-R1-Quad2LP-IC` [pcc:unverified].
3. **R2-L3 (`GrayCodeSieve` + `Phi_7` Plane-Septic `d(7) = 7`)**: Rank-1 Gray-code sliding-window sieve update `u_new(x) = u_old(x) * (x - x_new)/(x - x_old)` via Montgomery batch inversion, plus first-ever pure-Rust construction of 8-nodal plane septics `D'_7 subset P^2` (`p_g = C(6,2) - 8 = 7`, `Delta_alpha = -4/35`) and Diem `2LP` line-section harvesting [pcc:unverified].
4. **R2-L4 (`BoundedDcap` + `OrderFree-CRT`)**: Bounded-degree `D_cap in {0, 2, 3, 4}` 2-core graph contraction before Sparse Wiedemann, plus order-free multi-prime CRT Sparse Wiedemann left-kernel & rational reconstruction [pcc:unverified].

## 3. Controls & Gates

- 4 canonical ordinary general primes `p in {31, 47, 61, 89}`, 5 paired seeds/rung, `FPM = fmul + fsqr + 10 * finv`.
- A/A paired-seed control (`p = 61`), 6 negative controls (special `j=0, 1728`, isotrivial `x^{15}+a`, off-curve, identity, anomalous), deterministic bitwise replay, `cargo test --release`, `cargo clippy --all-targets -- -D warnings`, `rustfmt --check`, zero-non-IC `grep` audit, and `pcc.py lint-prose` (`0 findings`) [pcc:unverified].
