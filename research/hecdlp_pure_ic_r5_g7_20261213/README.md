# `hecdlp_pure_ic_r5_g7_20261213`

Standalone zero-dependency pure-Rust (`#![forbid(unsafe_code)]`, `edition = "2021"`) Round-5 Pure Index Calculus (`IC-vs-IC`) crate for strictly ordinary general asymmetric genus-7 curves (`C_7 : y^2 = f_{15}(x)` and 8-nodal plane septics `Phi_7`) [pcc:unverified].

## Modules
- `src/fast_km_jac7.rs`, `src/khuri_makdisi.rs`, `src/plane_septic.rs`: **R5-L2a** Minimal-degree `d_0 = 15 = 2g + 1` Pre-Factored Kamal–Khuri–Makdisi Jacobian `FastKmJac7` (`dim = (9, 24, 39)`, `m_eval = 80`) + primitive-cofactor Garner CRT & single-pass Known-Order live coordinate-only `J(D'_7)(F_p)` DLP solver across `p in {89, 107, 127, 149}` (`11.851x` faster `add` and `13.377x` faster Order-Free DLP vs Frozen-R4 `KmJacobian7` at `p = 127`) [pcc:unverified].
- `src/adjoint_cubic.rs`: **R5-L2b** 2-Hit 8-Node Adjoint Cubic Slope Bucketing (`deg 7 -> deg 5 -> deg 3`) via 4-point nodal resultant interpolation + 5th-point Bezout check + `0-finv` Pellet–Stickelberger `deg 3` prefilter [pcc:unverified].
- `src/pellet.rs`, `src/ntt.rs`: **R5-L1** Division-free Pellet–Stickelberger discriminant-parity prefilter (`49.8%`–`52.6%` early reject) + scaled 2-prime NTT remainder tree (`1.120x`–`1.365x` over Schoolbook at `p in {1009, 2053, 4099}, M = 1024`, `1 mul = 1 fmul`) [pcc:unverified].
- `src/linalg.rs`, `src/solvers.rs`, `src/kedlaya.rs`: **R5-L3 & R5-L4** Zero-walk 8-tuple / FB-tree IC, 2D Bi-Gray Split-Even Sieve, Exact Markowitz SGE (`111 -> 32` cols), Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction Adaptive `b = 4 / 8 / 16` Block Wiedemann (`0` Gaussian fallback, `2.717x` lower LA FPM on real `p = 41` 2-core), and Unimodular `Z`-SGE Order-Free Multi-Target `K in {1, 4, 16, 32}` CRT (`29.348x` amortization at `K = 32`) [pcc:unverified].
- `src/bin/r5_g7_campaign.rs`: Deterministic campaign runner (`--out <path>`) emitting `receipts/r5_g7_campaign.json` (`36.2s` runtime, `0`-byte bitwise replay diff) [pcc:unverified].

See [PROTOCOL.md](PROTOCOL.md) and [RESULTS.md](RESULTS.md). Prior art / KB receipts: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, Round-1 `crypto#6929`, Round-2 `crypto#7421`, Round-3 `crypto#7591`, Round-4 `crypto#8106` [pcc:unverified].
