# Round-3 Genus-7 Pure Index Calculus Protocol

## Scope & Mandatory Constraints
- **Strictly Ordinary General Asymmetric Curves (`g = 7`)**: Every hyperelliptic curve `C_7 : y^2 = f_{15}(x)` over `F_p` is programmatically checked for squarefreeness, full `Cartier-Manin rank = 7`, asymmetry (`Aut(C_7) = {+-1}`), `|FB| < 0.5 * sqrt(r)`, non-anomalous order, and embedding degree `k > 12`; elliptic/cubic special invariants `j = 0, 1728` and isotrivial `y^2 = x^{15} + a` are programmatically rejected [pcc:unverified].
- **100% Pure Index Calculus & Pure Rust**: Zero non-IC algorithms anywhere in `src/` (`0` grep hits for `pollard|bsgs|baby_step|giant_step|kangaroo|pohlig|mitm|\brho\b`). Exact `#J(C_7)(F_p)` for `p in {17, 23, 31, 41, 53}` is certified via pure-algebraic Kedlaya Monsky–Washnitzer `p`-adic cohomology (`src/kedlaya.rs`). Zero external crates (`[dependencies]` empty, `edition = "2021"`).
- **Coordinate-Only HECDLP & Honest Cost Accounting**: Every solver receives only `(curve, d1, d2_or_targets, r_or_none, seed)` with zero secret leakage, charges `FPM = fmul + fsqr + 10 * finv` across all phases (including every 2-prime NTT butterfly, twiddle, Garner CRT, and Newton-reciprocal multiplication at `1 mul = 1 fmul`), and verifies `[d_hat] D_1 == D_2` before returning `solved = true` [pcc:unverified].

## 4 Round-3 Leads Benchmarked IC-vs-IC Against Frozen Round-2 Baselines
1. **R3-L1**: 2-Prime NTT (`P1 = 998244353`, `P2 = 1004535809`) + Newton-Reciprocal Remainder Tree (`src/ntt.rs`) vs `Frozen-R2-Schoolbook-RemTree` and `Frozen-R2-Frobenius-Quad2LP` across `p in {257, 509, 1009}` and `M in {16, 64, 256, 512}`.
2. **R3-L2**: Fused Split-Even (`Y^2 = F_{16}(X)`) Degree-`<= 7` Gray-Code Padé Norm Sieve vs `Frozen-R2-OddGrayCodeSieve-IC` and `Frozen-R2-SplitEvenPade-IC` at `p = 41` (`3` seeds each) + Kedlaya multi-rung E2E (`p in {23, 31, 41, 53}`).
3. **R3-L3**: Node-Anchored (`deg 7 -> deg 5`, `42x` theoretical yield) Line-Pencil Sieve + live coordinate-only `J(D'_7)` DLP on 8-nodal `Phi_7` plane septics (`d(7) = 7, delta = 8, Delta_alpha = -4/35`) across `p in {31, 47, 61, 89}`.
4. **R3-L4**: Pure-Rust Block Wiedemann (`b = 4`) on real harvested `Jac(C_7)(F_{41})` `D_cap = 3` 2-core matrices + Order-Free (`r = None`) Multi-Target (`K in {1, 4, 16}`) HECDLP on `Jac(C_7)(F_{17})`.
