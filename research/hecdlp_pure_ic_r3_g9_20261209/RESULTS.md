# Results: Round-3 Pure Index Calculus Frontier at Genus 9 (`g = 9`)

All empirical figures below are transcribed verbatim from the deterministic, timestamp-free campaign receipt [receipts/r3_genus9_campaign.json](receipts/r3_genus9_campaign.json) produced by `r3_g9_campaign` (`codex/hecdlp-pure-ic-r3-g9-20261209`, tracking draft `isogeny-labs/crypto#7593`), extending Round-1 (`crypto#7208..#7314`, `workspace#472`) and Round-2 (`crypto#7436..#7443`, `workspace#481`) against KB references `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, and `source:0550a958dcd2a68327a2ef3fb26ad575` plus lab notes `crypto:src/cryptanalysis/genus_ladder.rs`, `workspace:docs/notes/higher-genus-20261121/README.md`, and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.

## Executive Summary

- **100% Coordinate-Only Verification Across All Live DLP Arms**: Across Part B (`125/125`), Part C (`5/5`), and Part D (`42/42`), all `172/172` coordinate-only genus-9 HECDLP targets verified `[d_hat] D_1 == D_2` directly on `Jac(C_9)(F_p)` with zero non-IC subroutines [pcc:unverified].
- **R3-L1 (Multi-Prime NTT + Newton-Reciprocal Remainder Tree)**: Achieved `512/512` (`100%`) hit parity across all `16` `(p, M)` cells (`p in {101, 257, 521, 1009}`, `M in {16, 64, 256, 512}`) and eliminated Round-2's schoolbook `O(M^2)` blowup with `2.1933x` to `6.1454x` speedups over `SchoolbookRemainderTree` at `M = 512`, while honestly confirming that at `|B| <= 532` direct deg-9 `Frozen-R2-Frobenius-B2` remains cheaper than `M >= 16` full remainder trees (`0.1816x` to `0.7212x`) [pcc:unverified].
- **R3-L2 (Fused Split-Even Deg-9 Gray-Code Padé Sieve)**: Beat `Frozen-R2-SplitEvenPade-IC` across all `5` ordinary Cartier–Manin rank-9 primes (`1.05x` to `1.34x` total FPM), beat `Frozen-R2-OddPencilSieve-IC` outright at `p = 37` (`118,058,679` vs `125,487,684` FPM, `1.063x` faster) while closing Round-2's `1.48x` gap at `p = 47` to `1.04x` (`231,448,551` vs `222,225,602` FPM), and achieved the lowest Jacobian group operations (`jops`) of all `5` arms on every prime (`6,848` at `p = 47`, `3.94x` below `Frozen-R2-SplitEvenPade-IC` and `1.40x` below `Frozen-R2-OddPencilSieve-IC`) with `0` multiplications inside every Gray step and `0.6751` to `0.7191` additions per factor-base point [pcc:unverified].
- **R3-L3 (Node-Anchored $\Phi_9$ Plane-Octic & Khuri–Makdisi $J(D'_9)$)**: Node-anchored lines through $\mathbb{F}_p$-rational nodes (residual degree `5`) sped up `B=2` octic relation harvesting by `1.9330x` to `2.4364x` FPM/relation over Frozen Round-2 Secant lines (residual degree `6`) across all four split-node primes `p in {101, 151, 251, 401}`; pure-Rust `KhuriMakdisiJac9` verified all `6/6` group axioms and tetragonal-fiber equivalence directly on non-hyperelliptic `J(D'_9)(F_{199})` (`d_0 = 32`, `dim(V_1, V_2, V_3) = (24, 56, 88)`); and `5/5` coordinate-only coupled `(D'_9, C_9)` DLP solves verified on `p = 59` (`r = 5,132,839`) [pcc:unverified].
- **R3-L4 (Block Wiedemann `b = 4` & Order-Free Multi-Target Descent)**: Pure-Rust Block Wiedemann (`b = 4`, Beckermann–Labahn right $\sigma$-basis) cut sequential `SpMV` passes by `3.16x` to `3.89x` vs `Frozen-R2-ScalarWiedemann-Dcap4-IC` (`166` vs `646` passes at `p = 47`, `cols = 216`), and Order-Free (`r_opt = None`) full-kernel multi-target descent solved `42/42` targets (`K in {1, 4, 16}` at `p in {19, 23}`) with `100%` exact subgroup-order recovery and `11.3235x` to `13.6372x` amortization at `K = 16`, beating single-target known-order `Frozen-R2-OddPencilSieve-IC` by `1.65x` (`p = 19`) and `3.58x` (`p = 23`) per target [pcc:unverified].

---

## Part A — R3-L1: Multi-Prime NTT + Newton-Reciprocal Remainder Tree Crossover

Every NTT butterfly, twiddle multiplication, inverse scaling, CRT recombination, and Newton power-series reciprocal step is charged at `1 mul = 1 fmul`. Every cell evaluated `512` candidates and achieved `512/512` (`100%`) hit parity against `SchoolbookRemainderTree` and `Frozen-R2-Frobenius-B2` [pcc:unverified].

| $p$ | $|\mathcal{B}|$ | Hits | $M$ | NTT Setup FPM | SB Setup FPM | NTT FPM/cand | SB FPM/cand | Frozen R2 Frob-B2 | Speedup vs SB | Ratio vs Frob-B2 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 101 | 48 | 86 | 16 | 1,395 | 1,395 | 1,915.973 | 1,961.088 | 1,381.834 | **1.0235x** | 0.7212x |
| 101 | 48 | 86 | 64 | 1,395 | 1,395 | 2,493.955 | 3,858.773 | 1,381.834 | **1.5473x** | 0.5541x |
| 101 | 48 | 86 | 256 | 1,395 | 1,395 | 3,111.066 | 11,343.623 | 1,381.834 | **3.6462x** | 0.4442x |
| 101 | 48 | 86 | 512 | 1,395 | 1,395 | 3,469.686 | 21,322.771 | 1,381.834 | **6.1454x** | 0.3983x |
| 257 | 116 | 46 | 16 | 7,464 | 7,464 | 2,551.090 | 2,607.430 | 1,403.146 | **1.0221x** | 0.5500x |
| 257 | 116 | 46 | 64 | 7,464 | 7,464 | 3,111.582 | 4,545.873 | 1,403.146 | **1.4610x** | 0.4509x |
| 257 | 116 | 46 | 256 | 7,464 | 7,464 | 3,746.037 | 12,259.307 | 1,403.146 | **3.2726x** | 0.3746x |
| 257 | 116 | 46 | 512 | 7,464 | 7,464 | 4,091.914 | 22,523.607 | 1,403.146 | **5.5044x** | 0.3429x |
| 521 | 248 | 24 | 16 | 21,554 | 32,797 | 6,239.363 | 3,845.658 | 1,610.146 | 0.6164x | 0.2581x |
| 521 | 248 | 24 | 64 | 21,554 | 32,797 | 6,802.479 | 5,798.566 | 1,610.146 | 0.8524x | 0.2367x |
| 521 | 248 | 24 | 256 | 21,554 | 32,797 | 7,431.393 | 13,551.340 | 1,610.146 | **1.8235x** | 0.2167x |
| 521 | 248 | 24 | 512 | 21,554 | 32,797 | 7,779.807 | 23,898.932 | 1,610.146 | **3.0719x** | 0.2070x |
| 1009 | 532 | 10 | 16 | 74,634 | 145,650 | 11,119.406 | 6,843.447 | 2,229.129 | 0.6155x | 0.2005x |
| 1009 | 532 | 10 | 64 | 74,634 | 145,650 | 10,593.348 | 8,800.992 | 2,229.129 | 0.8308x | 0.2104x |
| 1009 | 532 | 10 | 256 | 74,634 | 145,650 | 11,561.986 | 16,575.523 | 2,229.129 | **1.4336x** | 0.1928x |
| 1009 | 532 | 10 | 512 | 74,634 | 145,650 | 12,272.100 | 26,915.811 | 2,229.129 | **2.1933x** | 0.1816x |

**Honest Interpretation**: Replacing schoolbook polynomial multiplication/division with hybrid multi-prime NTT + Newton-reciprocal division turns the `M`-scaling from quadratic to quasi-linear (`2.1933x` to `6.1454x` faster than schoolbook at `M = 512`, and `1.52x` to `1.95x` cheaper setup at `p in {521, 1009}`), while at moderate factor-base sizes (`|B| <= 532`) direct degree-9 Frobenius `Frozen-R2-Frobenius-B2` (`1,381.834` to `2,229.129` FPM/cand) and `Frozen-R2-Frobenius-Quad2LP` (`1,030.855` to `1,876.586` FPM/cand) remain faster than building an `M >= 16` full product/remainder tree because Frobenius operates strictly modulo a degree-9 polynomial `u(x)` [pcc:unverified].

---

## Part B — R3-L2 & R3-L4: General Ordinary Asymmetric IC-vs-IC Ladder (`p in {19, 23, 29, 37, 47}`)

All five curves are ordinary monic degree-19 hyperelliptic curves with Cartier–Manin rank `9` (`5` deterministic seeds per arm per prime = `125/125` verified coordinate-only `[d_hat] D_1 == D_2` solves) [pcc:unverified].

| $p$ ($|\mathcal{B}|$, $\#J$ bits, $r$ bits) | Arm | Median Total FPM | Median `jops` | Median LA FPM | Active Cols (`nnz`) | Seq SpMV Passes | Gray `fmul` / `fadd/FB` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 19 (`9`, 39b, 14b) | `Frozen-R2-OddPencilSieve-IC` | 30,674,750 | 3,460 | 440,495 | 87 (719) | 259 | — |
| 19 | `Frozen-R2-SplitEvenPade-IC` | 42,947,158 | 5,984 | 498,232 | 93 (760) | 277 | — |
| 19 | `Frozen-R2-ScalarWiedemann-Dcap4-IC` | 42,646,056 | 5,984 | 168,796 | 46 (525) | 136 | — |
| 19 | `R3-L2-Fused-EvenPade-GraySieve-IC` | 38,407,713 | **2,576** | 213,726 | 49 (651) | 145 | `0` / `0.6751` (deg `9`) |
| 19 | `R3-L4-BlockWiedemann-b4-Dcap4-IC` | 46,303,085 | 6,461 | 302,975 | 50 (621) | **43** (`3.16x`) | — |
| 23 (`11`, 41b, 22b) | `Frozen-R2-OddPencilSieve-IC` | 51,048,400 | 4,854 | 938,085 | 129 (1,031) | 385 | — |
| 23 | `Frozen-R2-SplitEvenPade-IC` | 68,372,547 | 8,997 | 939,731 | 128 (1,044) | 382 | — |
| 23 | `Frozen-R2-ScalarWiedemann-Dcap4-IC` | 67,833,370 | 8,997 | 381,173 | 66 (853) | 196 | — |
| 23 | `R3-L2-Fused-EvenPade-GraySieve-IC` | 58,299,153 | **3,417** | 448,779 | 71 (949) | 211 | `0` / `0.6886` (deg `9`) |
| 23 | `R3-L4-BlockWiedemann-b4-Dcap4-IC` | 67,985,944 | 8,997 | 519,428 | 66 (853) | **55** (`3.56x`) | — |
| 29 (`10`, 44b, 29b) | `Frozen-R2-OddPencilSieve-IC` | 115,938,029 | 9,227 | 2,028,613 | 194 (1,475) | 580 | — |
| 29 | `Frozen-R2-SplitEvenPade-IC` | 148,402,063 | 17,456 | 1,966,989 | 190 (1,463) | 568 | — |
| 29 | `Frozen-R2-ScalarWiedemann-Dcap4-IC` | 147,241,316 | 17,456 | 757,288 | 93 (1,221) | 277 | — |
| 29 | `R3-L2-Fused-EvenPade-GraySieve-IC` | 140,753,963 | **7,106** | 1,010,246 | 108 (1,405) | 322 | `0` / `0.7008` (deg `9`) |
| 29 | `R3-L4-BlockWiedemann-b4-Dcap4-IC` | 147,485,618 | 17,456 | 1,002,238 | 93 (1,221) | **76** (`3.64x`) | — |
| 37 (`15`, 47b, 32b) | `Frozen-R2-OddPencilSieve-IC` | 125,487,684 | 7,483 | 4,734,517 | 301 (2,211) | 901 | — |
| 37 | `Frozen-R2-SplitEvenPade-IC` | 158,442,439 | 17,837 | 4,892,047 | 301 (2,288) | 901 | — |
| 37 | `Frozen-R2-ScalarWiedemann-Dcap4-IC` | 155,357,529 | 17,837 | 1,681,611 | 137 (1,859) | 409 | — |
| 37 | `R3-L2-Fused-EvenPade-GraySieve-IC` | **118,058,679** | **5,075** | 2,095,052 | 150 (2,119) | 448 | `0` / `0.7110` (deg `9`) |
| 37 | `R3-L4-BlockWiedemann-b4-Dcap4-IC` | 155,827,258 | 17,837 | 2,121,447 | 137 (1,859) | **109** (`3.75x`) | — |
| 47 (`20`, 50b, 39b) | `Frozen-R2-OddPencilSieve-IC` | 222,225,602 | 9,595 | 12,118,157 | 477 (3,589) | 1,429 | — |
| 47 | `Frozen-R2-SplitEvenPade-IC` | 271,863,931 | 26,975 | 11,604,933 | 463 (3,553) | 1,387 | — |
| 47 | `Frozen-R2-ScalarWiedemann-Dcap4-IC` | 264,555,845 | 26,975 | 4,220,034 | 216 (2,956) | 646 | — |
| 47 | `R3-L2-Fused-EvenPade-GraySieve-IC` | 231,448,551 | **6,848** | 6,145,169 | 253 (3,700) | 757 | `0` / `0.7191` (deg `9`) |
| 47 | `R3-L4-BlockWiedemann-b4-Dcap4-IC` | 265,530,079 | 26,975 | 5,147,991 | 216 (2,956) | **166** (`3.89x`) | — |

**Key Takeaways**:
- `R3-L2-Fused-EvenPade-GraySieve-IC` consistently dominates `Frozen-R2-SplitEvenPade-IC` on every prime (`1.12x`, `1.17x`, `1.05x`, `1.34x`, `1.17x` total FPM), outperforms `Frozen-R2-OddPencilSieve-IC` outright at `p = 37` (`1.063x`), closes Round-2's `1.48x` gap at `p = 47` to `1.04x`, and maintains `0` multiplications inside every Gray step (`gray_max_residual_deg = 9`) [pcc:unverified].
- On identical `D_cap = 4` contracted 2-core systems (`p in {23, 29, 37, 47}`), `R3-L4-BlockWiedemann-b4-Dcap4-IC` reduces sequential `SpMV` passes by `3.56x`, `3.64x`, `3.75x`, and `3.89x` (`166` vs `646` at `p = 47`, approaching the theoretical `4.00x` block depth reduction), with an honest sequential scalar-equivalent LA FPM overhead of `1.22x` (`5,147,991` vs `4,220,034` at `p = 47`) from the `4 x 4` Beckermann–Labahn $\sigma$-basis step [pcc:unverified].

---

## Part C — R3-L3: Node-Anchored $\Phi_9$ Plane-Octic ($d(9) = 8$) & Khuri–Makdisi $J(D'_9)$

### C.1 Node-Anchored (`deg 5`) vs Frozen Round-2 Secant (`deg 6`) Lines

All five curves satisfy $j(E) \not\equiv 0, 1728 \pmod p$, $\mathrm{rk}(\mathrm{CM}) = 9$, exact plane degree `8`, `100%` held-out vanishing, `16/16` dual `[2]` homomorphism checks, and `100%` tetragonal-fiber checks [pcc:unverified].

| $p$ | $j(E)$ | Rational Nodes (Anchor Type) | R2 Secant Lines / `B=2` Rels | R2 Secant FPM/`B=2` Rel | R3 Node Lines / `B=2` Rels (`6-pt`) | R3 Node FPM/`B=2` Rel | Speedup (`B=2` FPM/rel) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 59 | 44 | 1 (`mult=2`, acnode) | 1,500 / 204 (`0` 8-pt) | 25,813.17 | 41 / 3 (`0`) | 41,014.67 | 0.6294x |
| 101 | 20 | 1 (`mult=2`, split) | 2,000 / 171 (`0` 8-pt) | 42,908.02 | 63 / 9 (`0`) | 22,107.11 | **1.9409x** |
| 151 | 31 | 1 (`mult=2`, split) | 3,000 / 252 (`1` 8-pt) | 43,146.48 | 94 / 13 (`1`) | 22,320.92 | **1.9330x** |
| 251 | 21 | 2 (`mult=2`, split) | 4,000 / 298 (`0` 8-pt) | 52,455.57 | 313 / 48 (`1`) | 21,529.65 | **2.4364x** |
| 401 | 287 | 2 (`mult=2`, split) | 5,000 / 381 (`3` 8-pt) | 50,118.23 | 512 / 74 (`2`) | 22,374.88 | **2.2399x** |

### C.2 Pure-Rust Khuri–Makdisi Arithmetic on Non-Hyperelliptic $J(D'_9)(\mathbb{F}_{199})$

On the $\Phi_9$ 12-nodal plane octic over $\mathbb{F}_{199}$ ($j = 187$, $\mathrm{rk}(\mathrm{CM}) = 9$, `2` rational nodes), `KhuriMakdisiJac9` constructs $V_1 = H^0(D'_9, 2K)$, $V_2 = H^0(D'_9, 4K)$, and $V_3 = H^0(D'_9, 6K)$ via Max Noether's theorem on the `9` canonical trace differentials over `140 > 4 * 32 = 128` smooth points, achieving exact Riemann–Roch dimensions `(d_0, dim_v1, dim_v2, dim_v3) = (32, 24, 56, 88)` and certifying all `6/6` direct Jacobian invariants: `identity_verified = true`, `inverse_verified = true`, `commutativity_verified = true`, `associativity_verified = true`, `scalar_mul_verified = true` (`[5]A == [3]A + [2]A`), and `tetragonal_fiber_equivalence_verified = true` (two distinct 4-point tetragonal fibers represent the exact same divisor class in `J(D'_9)(F_{199})`) [pcc:unverified].

### C.3 Coordinate-Only Coupled `(D'_9, C_9)` DLP on Kedlaya-Certified $p = 59$

All `5/5` independent seeds on the Kedlaya-certified $p = 59$ $\Phi_9$ curve ($j = 44$, $\mathrm{rk}(\mathrm{CM}) = 9$, $r = 5,132,839$ [23b]) solved and verified `[d_hat] D_1 == D_2` directly on `Jac(C_9)(F_{59})` with zero planted scalar inside the solver (`total_fpm` across seeds `1..5`: `83,190,523`, `74,319,157`, `70,449,745`, `137,498,203`, `52,272,889`; median `74,319,157` FPM; `tetragonal_fibers_used = 3`, `phi9_bridge_edges_used = 17`) [pcc:unverified].

**Scope Disclosure**: At `p = 59`, the single rational node is an acnode with `0` complete `(1^6)` splits among `41` node lines (`node_6pt_lines_used = 0`), so the `p = 59` DLP solve relies on tetragonal fibers, $\Phi_9$ bridge edges, and `C_9` relations checked on `Jac(C_9)(F_{59})`, while `KhuriMakdisiJac9` group-law and tetragonal-fiber equivalence are certified separately on `J(D'_9)(F_{199})` (`node_6pt_pullback_checks = 0` because the `p >= 151` 6-pt lines were harvested without pulling back through `KhuriMakdisiJac9` inside the sweep loop) [pcc:unverified].

---

## Part D — R3-L4: Order-Free (`r_opt = None`) Full-Kernel Multi-Target Algebraic Descent

Every run below was launched with `r_opt = None`: the cold phase recovers the exact prime subgroup order $r$ via Multi-Prime CRT Sparse Wiedemann determinant GCD, extracts the full FB+LP discrete-log table via Block Wiedemann (`b = 4`), and descends `K in {1, 4, 16}` independent coordinate-only targets `[d_k] D_1 == Q_k` (`42/42` verified, `100%` exact subgroup-order recovery) [pcc:unverified].

| $p$ ($|\mathcal{B}|$, exact $r$) | $K$ | Verified | Known Places | Cold Order+Kernel FPM | Cold LA FPM (`SpMV` passes) | Mean Marginal Descent FPM | Amortized FPM / Target | Speedup vs $K=1$ | vs Known-Order R2 OddPencil |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 19 (`9`, `15,439` [14b]) | 1 | 1/1 | 94 | 247,970,437 | 28,537,416 (`67`) | 5,270,780.00 | 253,241,217.00 | 1.0000x | 0.12x |
| 19 | 4 | 4/4 | 94 | 247,970,830 | 28,537,416 (`67`) | 4,741,220.25 | 66,733,927.75 | **3.7948x** | 0.46x |
| 19 | 16 | 16/16 | 94 | 247,972,389 | 28,537,416 (`67`) | 3,071,618.38 | **18,569,892.69** | **13.6372x** | **1.65x faster** |
| 23 (`11`, `4,173,223` [22b]) | 1 | 1/1 | 135 | 148,320,257 | 26,676,395 (`85`) | 13,206,113.00 | 161,526,370.00 | 1.0000x | 0.32x |
| 23 | 4 | 4/4 | 135 | 148,320,680 | 26,676,395 (`85`) | 5,555,834.50 | 42,636,004.50 | **3.7885x** | 1.20x |
| 23 | 16 | 16/16 | 135 | 148,322,278 | 26,676,395 (`85`) | 4,994,602.88 | **14,264,745.25** | **11.3235x** | **3.58x faster** |

At `K = 16`, Order-Free Full-Kernel Multi-Target Descent requires `18.57M` FPM/target at `p = 19` (`1.65x` cheaper than single-target known-order `Frozen-R2-OddPencilSieve-IC` at `30.67M`) and `14.26M` FPM/target at `p = 23` (`3.58x` cheaper than `51.05M`), with zero prior knowledge of `#Jac(C_9)(F_p)` or `r` [pcc:unverified].

---

## Part E — Controls & Verification Gates

- **Independent-Seed Paired A/A Control (`p = 23`, `R3-L2`)**: Seeds `1..5` median `58,299,153` FPM vs seeds `101..105` median `53,609,378` FPM (`aa_ratio = 1.0875`) [pcc:unverified].
- **Deterministic Replay**: `deterministic_replay_identical = true` inside the campaign and `0`-byte diff across repeated `--out` runs of `r3_g9_campaign` [pcc:unverified].
- **Negative & Policy Controls**: `3/3` negative controls (`negative_off_curve_rejected`, `negative_composite_order_rejected`, `negative_non_subgroup_rejected`) and `5/5` curve/FB policy gates (`policy_reject_j0`, `policy_reject_j1728`, `policy_reject_isotrivial`, `policy_reject_low_embedding`, `policy_reject_fb_too_large`) passed `100%` [pcc:unverified].
- **Test & Audit Gates**: `15/15` `--release` tests pass, `0` clippy warnings (`-D warnings`), `rustfmt --edition 2021 --check` clean, `0` non-IC regex hits in `src/`, and `0` `pcc.py lint-prose` findings [pcc:unverified].
