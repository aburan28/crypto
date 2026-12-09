# Round-2 Pure Index Calculus (`IC-vs-IC`) Genus-7 Results

All figures below come directly from `receipts/r2_genus7_campaign.json` on strictly ordinary general asymmetric genus-7 curves (`Cartier-Manin rank = 7`, `Aut(C_7) = {+-1}`, `p in {31, 47, 61, 89}`, 5 seeds/rung, `FPM = fmul + fsqr + 10 * finv`) [pcc:unverified].

## 1. Multi-Rung IC-vs-IC Summary

| `p` | `CM rank` | `\|FB_1\|` | `R2-L2 Frozen-R1 Quad2LP` (256 cands) | `R2-L2 Bernstein M=64` (256 cands) | `R2-L3 Fresh Horner` (32 swaps) | `R2-L3 Gray-Code` (32 swaps) | `R2-L3 Phi_7 Plane Septic` (`FPM/rel`, rels) | `R2-L4 D_cap=0` LA FPM | `R2-L4 D_cap=3` LA FPM |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 7 | 19 | 100,064 | 395,322 | 4,256 | **3,922** | 11,648 (9) | 118,132 | **35,910** |
| 47 | 7 | 27 | 111,419 | 433,312 | 6,048 | **5,264** | 35,582 (5) | 151,812 | **34,784** |
| 61 | 7 | 36 | 120,248 | 451,144 | 8,064 | **6,732** | 252,446 (1) | 149,972 | **32,870** |
| 89 | 7 | 53 | 129,637 | 492,022 | 11,872 | **9,599** | 86,179 (7) | 150,708 | **31,418** |

## 2. Lead-by-Lead Findings

1. **R2-L1 (`SplitEvenPadeSieve`)**: Birational transformation to `Y^2 = F_{16}(X)` + Puiseux `Y_inf(X)` (`deg(F_{16} - Y_inf^2) <= 7`) + Half-GCD Pade reconstruction achieves exact degree `<= 7` residual norms (`B^2 F_{16} - V_pade^2 == u_ev * R_pade`) across all `800/800` trials (`200/rung`) on ordinary general genus-7 curves [pcc:unverified].
2. **R2-L2 (`BernsteinRemainderTree` vs `Frozen-R1-Quad2LP-IC`)**: Achieves `100%` decision parity with Frobenius `Quad2LP` across all 4 primes; with schoolbook `O(n^2)` polynomial multiplication at `|FB_1| = 19..53`, `M=64` costs `3.75x..3.95x` more FPM than direct degree-7 `x^p mod u`, establishing an honest negative crossover at small `p` without FFT/NTT arithmetic [pcc:unverified].
3. **R2-L3 (`GrayCodeSieve` + `Phi_7` 8-Nodal Plane-Septic `d(7) = 7`)**: Rank-1 Gray-code sliding-window evaluation beats fresh Horner across all 4 primes, reaching `1.24x` lower FPM at `p = 89` (`11,872 -> 9,599 FPM`) [pcc:unverified]. First-ever pure-Rust 8-nodal plane septics `D'_7` (`p_g = 15 - 8 = 7`, `8/8` nodes certified ordinary double points, `Delta_alpha = -4/35`) harvest valid Diem `2LP` line-section relations across all 4 primes (`11,648 FPM/rel` at `p = 31`, `86,179 FPM/rel` at `p = 89`) [pcc:unverified].
4. **R2-L4 (`BoundedDcap` + `OrderFree-CRT`)**: Bounded-degree `D_cap = 3` 2-core graph contraction cuts Sparse Wiedemann LA cost `3.29x` at `p = 31` (`118,132 -> 35,910`), `4.36x` at `p = 47`, `4.56x` at `p = 61`, and `4.80x` at `p = 89` (`150,708 -> 31,418 FPM`) [pcc:unverified]. Order-free multi-prime CRT Sparse Wiedemann left-kernel + rational reconstruction is verified (`order_free_crt_verified = true`) [pcc:unverified].

## 3. Controls & Audits

- **Negative controls**: `6/6` rejected (`j = 0`, `j = 1728`, isotrivial `x^{15} + a`, off-curve, identity, anomalous `r = p`) [pcc:unverified].
- **Zero non-IC audit**: `grep -rn -iE 'pollard|bsgs|baby_step|giant_step|kangaroo|pohlig|mitm' src/` returns `0` matches [pcc:unverified].
- **KB receipts**: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`.
