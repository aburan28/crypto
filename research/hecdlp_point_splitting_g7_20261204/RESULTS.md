# Genus-7 (`g = 7`) Point Splitting & HECDLP Campaign Results

All figures below are measured directly from `receipts/genus7_campaign.json` (`295/295` coordinate-only `[d_hat] d1 == d2` verified recoveries across 5 Kummer primes `p in {31, 61, 151, 181, 211}` x 5 seeds + 2 general dense 16-coefficient shifted primes `p in {31, 61}` x 5 seeds) under the composite metric `FPM = fmul + fsqr + 10 * finv` [pcc:unverified].

## 1. Kummer Ladder (`y^2 = x^{15} + a`, `p == 1 mod 30`, 5 Seeds/Rung)

Exact Jacobian orders `#J(C_7)(F_p) = L_3(1) * L_5(1) * L_{15}(1)` computed in `u128`/`U256` via `Z[zeta_15]` Jacobi sums (`test_05` verifies `[#J] D == 0` on random divisors across all rungs up to `p = 271`) [pcc:unverified].

| `p` | `a` | `r` (`log2 r`) | `#J(C_7)(F_p)` (`log2`) | `Rho-Neg` (live) | `Rho-Auto30` (live) | `Rho` full `#J` (`O(p^{3.5})`) | `Baseline-IC-Deg1` | `Dense-B2` (`\|B_2\|`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 3 | 839,161 (19.68) | 62,100,431,483 (35.85) | 2,075,208 | 1,582,115 | 204,687,562 | 7,608,593 | 7,212,251 (195) |
| 61 | 2 | 23,046,841 (24.46) | 8,225,671,068,151 (42.90) | 17,053,319 | 3,477,474 | 3,150,284,431 | 15,087,766 | 89,341,638 (945) |
| 151 | 2 | 471,551,851 (28.81) | 1,773,978,063,462,000 (50.66) | 43,579,661 | 10,595,661 | 47,972,332,609 | 598,292,563 | capped (5,738) |
| 181 | 1 | 4,538,041 (22.11) | 5,813,897,068,462,080 (52.37) | 3,758,723 | 2,062,040 | 87,265,281,485 | 1,711,239,534 | capped (8,236) |
| 211 | 2 | 36,362,401 (25.12) | 21,611,541,376,967,179 (54.26) | 7,614,536 | 4,609,700 | 168,991,324,680 | 530,799,225 | capped (11,197) |

### Median Total Cold End-to-End `FPM` Across All Four Genus-7 Leads

| `p` | `Baseline-IC-Deg1` | `G7-L1-Quad1LP` | `G7-L1-Quad2LP-Tree` | `G7-L2-PencilSieve` | `G7-L3-Tuple8-SingleRed` | `G7-L3-Tuple8-Zeta15` (`cols`) | `G7-L4-DiffDescent-Implicit2Core` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 7,608,593 | 5,268,625 | 4,386,123 | 1,552,145 | 6,325,129 | **1,381,867** (2) | 4,483,361 |
| 61 | 15,087,766 | 12,006,821 | 9,473,581 | **1,820,075** | 15,417,667 | 2,045,194 (4) | 9,820,172 |
| 151 | 598,292,563 | 342,184,475 | 220,857,288 | 27,138,891 | 344,135,369 | **27,107,099** (5) | 218,759,137 |
| 181 | 1,711,239,534 | 718,163,522 | 400,794,944 | **42,164,263** | 554,395,387 | 52,273,545 (5) | 403,792,398 |
| 211 | 530,799,225 | 357,416,871 | 265,477,833 | **20,847,114** | 461,989,460 | 30,928,627 (8) | 267,117,106 |

## 2. Lead-by-Lead Scientific Findings

1. **Lead G7-L1 (`Quad-1LP` & `Quad-2LP` vs Dense Enge-Gaudry `B = 2`)**: At `p = 61`, dense `B = 2` (`945` columns) already explodes to `89,341,638 FPM` (`5.92x` slower than `Baseline-IC-Deg1`), and at `p = 151..211` its column count grows quadratically to `5,738..11,197` (`dense_b2_la_lower_bound_fpm` reaches `4.68e11 FPM` at `p = 211`) [pcc:unverified]. Keeping the main factor base strictly degree-1 (`<= 120` columns) and treating irreducible quadratics as signed large primes (`Quad-2LP` via Brent-Kung modular composition + zero-exponentiation Frobenius trace/norm splitting) lowers total E2E cost `2.71x` at `p = 151` (`598.29M -> 220.86M`), `4.27x` at `p = 181` (`1,711.24M -> 400.79M`), and `2.00x` at `p = 211` (`530.80M -> 265.48M`) [pcc:unverified].
2. **Lead G7-L2 (`G7-L2-PencilSieve` — Degree-8 Function-Pencil Sieve + Vieta Cofactors & Two-Step Target Descent)**: Eliminating Cantor group operations during relation collection breaks the `1/5040` walk wall decisively across every rung: `4.90x` below `Baseline-IC-Deg1` at `p = 31` (`1,552,145 FPM`), `8.29x` at `p = 61` (`1,820,075 FPM`, `49.09x` below `Dense-B2`, `9.37x` below live `Rho-Neg`, and `1.91x` below live `Rho-Auto30`), `22.05x` at `p = 151` (`27,138,891 FPM`, `1.61x` below live `Rho-Neg`), `40.58x` at `p = 181` (`42,164,263 FPM`), and `25.46x` at `p = 211` (`20,847,114 FPM`, `8,106.2x` below full-`#J` `O(p^{3.5})` Pollard rho `168.99B FPM`) [pcc:unverified]. Target descent walk steps drop from `2,924..14,481` (`Deg1`) to `4..25` steps [pcc:unverified].
3. **Lead G7-L3 (`G7-L3-Tuple8-SingleRed` & `G7-L3-Tuple8-Zeta15`)**: Amortized `7 + 1` single-reduction with lazy `v_1` evaluation cuts general-curve E2E cost `1.74x` at `p = 151` (`344.14M`) and `3.09x` at `p = 181` (`554.40M`) vs `Deg1` (and solves `60/60` dense 16-coefficient shifted general curves at `p in {31, 61}` with `G7-L2-PencilSieve` reaching `1,625,001 FPM` vs `8,262,800 FPM` for `Deg1` at `p = 31`) [pcc:unverified]. Adding `15x` `zeta_15` orbit folding collapses `FB_1` from `76..120` to `5..8` columns, reaching `1,381,867 FPM` at `p = 31` (`5.51x` below `Deg1`), `2,045,194 FPM` at `p = 61` (`7.38x` below `Deg1`, `8.34x` below `Rho-Neg`), `27,107,099 FPM` at `p = 151` (`22.07x` below `Deg1`, `1.61x` below `Rho-Neg`), `52,273,545 FPM` at `p = 181` (`32.74x` below `Deg1`), and `30,928,627 FPM` at `p = 211` (`17.16x` below `Deg1`) [pcc:unverified].
4. **Lead G7-L4 (`G7-L4-DiffDescent-Implicit2Core`)**: Bounded-weight slope-collision Nagao degree-drop target descent (`W_alpha + eps_1 P_i + eps_2 P_j` dropping Mumford degree `7 -> 6` in `O(|FB|)` ops/step) cuts individual-log descent FPM `14.76x` at `p = 151` (`6,341,185 -> 429,666 FPM`; walk steps `4,082 -> 28`), `15.24x` at `p = 181` (`22,378,257 -> 1,468,005 FPM`; walk steps `14,481 -> 100`), and `23.85x` at `p = 211` (`4,600,704 -> 192,923 FPM`; walk steps `2,924 -> 11`), while Implicit 2-Core unmaterialized Sparse Wiedemann preserves zero LP path-fill (`operator_nnz == raw_2core_nnz` on every rung) [pcc:unverified].

## 3. Controls & Verification Summary

- **A/A control (`p = 61`, `G7-L2-PencilSieve`, 5 paired seeds)**: `1,925,354` vs `1,995,734 FPM` (`ratio_a_over_b = 0.9647`) [pcc:unverified].
- **Negative controls**: `12/12` malformed/non-subgroup inputs cleanly rejected (`solved = false`, `witness = None`) [pcc:unverified].
- **Deterministic replay**: `10/10` solver methods at `p = 31` matched bitwise on witness, op counts, candidates, and relations [pcc:unverified].
- **KB receipts**: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`.
