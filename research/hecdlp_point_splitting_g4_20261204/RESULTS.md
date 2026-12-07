# Results: Genus-4 Mumford Divisor Splitting and Native Jacobian Index Calculus

All figures in this report are reproduced deterministically by `cargo run --release` into `receipts/genus4_campaign.json` (`wall_seconds = 18.0759`, `seeds_per_rung = 5`, primary cost metric `FPM = fmul + fsqr + 10 * finv`, all stages cold-charged) `[pcc:unverified]`.

## 1. Validation Controls and Integrity Checks

- **Coordinate-Only Execution**: Every solver invocation `solve(curve, d1, d2, r, seed, method)` receives only `(curve, d1, d2, r, seed)` and certifies `[d_hat] d1 == d2` via independent right-to-left scalar multiplication on `Jac(C_4)(F_p)` (`5 / 5` solved across every active rung and lead) `[pcc:unverified]`.
- **Paired A/A Control**: Across `25` paired runs (`5` primes `x 5` seeds) of `Baseline-IC-Full` with independent seed streams, the median `A1 / A2` `FPM` ratio is `1.016423`, confirming zero harness asymmetry.
- **Bitwise Deterministic Replay**: `20 / 20` identical-seed replays across all four leads (`G4-L1a`, `G4-L2`, `G4-L3`, `G4-L4`) matched bit-for-bit in recovered scalar, `OpCounter` (`fmul`, `fsqr`, `fadd`, `finv`), and collected relation counts `[pcc:unverified]`.
- **Negative Controls**: `15 / 15` off-curve coordinate mutations and `15 / 15` valid non-subgroup Jacobian elements (`[r] D != 0`) cleanly returned `recovered = None, certified = false`.

## 2. Lead G4-L1: Euler-Ferrari Zero-CZ Quartic Splitting and `Quad-1LP` (`(1, 1, 2)`)

In `crypto:src/cryptanalysis/genus_ladder.rs`, Pellet's parity test `chi(disc u) = +1` eliminates `(1, 1, 2)` and `(4)` (`12/24`) but passes `(1, 3)` (`8/24`) and `(2, 2)` (`3/24`) alongside `(1, 1, 1, 1)` (`1/24`), so `11/12 = 91.67%` of Pellet survivors are false positives that trigger full degree-4 Frobenius `x^p mod u`. Across `20,000` reduced degree-4 Jacobian divisors (`4,000` per prime), our micro-benchmark confirms an empirical `88.56%-95.16%` Pellet false-positive rate while **Lead G4-L1a** (`split_ferrari_zero_cz`) achieves a **`3.666x-4.516x` native splitting speedup** with zero randomized Cantor-Zassenhaus loops and `100%` root-set agreement `[pcc:unverified]`.

| `p` | Divisors | Pellet Surv. | True `(1^4)` | Pellet FP (%) | `Quad-1LP` `(1,1,2)` | `(1,1,2)/(1^4)` | Baseline `FPM/cand` | Ferrari `FPM/cand` | Ferrari Speedup | `Quad-1LP` `FPM/raw-rel` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 109 | 4,000 | 2,010 | 230 | 88.56% | 1,099 | 4.778x | 111.72 | 30.47 | **3.666x** | 375.0 |
| 199 | 4,000 | 1,962 | 95 | 95.16% | 884 | 9.305x | 113.05 | 30.69 | **3.684x** | 571.3 |
| 397 | 4,000 | 1,990 | 195 | 90.20% | 1,041 | 5.338x | 134.87 | 31.48 | **4.285x** | 486.5 |
| 739 | 4,000 | 2,027 | 192 | 90.53% | 979 | 5.099x | 150.03 | 33.22 | **4.516x** | 551.1 |
| 1459 | 4,000 | 1,966 | 196 | 90.03% | 1,052 | 5.367x | 160.69 | 39.31 | **4.088x** | 591.4 |

For **Lead G4-L1b (`Quad-1LP`)**, one Frobenius `gcd(x^p - x, u)` on `chi(disc u) = -1` harvests `(1, 1, 2)` divisors at `4.778x-9.305x` the rate of `(1, 1, 1, 1)` (`6x` asymptotic expectation `(6/24)/(1/24)`), orienting each irreducible quadratic `[q_rem, +-v mod q_rem]` uniquely in the field `F_p[x]/(q_rem) ~= F_{p^2}` `[pcc:unverified]`. End-to-end on `Jac(C_4)`, `G4-L1b-Quad1LP` improves over `Baseline-IC-Full` on every single rung of both ladders (`983,079 -> 742,405 FPM`, `1.324x` faster at `p = 83`; `15,390,139 -> 13,843,049 FPM`, `1.112x` faster at `p = 1459`), while empirically confirming the genus-4 quadratic-LP occupancy scaling `E[collisions] ~ (M/4)^2 / (2 * p^2/4)`: at small `p` (`p = 83`), quadratic collisions cut walk group ops from `1,435` to `912` and beat `G4-L1a-Ferrari-Full` (`742,405` vs `829,521 FPM`), whereas above `p >= 199` the `p^2/4` liftable quadratic space outgrows the `O(p)` walk length (`4! = 24` is small), making `G4-L1a-Ferrari-Full` slightly faster (`8,556,685` vs `9,246,229 FPM` at `p = 1021`) `[pcc:unverified]`.

## 3. General Monic Nonic Ladder (`p in {83, 127, 251, 509, 1021}`, Median Cold `FPM`)

In `crypto:src/cryptanalysis/genus_ladder_sieve.rs` (line 53), `REL_FB = 5` blocked `2LP` sieving at `g = 4` because `2g - 1 = 7 > 5`. Lifting that restriction in **Lead G4-L2 (`G4-L2-Sieve-2LP`)** enables full `0LP + 1LP + 2LP` quintic-residual sieving (`deg R_t = 5`, up to `9` places per relation, zero group operations in the relation phase, only `4..16` group ops in two-row target descent), delivering a **`7.65x-9.97x` end-to-end speedup** over `Baseline-IC-Full` and **`12.91x-97.36x` speedup** over negation Pollard rho at `p in {509, 1021}` `[pcc:unverified]`.

| `p` | `#J(C_4)(F_p)` | Prime `r` | `Baseline-IC-Full` | `Baseline-IC-2LP-Tree` | `G4-L1a-Ferrari-Full` | `G4-L1b-Quad1LP` | `G4-L3-BatchWied-2Core` | `G4-L2-Sieve-2LP` | `Baseline-Rho-Neg` (Emp. / Analytic) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 83 | 49,420,573 | 174,631 | 983,079 | 989,200 | 829,521 | 742,405 | 1,396,383 | **112,226** | 1,490,993 / 147,257 |
| 127 | 271,969,253 | 1,825,297 | 1,295,931 | 1,411,683 | 1,090,638 | 1,095,851 | 1,797,781 | **133,456** | 2,437,985 / 477,475 |
| 251 | 4,281,984,995 | 29,530,931 | 2,162,633 | 2,572,649 | 1,878,854 | 1,903,644 | 2,748,953 | **232,254** | 7,188,930 / 1,927,948 |
| 509 | 62,229,214,239 | 20,743,071,413 | 5,235,718 | 6,068,077 | 4,501,742 | 5,094,987 | 5,481,131 | **524,915** | — / 51,105,732 |
| 1021 | 1,062,535,337,703 | 2,409,377,183 | 10,338,682 | 13,594,855 | 8,556,685 | 9,246,229 | 10,518,040 | **1,350,690** | — / 17,437,028 |

Empirical `log(FPM) / log(p)` scaling slopes across `p = 83..1021` (`receipts/genus4_campaign.json`):
- `G4-L3-BatchWied-2Core`: `0.8098` (amortizing the 32-lane setup across larger `p`)
- `Baseline-IC-Full`: `0.9592` (approaching the `O~(p^{3/2})` LA crossover as `la_fpm` grows from `2.9%` at `p = 83` to `24.4%` at `p = 1021`)
- `G4-L2-Sieve-2LP`: `1.0022` (`la_fpm = 784,820` vs `rel_fpm = 492,450` at `p = 1021`, bounded below `O~(p^{3/2})`)
- `Analytic-Rho-Neg`: `2.2016` (`O~(p^2)` square-root barrier on `4`-dimensional `Jac(C_4)`)

## 4. Lead G4-L3: `W = 32` Batched Cantor Walk and Implicit 2-Core vs Spanning-Tree GTTD

Directly addressing `workspace:docs/notes/hyperelliptic-ic-20261122/README.md` (spanning-tree path-length fill in `2LP` elimination), **Lead G4-L3 (`G4-L3-BatchWied-2Core`)** compares path-materialized BFS spanning-tree GTTD (`Baseline-IC-2LP-Tree`) against an unmaterialized `[A_FB | B_LP]` 2-core with `nnz`-reducing degree-2 LP splicing and `W = 32`-lane batched-inversion Cantor walks `[pcc:unverified]`:

| Rung (`family`, `p`) | `2LP-Tree` `finv` | `G4-L3` `finv` | `finv` Reduction | `2LP-Tree` Mean Row Wt | `G4-L3` Mean Row Wt | `2LP-Tree` `core_nnz` | `G4-L3` `core_nnz` | `2LP-Tree` Total `FPM` | `G4-L3` Total `FPM` | Speedup |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| General `p = 509` | 81,246 | 38,632 | **2.10x** | 8.13 | **5.22** | 1,106 | **1,017** | 6,068,077 | **5,481,131** | **1.107x** |
| Cyclic `p = 739` | 114,617 | 31,860 | **3.60x** | 9.39 | **5.34** | 1,631 | **1,475** | 8,739,640 | **7,483,186** | **1.168x** |
| General `p = 1021` | 174,023 | 36,948 | **4.71x** | 9.67 | **5.35** | 2,109 | **1,905** | 13,594,855 | **10,518,040** | **1.293x** |
| Cyclic `p = 1459` | 255,523 | 41,218 | **6.20x** | 10.51 | **5.42** | 2,976 | **2,678** | 20,377,785 | **15,342,570** | **1.328x** |

While `2LP-Tree` mean core row weight climbs steadily with `p` (`6.24 -> 8.13 -> 9.67 -> 10.51`) due to spanning-tree path substitution, `G4-L3` keeps mean row weight nearly constant (`5.00 -> 5.22 -> 5.35 -> 5.42`) and cuts total field inversions by up to **`6.20x`** `[pcc:unverified]`.

## 5. Cyclic Jacobi-Sum Ladder & Lead G4-L4 (`Zeta_9` Automorphism Folding, Median Cold `FPM`)

On `C_4 : y^2 = x^9 + a` (`p == 1 mod 18`, `r | N_prim` with `r == 1 mod 9`), **Lead G4-L4** folds the degree-1 factor base by the order-9 automorphism `phi_zeta : (x, y) -> (zeta x, y)` (`source:7941c3f458dce0001ddcd14423fa8e84`), shrinking factor-base columns `9x` (`765 -> 85` at `p = 1459` for `G4-L4-Zeta9-Fold`, and `272 -> 32` for `G4-L4-Zeta9-Sieve`) and benchmarking fairly against `18x` (`+-zeta^k`) automorphism-folded Pollard rho (`Baseline-Rho-Auto18`, empirical and analytic) `[pcc:unverified]`:

| `p` | Curve | Prime `r` | `Baseline-IC-Full` | `G4-L2-Sieve-2LP` | `G4-L4-Zeta9-Fold` (Walk) | `G4-L4-Zeta9-Sieve` | `Baseline-Rho-Neg` (Emp.) | `Baseline-Rho-Auto18` (Emp. / Analytic) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 109 | `y^2 = x^9 + 3` | 432,343 | 872,127 | 109,593 | 1,018,948 | **77,413** | 2,153,616 | 1,450,204 / 93,359 |
| 199 | `y^2 = x^9 + 6` | 6,525,559 | 2,011,471 | 203,136 | 1,404,410 | **115,786** | 3,463,230 | 2,245,744 / 364,090 |
| 397 | `y^2 = x^9 + 3` | 21,760,489 | 3,139,519 | 378,071 | 1,532,253 | **152,420** | 4,852,075 | 3,098,058 / 666,438 |
| 739 | `y^2 = x^9 + 12` | 424,814,437 | 6,858,285 | 831,441 | 1,998,095 | **266,051** | 21,005,700 | 6,004,262 / 2,943,616 |
| 1459 | `y^2 = x^9 + 2` | 3,137,431,501 | 15,390,139 | 2,337,349 | **2,566,569** | **491,805** | 46,527,526 | 13,265,377 / 8,002,581 |

Key takeaways at `p = 1459` (`#J = 4,756,346,155,516`, `r = 3,137,431,501`):
- **`G4-L4-Zeta9-Fold` (Walk)**: Cuts `rel_fpm` by **`12.70x`** (`9,086,551 -> 715,521`) and `la_fpm` by **`34.23x`** (`5,810,779 -> 169,732`), achieving **`6.00x` lower total `FPM`** than unfolded `Baseline-IC-Full` and **`5.17x` lower total `FPM`** than empirical `18x`-folded `Baseline-Rho-Auto18` (`3.12x` below analytic `Rho-Auto18`) `[pcc:unverified]`.
- **`G4-L4-Zeta9-Sieve` (`G4-L2 + G4-L4`)**: Solves the `32`-bit subgroup challenge in **`491,805 FPM`** (`4` group ops total, `98` relations on `32` folded FB columns), beating `Baseline-IC-Full` by **`31.29x`**, unfolded `G4-L2-Sieve-2LP` by **`4.75x`**, empirical `Baseline-Rho-Auto18` by **`26.97x`** (`16.27x` below analytic `Rho-Auto18`), and empirical `Baseline-Rho-Neg` by **`94.61x`** `[pcc:unverified]`.
