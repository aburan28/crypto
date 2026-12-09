# Results: Round-2 Pure Index Calculus and Point Splitting on General Ordinary Genus-6 Curves (`g = 6`, PR `#7420`)

All metrics below are extracted verbatim from [`receipts/r2_genus6_campaign.json`](receipts/r2_genus6_campaign.json) (`schema = hecdlp.pure_ic.r2.genus6.campaign/v1`, `202/202` live coordinate-only `[d_hat] D_1 == D_2` recoveries in `237,579 ms` wall time) executed strictly on general asymmetric ordinary non-special genus-6 curves (`Aut(C_6) = {+-1}`, Cartier-Manin `p`-rank `6`, `j != 0, 1728` on `Phi_6` cubics, `0` non-IC routines in `src/`). All empirical findings carry standing `[pcc:unverified]` pending independent verification. [pcc:unverified]

## 1. Suite 1: 5-Rung General Ordinary Asymmetric Genus-6 IC-vs-IC Ladder (`p in {53, 67, 79, 101, 131}`)

Every rung selects a general asymmetric ordinary genus-6 curve (`Aut = {+-1}`, Cartier-Manin `p`-rank `6`, exact Kedlaya `#J(C_6)(F_p)` certified in `u128`, `|FB|/sqrt(r) <= 0.066005`) and solves `5` paired coordinate-only instances (`175/175` verified solves across all `7` IC arms including the `R1-OddSieve` A/A pair). Table entries report median total cold `FPM = fmul + fsqr + 10 * finv` across the 5 seeds. [pcc:unverified]

| `p` | `#J(C_6)(F_p)` (bits) | Subgroup `r` (bits) | `|FB|` | `|FB|/sqrt(r)` | `R1-Cantor` | `R1-Quad2LP` | `R1-OddSieve` | `R2-L1` (`EvenPade`) | `R2-L2` (`RemTree`) | `R2-L3` (`GraySieve`) | `R2-L3` vs `Cantor` | `R2-L3` vs `OddSieve` | `R2-L3` `fmul/FB` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `53` | `25,980,004,011` (`35b`) | `666,153,949` (`30b`) | `31` | `0.001201` | `33,801,073` | `8,494,836` | `14,318,836` | `8,542,544` | `16,250,874` | `7,194,596` | `4.70x` | `1.99x` | `2.0526` |
| `67` | `106,997,686,016` (`37b`) | `331,451` (`19b`) | `38` | `0.066005` | `32,991,995` | `9,865,287` | `8,569,293` | `10,854,751` | `19,423,862` | `5,781,536` | `5.71x` | `1.48x` | `2.0833` |
| `79` | `306,780,127,888` (`39b`) | `1,474,904,461` (`31b`) | `48` | `0.001250` | `26,852,284` | `12,612,102` | `5,280,368` | `12,879,537` | `24,935,334` | `3,824,178` | `7.02x` | `1.38x` | `2.0625` |
| `101` | `1,116,815,263,968` (`41b`) | `130,713,397` (`27b`) | `52` | `0.004548` | `62,794,138` | `22,962,365` | `9,417,906` | `23,019,179` | `49,635,728` | `7,823,899` | `8.03x` | `1.20x` | `2.0833` |
| `131` | `5,528,497,861,322` (`43b`) | `31,058,976,749` (`35b`) | `71` | `0.000403` | `64,541,439` | `31,937,324` | `8,526,532` | `30,138,948` | `63,686,747` | `5,921,578` | `10.90x` | `1.44x` | `2.0192` |

### Key Suite-1 Findings

- **`R2-L3` (`R2-L3-GraySieve`) leads every rung in both `FPM` and `FPM + fadd`**: At `p = 131` (`43b #J`), `R2-L3-GraySieve` achieves `5,921,578` median FPM (`11,708,901` in `FPM + fadd`), beating `Frozen-R1-Cantor-IC` by `10.90x` (`64,541,439`), `Frozen-R1-Quad2LP-IC` by `5.39x` (`31,937,324`), and `Frozen-R1-OddPencilSieve-IC` by `1.44x` in `FPM` (`8,526,532`) and `1.46x` in `FPM + fadd` (`17,089,402`), while amortizing the rank-1 sliding-window sieve loop to `2.0192..2.0833 fmul/FB`. [pcc:unverified]
- **`R2-L1` (`R2-L1-SplitEvenPade`) reverses Round 1's odd-model degree-9/11 pole inflation**: Mapping `C_6` to the split even model `Y^2 = F_{14}(X)` yields degree-`<= 6` Half-GCD / Padé residual norms with exact Jacobian principal-divisor identity `D + sum Q_j + (2k + 8 - d) * ([P_0] - [infty]) == O` (certified directly in `test_r2_l1_split_even_pade_principal_divisor_identity`). Across `p in {53..131}`, `R2-L1` slashes Cantor walk group operations `2.15x..3.10x` below `Frozen-R1-Quad2LP-IC` (`21,645 -> 6,986` at `p = 131`), beats `Frozen-R1-Cantor-IC` by `2.08x..3.96x`, beats `Frozen-R1-Quad2LP-IC` in `FPM + fadd` on 4 of 5 rungs (`55,808,344` vs `61,783,912` at `p = 131`), and crosses below `Frozen-R1-Quad2LP-IC` in primary `FPM` at `p = 131` (`30,138,948` vs `31,937,324`, `1.06x`). [pcc:unverified]
- **`R2-L2` (`R2-L2-RemainderTree-IC`) completes `25/25` coordinate-only solves**: Beats `Frozen-R1-Cantor-IC` on all 5 rungs (`1.01x..2.08x`), while trailing `Frozen-R1-Quad2LP-IC` (`1.91x..2.16x` higher FPM) because building the subproduct tree over `M = 32` degree-6 polynomials (`deg = 192`) exceeds `deg(P_FB) <= 71` in this prime regime. [pcc:unverified]

## 2. Suite 2: `R2-L2` Bernstein Remainder-Tree Batch Crossover (`M in {8..256}`, `N = 512`)

Suite 2 benchmarks `P_FB(x) mod T_U` over `N = 512` random degree-6 divisors across batch sizes `M in {8, 16, 32, 64, 128, 256}` against `Frozen-R1-Quad2LP-IC` (`6 x 6` Berlekamp kernel) on the identical candidates. [pcc:unverified]

| `p` | `|FB|` | `P_FB` Setup FPM | Best `R2-L2` (`M = 8`) Total FPM | `R2-L2` (`M = 8`) `FPM/cand` | `R2-L2` (`M = 32`) Total FPM | `R2-L2` (`M = 256`) Total FPM | `R2-L2` Total Rels | `Frozen-R1-Quad2LP` Total FPM (`Rels`) | `M = 8` Ratio (`R1 / R2-L2`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `53` | `26` | `380` | `212,601` | `415.2` | `318,827` | `759,200` | `67` (`12` 0LP, `25` 1LP, `19` 2LP, `2` Q1, `9` Q2) | `253,379` (`77`) | `1.19x` (positive) |
| `101` | `46` | `1,095` | `271,021` | `529.3` | `379,216` | `826,266` | `43` (`4` 0LP, `8` 1LP, `5` 2LP, `2` Q1, `24` Q2) | `283,252` (`63`) | `1.05x` (positive) |
| `197` | `97` | `3,757` | `560,996` | `1,095.7` | `669,888` | `1,119,485` | `31` (`2` 0LP, `4` 1LP, `0` 2LP, `4` Q1, `21` Q2) | `303,207` (`45`) | `0.54x` (negative) |

Honest crossover diagnosis: `R2-L2` beats `Frozen-R1-Quad2LP` in total FPM at `M = 8` for `p = 53` (`1.19x`) and `p = 101` (`1.05x`), where `deg(P_FB) <= 46` stays below the `M = 8` product-tree root `deg(T_U) = 48`. At `p = 197` (`|FB| = 97`) and for all larger batch sizes `M >= 16`, Karatsuba/Newton tree-reduction overhead grows superlinearly with `M` while Berlekamp `6 x 6` kernel splitting stays `O(log p)` per candidate, producing an honest negative crossover (`0.54x` at `p = 197, M = 8`). [pcc:unverified]

## 3. Suite 3: `R2-L3` Above-Threshold (`p in {733, 853, 997} > 720`) `Phi_6` Plane-Sextic (`d(6) = 6`) Diem `2LP` + Sparse Wiedemann E2E

Round 1 established that the `Phi_6 : J(C_6) -> J(D'_6)` plane-sextic (`d(6) = 6`, residual degree `4`) split-line density scales as `(|D'_6|/p)^6 * (p^2 / 720)`, starving below `p < 6! = 720`. Suite 3 executes the **first end-to-end coordinate-only `Phi_6` plane-sextic Diem `2LP` + `D_cap = 3` + native `u128` Sparse Wiedemann HECDLP recoveries above `p > 720`** across `p in {733, 853, 997}` (`2` seeds/rung, `18/18` total verified solves across `Phi6-Diem`, `R2-L3-GraySieve`, and `Frozen-R1-OddPencilSieve-IC` on the identical curves, with non-special cubic `j(h) != 0, 1728` and exact 58..60-bit Kedlaya `#J(C_6)(F_p)`). [pcc:unverified]

| `p` | Cubic `(a, b)` | `#J(C_6)(F_p)` (bits) | Subgroup `r` (bits) | `|D'_6|` (`deg5, deg6` null) | Deg-4 Split Lines (`|S_Phi|`) | `Phi6-Diem` Median FPM (`Rel / LA / Desc`) | `R2-L3-GraySieve` Median FPM (`fmul/FB`) | `R1-OddSieve` Median FPM | `GraySieve` vs `OddSieve` |
|---:|---|---:|---:|---|---:|---:|---:|---:|---:|
| `733` | `(279, 612)` | `173,656,317,909,269,050` (`58b`) | `83,376,443` (`27b`) | `807` (`0, 1`) | `863..872` (`446..448`) | `118,850,213` (`80.12M / 27.27M / 10.60M`) | `32,157,470` (`2.0063`) | `36,479,518` | `1.13x` |
| `853` | `(348, 111)` | `399,327,907,048,977,430` (`59b`) | `86,915,658,101` (`37b`) | `879` (`0, 1`) | `942..946` (`462`) | `158,681,627` (`112.60M / 32.56M / 12.56M`) | `39,261,140` (`2.0057`) | `45,498,865` | `1.16x` |
| `997` | `(642, 233)` | `1,002,719,713,829,403,040` (`60b`) | `37,526,935,397,807` (`46b`) | `1,013` (`0, 1`) | `1,083..1,093` (`506`) | `184,930,339` (`127.57M / 42.52M / 13.72M`) | `51,109,665` (`2.0050`) | `57,888,852` | `1.13x` |

### Key Suite-3 Findings

- **Above-threshold `Phi_6` plane-sextic HECDLP succeeds `6/6` with exact `[d_hat] D_1 == D_2` verification up to 60-bit `#J` and 46-bit `r`**: Every curve certifies `deg5_null_dim = 0, deg6_null_dim = 1` (confirming plane degree `d(6) = 6`), harvests `863..1,093` degree-4 split lines (`> |D'_6|`), lifts `446..506` `S_Phi` pushforward images, and recovers the exact discrete logarithm on `Jac(C_6)`. [pcc:unverified]
- **Empirical scaling vs Theorem 5 (`O(p^{3/2})`) and honest constant-factor gap**: From `p = 733` to `p = 997`, `Phi6-Diem` total FPM grows by `1.556x` over a `1.360x` prime ratio (empirical slope `log(1.556)/log(1.360) = 1.44`, aligning closely with Theorem 5's `3/2 = 1.50` asymptotic exponent). However, in total FPM at `p <= 997`, `Phi6-Diem` (`184.93M` at `p = 997`) remains `3.62x` above `R2-L3-GraySieve` (`51.11M`) because (a) the plane-sextic factor base `|D'_6| ~ p` (`1,013`) is `2.0x` wider than the hyperelliptic factor base `~p/2`, and (b) scanning `99,351..163,135` chord pairs incurs `80.1M..127.6M` relation FPM versus `R2-L3-GraySieve`'s `10.38M` non-LA sieve FPM at `p = 997` (where `40.73M` of `GraySieve`'s `51.11M` is Sparse Wiedemann LA). [pcc:unverified]
- **`R2-L3-GraySieve` retains the #1 spot on all 3 above-threshold primes**: Beats `Frozen-R1-OddPencilSieve-IC` by `1.13x..1.16x` in total FPM (`57.89M -> 51.11M` at `p = 997`) and `1.15x` in `FPM + fadd`, while holding `2.0050..2.0063 fmul/FB` in the rank-1 sliding-window inner loop and cutting non-LA relation FPM by `2.55x` (`26.37M -> 10.38M` at `p = 997`). [pcc:unverified]

## 4. Suite 4 & Real-Matrix `R2-L4`: `D_cap` 2-Core Contraction and Order-Free Multi-Prime CRT Sparse Wiedemann (`r = None`)

### 4A. Bounded-Degree `D_cap` 2-Core Contraction vs Spanning-Forest Fill-In (Real `Jac(C_6)` Matrices)

Measured on the exact same harvested `Jac(C_6)` relation graphs across `p in {53, 67, 79, 101, 131}`: [pcc:unverified]

| `p` | Spanning-Forest `nnz` (`max_w`) | Spanning-Forest LA FPM | `D_cap = 2` Active `cols / nnz / max_w` | `D_cap = 3` Active `cols / nnz / max_w` | `D_cap = 4` Active `cols / nnz / max_w` | `D_cap = 4` Total LA FPM | `nnz` Reduction | LA Speedup (`Forest / D_cap=4`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `53` | `489` (`19`) | `84,431` | `31 / 495 / 13` | `30 / 490 / 18` | `29 / 487 / 18` | `96,902` (`wied 96,819`) | `-0.4%` | `0.87x` (`LP 6->4`, `wied` `-8.1%` vs `D_cap=2`) |
| `67` | `1,817` (`28`) | `361,580` | `38 / 1,420 / 13` | `38 / 1,420 / 13` | `38 / 1,420 / 13` | `355,629` | `-21.8%` | `1.02x` |
| `79` | `3,128` (`31`) | `772,048` | `48 / 2,262 / 13` | `48 / 2,262 / 13` | `48 / 2,262 / 13` | `707,295` | `-27.7%` | `1.09x` |
| `101` | `2,329` (`29`) | `624,115` | `52 / 1,573 / 12` | `52 / 1,573 / 12` | `52 / 1,573 / 12` | `539,442` | `-32.5%` | `1.16x` |
| `131` | `4,336` (`35`) | `1,584,535` | `71 / 2,899 / 12` | `71 / 2,899 / 12` | `71 / 2,899 / 12` | `1,337,247` | `-33.1%` | `1.19x` |

Honest diagnosis: Leaving high-degree LP vertices in the sparse 2-core (`D_cap in {2, 3, 4}`) prevents spanning-forest cycle fill-in completely, slashing `max_row_weight` from `28..35` down to `12..13` (`2.92x` lighter at `p = 131`), cutting `nnz` by `21.8%..33.1%`, and reducing Sparse Wiedemann LA FPM by `1.02x..1.19x` across `p in {67..131}` (at `p = 53`, where LP vertex degrees sit at `3..4`, `D_cap = 2 -> 3 -> 4` contracts LP columns `6 -> 5 -> 4` and lowers `wiedemann_fpm` monotonically `105,299 -> 100,840 -> 96,819`). [pcc:unverified]

### 4B. Order-Free Multi-Prime CRT Sparse Wiedemann (`r = None`, Suite 4)

Without receiving `#J(C_6)(F_p)` or `r`, `solve_r2_l4_order_free` harvests exact integer `0LP` relations via a 1-step Factor-Base walk + split even-model Padé norms (excluding finite Weierstrass 2-torsion roots so every relation holds strictly in `Jac(C_6)` over `Z`), solves `A^T u = c` via Sparse Wiedemann over 61-bit CRT primes + Wang rational reconstruction + algebraic prime stripping to recover exact `r = ord(D_1)`, and then solves the already-collected matrix mod `r` to recover and verify `[d_hat] D_1 == D_2`. [pcc:unverified]

| `p` | True Subgroup `r` (bits) | `|FB|` (`+ reg`) | Exact `r` & `d_hat` Recovered | 61-Bit CRT Primes Used | Median Total FPM | Per-Seed FPMs |
|---:|---:|---:|---:|---:|---:|---|
| `29` | `245,519` (`18b`) | `18` | `3 / 3` | `2, 2, 2` | `31,592,006` | `31,592,006`, `22,813,788`, `38,729,504` |
| `31` | `102,877` (`17b`) | `18` | `3 / 3` | `2, 2, 2` | `35,373,600` | `35,373,600`, `43,034,008`, `33,119,826` |
| `37` | `242,822,557` (`28b`) | `20` | `3 / 3` | `2, 2, 2` | `49,716,327` | `53,234,147`, `49,716,327`, `44,970,828` |

## 5. Suite 5: Scientific Controls and Verification Gates

- **Same-Curve Paired A/A Control (`25` pairs across `p in {53..131}`)**: `Frozen-R1-OddPencilSieve-IC` paired seeds (`s` vs `s + 10,000`) achieved median FPM ratio **`1.0143`** (range `[0.7927, 1.2388]`). [pcc:unverified]
- **Negative Controls**: **`10 / 10`** rejected (`7/7` arms rejecting off-curve mutated `D_2`, plus `3/3` R2 arms rejecting valid out-of-subgroup divisors with `[r] D != O`). [pcc:unverified]
- **Programmatic Non-Special Curve Guard Rejections**: **`4 / 4`** in the campaign runner (`j = 0`, `j = 1728`, cyclic `y^2 = x^{13} + 5`, and `y^2 = x^{13} + 5 x`), plus full singular / supersingular / anomalous / low-embedding-degree coverage in `test_nonspecial_ordinary_curve_rejections`. [pcc:unverified]
- **Deterministic Bitwise Replay**: **`7 / 7`** solver arms (`Frozen-R1-Cantor-IC`, `Frozen-R1-Quad2LP-IC`, `Frozen-R1-OddPencilSieve-IC`, `R2-L1-SplitEvenPade`, `R2-L2-RemainderTree-IC`, `R2-L3-GraySieve`, and `R2-L4-OrderFree-CRT`) reproduced identical `d_hat`, `OpCounter`, and trial counts across back-to-back runs. [pcc:unverified]
- **Prior Art & KB Citations**: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, Round-1 `crypto#7208`..`crypto#7314` / `PR #6928` (`research/hecdlp_point_splitting_g6_20261204/`), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.
