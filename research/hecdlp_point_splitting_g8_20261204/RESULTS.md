# Genus-8 Point Splitting & Hyperelliptic Index Calculus Results

All figures below are transcribed directly from `receipts/genus8_campaign.json` (`124` coordinate-only `[d_hat] D_1 == D_2` Jacobian recoveries, `15/15` unit/E2E/control tests passing, `FPM = fmul + fsqr + 10 * finv`, wall time `93,441 ms`) [pcc:unverified].

Prior art cited: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, `crypto:src/cryptanalysis/genus_ladder.rs`, `workspace:docs/notes/higher-genus-20261121/README.md`, and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.

---

## 1. Track C — Point-Splitting Oracle Microbenchmark (`Lead G8-L1`)

Empirical split counts over `12,000` random reduced degree-8 divisors per curve confirm the `S_8` cycle hierarchy (`(1^8) = 1/40,320 = 0.00248%`, `Quad-1LP = 29/40,320 = 0.0719%`, `Quad-2LP = 239/40,320 = 0.5928%`, `FullB2 = 764/40,320 = 1.8948%`) and expose the near-total Pellet-Stickelberger false-positive rate (`99.76%–100.00%` of Pellet survivors fail `(1^8)`):

| `p` | Trials | Pellet Survivors | Pellet FP Rate | `B=1` Splits | `Quad-1LP` Splits | `Quad-2LP` Splits | `FullB2` Splits | `Quad-1LP` FPM/split | `Quad-2LP` FPM/split | `FullB2` FPM/split |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 23 | 12,000 | 5,546 | 100.000% | 0 (0.0000%) | 8 (0.0667%) | 71 (0.5917%) | 210 (1.7500%) | 581,688.4 | 66,300.1 | 42,835.4 |
| 59 | 12,000 | 5,884 | 100.000% | 1 (0.0083%) | 9 (0.0750%) | 68 (0.5667%) | 231 (1.9250%) | 731,185.9 | 98,377.4 | 47,710.6 |
| 103 | 12,000 | 5,755 | 99.757% | 25 (0.2083%) | 228 (1.9000%) | 580 (4.8333%) | 738 (6.1500%) | 35,503.9 | 15,423.9 | 15,454.5 |

At `p = 23` and `p = 59`, `Quad-2LP` achieves `8.77x` and `7.43x` lower `FPM / split` than `Quad-1LP`, and at `p = 103` (`y^2 = x^{17} + 3`, higher rational-point density `|FB_1| = 69`) `Quad-2LP` reaches `15,423.9 FPM/split`, slightly below `FullB2` (`15,454.5 FPM/split`) while keeping the main factor base strictly degree-1 [pcc:unverified].

---

## 2. Track A — General Monic Curves `y^2 = f_{17}(x)` (`p in {17, 23, 31, 43, 59}`, 5 Seeds/Rung)

Median effective `FPM` across 5 seeds per rung (`*` marks honestly budget-censored arms with calibrated projection; all `G8-L2` and `G8-L3` entries are `5/5` live coordinate-only recoveries):

| `p` | `|FB_1|` | `log2 #J` | `r` (`bits`) | `Baseline-Rho` | `Baseline-IC-B1`* | `Baseline-IC-B2-Dense` | `G8-L1-Quad2LP` | `G8-L2-PencilSieve` | `G8-L3-CollisionTarget` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 17 | 13 | 34 | `2,460,431` (22b) | 24,903,283 (5/5) | 1,257,242,918* | 7,426,477 (5/5) | 8,185,138 (5/5) | 3,417,260 (5/5) | **3,176,602** (5/5) |
| 23 | 15 | 37 | `1,000,849` (20b) | 5,993,884 (5/5) | 1,472,100,761* | 14,985,425 (5/5) | 20,964,939 (5/5) | 5,190,992 (5/5) | **4,883,665** (5/5) |
| 31 | 15 | 40 | `7,349` (13b) | 2,351,271 (5/5) | 1,518,786,435* | 37,935,129* | 94,200,510* | 8,047,013 (5/5) | **7,101,042** (5/5) |
| 43 | 20 | 44 | `1,228,719,533` (31b) | 62,694,592* | 1,994,297,607* | 109,224,622* | 184,829,081* | 22,460,479 (5/5) | **20,708,333** (5/5) |
| 59 | 28 | 47 | `1,764,368,077` (31b) | 76,464,998* | 2,721,818,058* | 385,720,515* | 354,072,914* | 46,814,157 (5/5) | **45,184,213** (5/5) |

### Key General-Curve Takeaways (`Leads G8-L1, G8-L2, G8-L3`)

1. **`G8-L1` vs `Baseline-IC-B1` & `Baseline-IC-B2-Dense`**: At `p = 17` and `p = 23`, `G8-L1-Quad2LP` solves `5/5` live challenges using `44` and `71` 2-core columns (versus `61` and `124` dense `B=2` columns) and lowers cost by `153.6x` (`p = 17`) and `70.2x` (`p = 23`) versus `Baseline-IC-B1`. By `p = 59`, dense `B=2` explodes to `385.7M` projected FPM as `|FB_2| ~ p^2 / 4` drives `O(p^6)` elimination [pcc:unverified].
2. **`G8-L2` Function-Pencil Sieve (`deg R_t = 9`)**: Eliminating Cantor walk additions during relation harvesting yields `5/5` live recoveries across all 5 general primes `p = 17..59`. At `p = 17`, `G8-L2` lowers total FPM `7.29x` below live `Baseline-Rho` (`24,903,283 -> 3,417,260`), `2.17x` below `Baseline-IC-B2-Dense`, and `367.9x` below `Baseline-IC-B1`; at `p = 59`, `G8-L2` reaches `46,814,157 FPM` (`8.24x` below projected `Dense-B2`, `58.1x` below `Baseline-IC-B1`) [pcc:unverified].
3. **`G8-L3` Pole-Cancellation & Collision-Pencil Target Splitter**: Comparing median target-descent FPM between `G8-L2` (Cantor walk target descent) and `G8-L3` (identical relation sieve + `u(x_j) == 0` pole cancellation + `t_j == t_k` collision-pencil target splitting):

| `p` | `G8-L2` Descent FPM | `G8-L3` Descent FPM | Descent Reduction | Pair Collisions (`t_j == t_k`, 5 seeds) | Pole Cancellations (`u(x_j) == 0`, 5 seeds) |
|---:|---:|---:|---:|---:|---:|
| 17 | 304,613 | **257,762** | 1.18x | 271 | 111 |
| 23 | 604,719 | **276,432** | 2.19x | 435 | 122 |
| 31 | 752,952 | **185,209** | 4.07x | 384 | 75 |
| 43 | 1,299,055 | **585,885** | 2.22x | 1,685 | 237 |
| 59 | 2,222,817 | **589,395** | 3.77x | 1,544 | 155 |

`G8-L3` reduces individual-logarithm descent cost on every general rung by `1.18x` to `4.07x` (`3.77x` at `p = 59`), bringing end-to-end cost to `45,184,213 FPM` (`8.54x` below `Dense-B2`, `60.2x` below `Baseline-IC-B1`, and `1.69x` below `Baseline-Rho` even on a 31-bit subgroup) [pcc:unverified].

---

## 3. Track B — Cyclic `y^2 = x^{17} + a` (`p = 1 mod 34`, 55-Bit to 97-Bit Jacobians, `Lead G8-L4`)

All `G8-L4-Zeta17Folded` runs completed `100%` live coordinate-only `[d_hat] D_1 == D_2` recoveries (`27/27` across 6 primes from 55 bits to 97 bits) using exact `Z[zeta_{17}]` Jacobi-sum orders and `U256` implicit 2-core sparse Wiedemann:

| `p` (`a`) | `log2 #J` | `r` (`bits`) | `|FB_1| -> Folded` | `G8-L4` Cols (`FB+LP`) | `G8-L4` Median FPM (live) | `G8-L4` Rel / LA / Desc FPM | `Baseline-Rho` (34x-folded, cal.) | Ratio (`Rho / G8-L4`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 103 (8) | 55 | `1,070,920,522,487,537` (50b) | `69 -> 4` | `25` (`4+21`) | **2,651,708** (5/5) | 952,559 / 78,482 / 750,678 | 16,167,416,907* | `6,097x` |
| 137 (2) | 57 | `2,344,676,044,489` (42b) | `69 -> 4` | `82` (`4+78`) | **6,506,880** (5/5) | 3,912,815 / 355,633 / 1,119,157 | 744,876,492* | `114.5x` |
| 239 (2) | 64 | `610,478,556,713` (40b) | `120 -> 7` | `124` (`7+117`) | **12,015,579** (5/5) | 9,030,518 / 973,049 / 985,846 | 384,044,061* | `32.0x` |
| 307 (2) | 66 | `70,790,378,504,783,684,939` (66b) | `136 -> 8` | `167` (`8+159`) | **31,686,225** (5/5) | 18,423,259 / 7,567,628 / 2,308,282 | 4,336,515,822,970* | `136,858x` |
| 1021 (2) | 80 | `6,471,767,366,171` (43b) | `459 -> 27` | `27` (`27+0`) | **283,596,400** (5/5) | 263,415,333 / 76,411 / 17,181,887 | 1,248,995,989* | `4.40x` |
| 4421 (4) | **97** | `9,196,588,296,722,766,876,835,168,693` (**93b**) | `2364 -> 139` | `139` (`139+0`) | **376,885,014** (2/2) | 358,766,038 / 8,575,446 / 5,022,074 | 52,526,922,937,636,848* | **`1.39e8 x`** |

- **Direct `Zeta_{17}` Folding Speedup (`p = 103`, `a = 8`)**: Head-to-head on the exact same 55-bit Jacobian, unfolded `Lead-G8-L3-CollisionTarget` (`69` cols) required `68,437,434 FPM`, while 17x-folded `Lead-G8-L4-Zeta17Folded` (`4` FB + `21` LP cols) required **`2,651,708 FPM` (`25.81x` lower total FPM)** [pcc:unverified].
- **Regime Crossover (`Quad-2LP` vs `0LP`)**: For `p <= 350` (`<= 1,400` folded quadratic orbits), `Quad-2LP` closes the 2-core rapidly (`2.65M–31.7M FPM`). Above `p = 350` (`p = 1021` and `p = 4421`), switching `G8-L4` to pure `0LP` degree-9 pencil sieving keeps the matrix at `27` and `139` columns with zero LP column explosion, completing two live coordinate-only recoveries on a **93-bit prime subgroup of a 97-bit Genus-8 Jacobian** (`p = 4421`) in `376.9M FPM` (`~3.9s` each) versus `5.25e16 FPM` for 34x-folded Pollard rho [pcc:unverified].

---

## 4. Track D — Scientific Controls & Verification

| Control | Scope | Result |
|---|---|---|
| Live small-subgroup `Baseline-Rho` | `p = 17`, `r = 4,907,447` | Recovered & checked on `Jac(C_8)` (`34,779,517 FPM`, `16,255` steps) [pcc:unverified] |
| Paired A/A Control | `p = 103`, 5 paired seeds (`G8-L4`) | Arm A `2,870,292` vs Arm B `2,879,207 FPM` (**ratio `0.9969`**) |
| Negative Controls | Off-curve `v` mutation, `O` generator, non-subgroup torsion | **`15 / 15` cleanly rejected** (`0` false accepts) |
| Cross-Engine `L(T)` Identity | Kedlaya `p`-adic vs `Z[zeta_{17}]` Jacobi sum at `p = 103` | **Exact match on all 17 coefficients** (`true`) |
| Bitwise Deterministic Replay | `G8-L1`, `G8-L2`, `G8-L3` (`p = 31`) & `G8-L4` (`p = 103`) | **`4 / 4` bitwise exact** on `d_hat` and all phase `OpCounter` fields |
