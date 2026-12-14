# Round-5 Pure Index Calculus Genus-6 (`g = 6`) Campaign Results

All quantitative metrics below are reported verbatim from the deterministic timestamp-free JSON receipt [`receipts/r5_genus6_campaign.json`](receipts/r5_genus6_campaign.json) (`34,580` bytes, `0`-byte bitwise `--out` replay diff, `42.56s` wall-clock runtime) produced by `cargo run --release --bin r5_g6_campaign`. [pcc:unverified]

## Prior Art & KB Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem factor bases), `source:7941c3f458dce0001ddcd14423fa8e84` (HEC IC with endomorphisms), `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall degree), `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor).
- Prior Rounds: Round 1 (`PR #6928`), Round 2 (`PR #7420`), Round 3 (`PR #7590`), Round 4 (`PR #8105`, frozen baseline).

## Gate & Disjoint Solve Ledger Summary

- **Code & Hygiene Gates**: `16/16` `cargo test --release` tests pass (`27.73s`), `0` `cargo clippy --all-targets -- -D warnings` warnings, `0` `rustfmt --edition 2021 --check` diffs, `#![forbid(unsafe_code)]`, `0` crate dependencies, `0` non-IC grep matches in `src/`, `0` invented claim-card IDs, `0` `tools/pcc/pcc.py lint-prose` findings, `0`-byte bitwise `--out` JSON replay diff. [pcc:unverified]
- **Disjoint `solve_accounting`**: **`225/225`** coordinate-only `[d_hat] D_1 == D_2` recoveries (`55` known-order + `159` order-free + `11` control) plus `3` non-DLP 6-way LA ablation runs. Every solve executes strictly on public curve/divisor coordinates with `descent_group_ops == 0` across all Round-5 solvers, strictly ordinary `Aut = {+-1}` Cartier-Manin rank-6 curves and `j(h) != 0, 1728` `Phi_6` covers, MOV `k > 12`, and `|FB|/sqrt(r) in [0.000003, 0.387428] < 0.50`. [pcc:unverified]

---

## Suite 1 — `R5-L2` 6-Rung High-Prime `Phi_6` Crossover Ladder (`p = 251..1543`, up to `64`-bit `#J`)

Using the exact Round-3/Round-4 `Phi_6` curves on `p in {251, 509, 733, 997}` and extending to `p in {1277, 1543}` (up to `64`-bit exact Kedlaya `#J(C_6)(F_p) = 13,644,015,382,080,985,324`), **`R5-L2` (`2`-Hit `deg 2` 4-Node Conic Slope Bucketing + SGE + Sign-Split `+-1` Zero-Mul CSR Delayed `b = 8` BW + Zero-Walk `S_Phi` Descent)** beats `Frozen-R4-Phi6` (`PR #8105`) on all **`6/6`** primes (`1.0498x..1.4471x`) and beats hyperelliptic `Frozen-R4-OddGray` on all **`5/6`** above-crossover primes `p in {509, 733, 997, 1277, 1543}` by **`2.0056x..2.5846x`** (honest sub-crossover `0.7119x` at `p = 251`). [pcc:unverified]

| `p` | `#J(C_6)(F_p)` (`bits`) | Prime `r` | `|D'_6|` (`nodes`) | `|FB|/sqrt(r)` | `R5-L2` Med FPM (`b=8`) | `Frozen-R4` Med FPM | `OddGray` Med FPM | `R5 vs R4` | `R5 vs OddGray` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `251` | `292,757,089,959,744` (`49b`) | `13,988,775,323` | `285` (`2`) | `0.002410` | `10,137,792` | `10,642,324` | `7,217,004` | `1.0498x` | `0.7119x` |
| `509` | `19,736,561,170,753,536` (`55b`) | `2,096,741` | `561` (`4`) | `0.387428` | `8,585,249` | `10,499,136` | `17,218,949` | `1.2229x` | `2.0056x` |
| `733` | `169,462,350,952,851,036` (`58b`) | `14,121,862,579,404,253` | `795` (`2`) | `0.000007` | `14,185,055` | `19,159,880` | `33,079,510` | `1.3507x` | `2.3320x` |
| `997` | `993,252,379,076,585,312` (`60b`) | `31,039,136,846,143,291` | `1,003` (`0`) | `0.000006` | `21,704,757` | `30,688,411` | `51,355,986` | `1.4139x` | `2.3661x` |
| `1277` | `4,580,927,071,802,750,520` (`62b`) | `40,563,041` | `1,337` (`2`) | `0.209926` | `31,232,835` | `45,197,199` | `80,725,543` | `1.4471x` | `2.5846x` |
| `1543` | `13,644,015,382,080,985,324` (`64b`) | `7,688,137,934,461` | `1,557` (`2`) | `0.000562` | `44,313,081` | `60,342,846` | `109,541,531` | `1.3617x` | `2.4720x` |

### `R5-L2` Seed-1 Stage Breakdown, 2-Hit Conic Bucketing & `b = 16` Pass Reduction

| `p` | `4h / 3h / 2h(split/test)` | `SGE cols` | `b=8` Passes | `b=8` Zero-Mul Ops | `R5` LA FPM vs `R4` LA FPM | `b=16` Passes (`vs b=8`) | `b=16` Total FPM |
|---:|---|---:|---:|---:|---|---:|---:|
| `251` | `7 / 4 / 1 (2/50)` | `285 -> 245` | `104` | `4,398,784` | `2,752,893` vs `3,760,613` (`1.3661x`) | — | — |
| `509` | `14 / 9 / 2 (3/77)` | `541 -> 400` | `161` | `10,646,370` | `7,009,494` vs `8,300,356` (`1.1842x`) | — | — |
| `733` | `12 / 24 / 6 (6/112)` | `782 -> 563` | `224` | `20,272,140` | `12,627,458` vs `17,610,490` (`1.3946x`) | — | — |
| `997` | `16 / 17 / 5 (6/159)` | `987 -> 712` | `278` | `32,134,272` | `19,629,103` vs `28,625,414` (`1.4583x`) | `146` (`1.9041x`) | `41,836,469` |
| `1277` | `21 / 26 / 9 (9/181)` | `1,293 -> 866` | `338` | `49,331,152` | `28,891,058` vs `42,854,450` (`1.4833x`) | `176` (`1.9205x`) | `60,145,123` |
| `1543` | `23 / 29 / 9 (9/220)` | `1,522 -> 1,047` | `404` | `70,300,872` | `41,640,895` vs `57,681,843` (`1.3852x`) | `209` (`1.9330x`) | `85,121,542` |

- **Empirical Log-Log Scaling Fits (`asymptotic_fits`)**:
  - **Above-crossover 5-rung fit (`p in {509, 733, 997, 1277, 1543}`)**: `beta_Phi6_R5 = 1.4593` (`R^2 = 0.9974`, closely tracking Theorem 5's `3/2 = 1.5000`) vs `beta_Hyp_OddGray = 1.6562` (`R^2 = 0.9988`, closely tracking GTTD `5/3 = 1.6667`), giving an observed exponent drop **`Delta_beta = 0.1968`** (theory `1/6 = 0.1667`). [pcc:unverified]
  - **All-6-rung fit (`p in {251..1543}`, including sub-crossover `p = 251`)**: `beta_Phi6_R5 = 0.8582` (`R^2 = 0.7896`), `beta_Phi6_R4 = 1.0245` (`R^2 = 0.8663`), `beta_Hyp_OddGray = 1.5140` (`R^2 = 0.9948`), `Delta_beta = 0.6557`. [pcc:unverified]
- **Honest `b = 16` Wall-Clock / FPM Tradeoff**: On `p in {997, 1277, 1543}`, `b = 16` (`32x32` Matrix BM, `0` dense fallback) cuts sequential `SpMV` passes by **`1.9041x..1.9330x`** (`278 -> 146`, `338 -> 176`, `404 -> 209`) and saves up to `71,723,844` zero-mul ops, while increasing sequential scalar FPM (`1.92x`) due to `O(b^2)` Krylov projection and `32x32` Matrix BM arithmetic — confirming `b = 8` as the single-thread FPM optimum and `b = 16` as the parallel/distributed pass-count optimum. [pcc:unverified]
- **4-Rational-Node Showcase (`p = 251`, `a = 246, b = 13`, `#J = 276,825,203,625,988`, `r = 61,957,297,141`)**: Recovers `[d_hat] D_1 == D_2` with `descent_group_ops = 0` in **`8,305,797` FPM** (`relation = 1,261,930`, `la = 2,504,157`, `descent = 4,044,579`, `4` 4-hit / `4` 3-hit / `2` 2-hit `deg 2` rels [`2/48` Pellet], `308` 3-node rels, `39` 1-node rels, `0` deg-5 fallback, `SGE 272 -> 225`, `98` passes, `3,684,408` zero-mul ops — beating Round 4's `8,768,376` FPM). [pcc:unverified]

---

## Suite 2 — `R5-L3` 2D Bi-Gray + Sign-Split Zero-Mul CSR BW & 6-Way Identical-Matrix LA Ablation

Across `p in {73, 131, 251}` (`3` seeds/rung plus paired independent-seed A/A), `R5-L3` beats `Frozen-R4-BiGray` on **`3/3`** rungs (`1.0112x..1.1193x`) and `Frozen-R2-OddGray` by **`2.4978x..4.6475x`** (`0.0382..0.0684 fmul/FB-step`, `descent_group_ops = 0`). [pcc:unverified]

| `p` | `|FB|` | `|FB|/sqrt(r)` | `R5-L3` Med FPM | `R4-L3` Med FPM | `OddGray` Med FPM | `R5 vs R4` | `R5 vs OddGray` | `fmul/FB` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `73` | `38` | `0.088742` | `1,633,320` | `1,651,672` | `7,590,803` | `1.0112x` | `4.6475x` | `0.0684` |
| `131` | `75` | `0.053159` | `1,298,924` | `1,450,931` | `4,148,284` | `1.1170x` | `3.1936x` | `0.0605` |
| `251` | `133` | `0.000122` | `3,238,228` | `3,624,529` | `8,088,486` | `1.1193x` | `2.4978x` | `0.0382` |

### 6-Way Identical-Matrix LA Ablation (`100%` 6-Way Proportionality, `0` Dense Fallback)

| `p` | `cols / nnz` (`unit %`) | `Scalar b=1` | `R4 Del b=4` | `R4 Del b=8` | `R5 SignSplit b=4` | `R5 SignSplit b=8` (`vs R4 b=8`) | `R5 SignSplit b=16` (`passes vs b=1 / b=8`) |
|---:|---|---:|---:|---:|---:|---:|---:|
| `73` | `38 / 1,311` (`94.97%`) | `117p / 328,142` | `41p / 76,790` | `26p / 189,414` | `41p / 74,934` | `26p / 159,014` (`1.1912x`) | `20p / 488,886` (`5.8500x / 1.3000x`) |
| `131` | `75 / 2,352` (`97.07%`) | `228p / 1,144,908` | `68p / 227,533` | `41p / 527,351` | `68p / 197,686` | `41p / 410,390` (`1.2850x`) | `26p / 1,024,478` (`8.7692x / 1.5769x`) |
| `251` | `133 / 3,985` (`98.24%`) | `402p / 3,416,937` | `113p / 637,414` | `62p / 1,322,842` | `113p / 515,957` | `62p / 984,351` (`1.3439x`) | `38p / 2,371,663` (`10.5789x / 1.6316x`) |

- On `94.97%..98.24%` unit (`+-1`) entries, `R5 SignSplit b=4` beats `Scalar b=1` by **`4.38x..6.62x`** (`3,416,937 -> 515,957` at `p = 251`) and beats `R4 Del b=4` by **`1.025x..1.235x`**; `R5 SignSplit b=8` beats `R4 Del b=8` by **`1.1912x..1.3439x`**; and `R5 SignSplit b=16` cuts sequential `SpMV` passes by **`5.8500x..10.5789x`** vs `Scalar b=1` (`402 -> 38` at `p = 251`). [pcc:unverified]

---

## Suite 3 — `R5-L4` Order-Free (`r = None`) Unimodular `Z`-SGE Multi-Target (`K in {1, 4, 16, 32}`)

Without any prior knowledge of `#J(C_6)(F_p)` or `r`, exact order `r` and all **`159/159`** discrete logarithms (`53` targets per prime across `p in {29, 31, 37}`) are recovered using `2` 61-bit CRT primes per run with `descent_group_ops = 0`. [pcc:unverified]

| `p` | Recovered `r` | `|FB|` | `K = 1` FPM/target | `K = 4` FPM/target | `K = 16` FPM/target | `K = 32` FPM/target | `K=32` Amortization |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `29` | `9,509,029` | `17` | `65,000,024.00` | `16,636,134.75` | `4,385,670.88` | `2,459,052.06` | `26.4329x` |
| `31` | `57,727` | `20` | `27,186,097.00` | `6,814,330.00` | `1,754,515.31` | `910,392.75` | `29.8619x` |
| `37` | `374,713` | `23` | `21,543,232.00` | `5,441,633.25` | `1,401,878.81` | `728,492.91` | `29.5723x` |

---

## Suite 4 — Scientific Controls & Verification

- **Paired Independent-Seed A/A (`9` pairs across `p in {73, 131, 251}`)**: `aa_median_ratio = 0.9835` (`min = 0.8173`, `max = 1.0879`). [pcc:unverified]
- **Negative Controls**: `5/5` rejected (corrupted non-curve target rejected by `R5-L3`, `R4-L3`, `OddGray`, and `OrderFree`; non-subgroup divisor outside `<D_1>` rejected by `R5-L3`). [pcc:unverified]
- **Special-Curve Guards**: `4/4` rejected (`j = 0`, `j = 1728`, `y^2 = x^{13} + 1`, `y^2 = x^{13} + x`). [pcc:unverified]
- **Deterministic Replay**: `1/1` in-process replay (`2` disjoint control solves) plus independent cross-process `--out` replay matching `receipts/r5_genus6_campaign.json` (`34,580` bytes) with **`0`-byte `cmp -s` diff**. [pcc:unverified]
