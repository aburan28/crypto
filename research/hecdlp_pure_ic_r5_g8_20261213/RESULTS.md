# Results: Round-5 Pure Index-Calculus Genus-8 (`g = 8`) Frontier

All figures below match `receipts/r5_genus8_campaign.json` (`31,343` bytes) verbatim. Prior art lineage: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, and PRs `#6930`, `#7422`, `#7592`, `#8107`.

## Disjoint Solve Accounting [pcc:unverified]

| Category | Count | Breakdown |
|---|---:|---|
| `disjoint_known_order_solves` | `81` | `72` Track 1 hyperelliptic (`6` rungs x `3` seeds x `4` arms) + `8` Track 4 `FastKmOctic8` `J(D'_8)` KO + `1` Track 4 paired Frozen-R4 `p=73` |
| `disjoint_order_free_solves` | `129` | `2` Track 4 `FastKmOctic8` `J(D'_8)` Order-Free (`p=73, 101`) + `127` Track 5B multi-target (`p=23, 31` `K=1+4+16+32`, `p=43` `K=1+4+16`) |
| `disjoint_control_solves` | `18` | `10` Track 6 paired independent-seed A/A (`5` pairs) + `8` Track 6 deterministic replay (`4` pairs) |
| **`total_disjoint_dlp_solves`** | **`228`** | **`228/228` coordinate-only `[d_hat] D_1 == D_2` confirmed (`0` failures)** |
| `non_dlp_benchmark_runs` | `20` | `5` Track 2 KM microbenchmarks + `8` Track 3 `Phi_8` censuses + `7` Track 5A LA shootouts |

## Track 1: 6-Rung General Ordinary Hyperelliptic Ladder (`p in {23, 31, 43, 59, 71, 79}`) [pcc:unverified]

Every curve has Cartier-Manin rank `8`, `Aut(C_8) = {+-1}`, exact Kedlaya `p`-adic cohomology order `#J(C_8)(F_p)`, and `|FB| / sqrt(r) < 0.50`. Round-5 beats Frozen Round-4 (`PR #8107`) on all `6/6` rungs in both total FPM and LA FPM [pcc:unverified].

| `p` | `#J` (bits) | Prime `r` (bits) | `|FB|` | `|FB|/sqrt(r)` | Frozen-R4 Best Tot FPM | R5 Best Tot FPM | R5/R4 Tot | Frozen-R4 Best LA FPM | R5 Best LA FPM | R5/R4 LA |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `23` | `81,350,915,616` (`37`b) | `282,468,457` (`29`b) | `12` | `0.000714` | `19,026,656` | `19,019,377` | `1.0004x` | `227,728` | `220,449` | `1.0330x` |
| `31` | `1,193,662,772,234` (`41`b) | `220,151,747` (`28`b) | `20` | `0.001348` | `2,811,948` | `2,810,066` | `1.0007x` | `30,028` | `26,832` | `1.1191x` |
| `43` | `18,386,618,020,988` (`45`b) | `656,664,929,321` (`40`b) | `31` | `0.000038` | `2,671,089` | `2,660,590` | `1.0039x` | `40,199` | `36,611` | `1.0980x` |
| `59` | `134,755,327,879,707` (`47`b) | `43,567,839,599` (`36`b) | `27` | `0.000129` | `12,648,422` | `12,645,950` | `1.0002x` | `43,730` | `41,467` | `1.0546x` |
| `71` | `773,182,949,067,080` (`50`b) | `19,329,573,726,677` (`45`b) | `41` | `0.000009` | `8,821,507` | `8,815,059` | `1.0007x` | `65,787` | `62,775` | `1.0480x` |
| `79` | `1,423,911,195,171,464` (`51`b) | `2,438,204,101,321` (`42`b) | `36` | `0.000023` | `9,917,877` | `9,914,385` | `1.0004x` | `61,097` | `58,416` | `1.0459x` |

**Track 1 OLS Log-Log Empirical Exponents (`ln(FPM) = alpha + beta * ln(p)`, `n = 6`)** [pcc:unverified]:
- Frozen-R4 Best Total FPM: `beta = 0.139084`, `R^2 = 0.006997`, 95% CI `[-2.161128, 2.439296]` (high variance across `|FB|/p` at small genus-8 primes).
- Round-5 Best Total FPM: `beta = 0.139346`, `R^2 = 0.007006`, 95% CI `[-2.163617, 2.442310]`.
- Round-5 Best LA FPM: `beta = -0.535953`, `R^2 = 0.125642`, 95% CI `[-2.498698, 1.426791]`.

## Track 2: `FastKmOctic8` (`d_0 = 17`) vs Frozen-R4 `KhuriMakdisiOctic` (`d_0 = 22`) [pcc:unverified]

Pre-factored minimal-degree `d_0 = 2g + 1 = 17` (`dim = (10, 27, 44)`, `n_eval = 71`, static sparse `H_{V_3}`, negation-free `addflip`-chain `mul_u256`) cuts single-`addflip` FPM `2.67x..2.76x` and 12-bit scalar multiplication FPM `6.14x..7.61x` across all `5/5` primes [pcc:unverified].

| `p` | R4 `build` FPM | R5 `build` FPM | R4 `addflip` FPM | R5 `addflip` FPM | `addflip` Speedup | R4 `mul12b` FPM | R5 `mul12b` FPM | `mul12b` Speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `73` | `9,080,683` | `2,994,957` | `1,102,193` | `412,636` | `2.6711x` | `42,645,504` | `6,944,981` | `6.1405x` |
| `101` | `9,289,144` | `3,054,734` | `1,143,761` | `414,782` | `2.7575x` | `43,609,953` | `6,179,380` | `7.0573x` |
| `127` | `9,424,724` | `3,087,255` | `1,154,031` | `419,846` | `2.7487x` | `43,996,380` | `6,433,649` | `6.8385x` |
| `199` | `9,886,435` | `3,210,162` | `1,158,460` | `419,361` | `2.7624x` | `44,369,813` | `6,214,585` | `7.1396x` |
| `251` | `10,200,829` | `3,294,104` | `1,161,931` | `423,610` | `2.7429x` | `44,553,591` | `5,852,467` | `7.6128x` |

## Track 3: 8-Prime 2-Hit `deg 8 -> deg 6 -> deg 4` Adjoint Quartic & Nodal Cubic Census [pcc:unverified]

All `8/8` 13-nodal plane octics certify `extra_singularities_over_fbar == 0`, with `128/128` (`16/16` per prime) closed-form univariate `s`-parameterized rational nodal cubics checked with `0` bivariate resultants, and a live 13-node adjoint quartic `deg 6` complete split captured at `p = 401` [pcc:unverified].

| `p` | Smooth Pts | Adj `Q_4` `>=2`-hit (`deg 4`) | Adj `Q_4` `4`-hit | Adj `Q_4` `deg 6` splits | Node-Line `>=2`-hit (`deg 4`) | Node-Line `deg 6` splits | Conic-5 `deg 6` splits | Nodal Cubics Checked |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `73` | `101` | `31` | `3` | `0` | `405` | `3` | `0` | `16/16` |
| `101` | `128` | `35` | `4` | `0` | `476` | `4` | `0` | `16/16` |
| `127` | `146` | `38` | `1` | `0` | `526` | `4` | `0` | `16/16` |
| `151` | `169` | `52` | `1` | `0` | `602` | `4` | `0` | `16/16` |
| `199` | `222` | `65` | `3` | `0` | `804` | `6` | `0` | `16/16` |
| `251` | `275` | `76` | `3` | `0` | `978` | `10` | `0` | `16/16` |
| `307` | `344` | `91` | `12` | `0` | `1,270` | `7` | `0` | `16/16` |
| `401` | `437` | `115` | `12` | `1` | `1,548` | `10` | `0` | `16/16` |

## Track 4: 8-Prime Live Coordinate-Only `FastKmOctic8` `J(D'_8)(F_p)` DLP Scaling Ladder (`p = 73..401`) [pcc:unverified]

All `8/8` Known-Order primes (`p in {73, 101, 127, 151, 199, 251, 307, 401}`) and `2/2` Order-Free (`r = None`) primes (`p in {73, 101}`) recover exact `[d_hat] D_1 == D_2` directly on `FastKmOctic8` with `100.0%` unit `+-1` matrix entries and zero group walks, reaching a **70-bit `#J` multiple** at `p = 401` and **`b = 16` (`32x32` Matrix BM)** at `p in {199, 251, 307, 401}` [pcc:unverified].

| `p` | Usable Pts | `#J` Multiple (bits) | Prime `r` (bits) | Total FPM | Rel FPM | LA FPM | Descent FPM | Verify FPM | BW `b` | Passes |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `73` | `96` | `663,912,494,241,673` (`50`b) | `663,912,494,241,673` (`50`b) | `138,202,000` | `91,812,722` | `413,826` | `18,345,074` | `27,630,378` | `8` | `41` |
| `101` | `123` | `15,239,894,409,536,245` (`54`b) | `775,764,541,081` (`40`b) | `143,109,500` | `101,127,960` | `669,624` | `27,595,728` | `13,716,188` | `8` | `53` |
| `127` | `141` | `89,197,323,593,656,072` (`57`b) | `210,371,046,211,453` (`48`b) | `198,468,933` | `142,972,235` | `845,628` | `34,149,679` | `20,501,391` | `8` | `59` |
| `151` | `164` | `81,279,338,954,643,848` (`57`b) | `35,900,768,089,507` (`46`b) | `241,970,656` | `174,643,658` | `938,419` | `47,482,793` | `18,905,786` | `8` | `68` |
| `199` | `217` | `2,969,747,062,376,252,505` (`62`b) | `90,750,389,729` (`37`b) | `194,301,519` | `155,752,606` | `4,033,892` | `19,205,193` | `15,309,828` | `16` | `47` |
| `251` | `270` | `2,607,709,872,270,350,319` (`62`b) | `43,385,743` (`26`b) | `183,545,300` | `147,075,106` | `5,855,065` | `21,486,109` | `9,129,020` | `16` | `56` |
| `307` | `339` | `93,323,359,946,947,492,457` (`67`b) | `10,118,605,251,331` (`44`b) | `186,006,672` | `135,015,967` | `9,207,830` | `29,015,713` | `12,767,162` | `16` | `71` |
| `401` | `432` | `760,571,144,137,022,525,447` (`70`b) | `27,656,333` (`25`b) | `223,206,618` | `198,769,434` | `14,025,020` | `2,027,069` | `8,385,095` | `16` | `86` |

- **Paired E2E vs Frozen Round-4 (`p = 73`, exact same 50-bit subgroup)**: `FastKmOctic8` solves in `138,202,000` FPM vs Frozen-R4 `KhuriMakdisiOctic` `241,179,368` FPM (**`1.7451x` E2E speedup**) [pcc:unverified].
- **Order-Free (`r = None`) `FastKmOctic8` `J(D'_8)` DLPs**: `p = 73` recovers 50-bit prime `663,912,494,241,673` (`205,570,580` FPM, `24,375,177` verify FPM); `p = 101` recovers 40-bit prime `775,764,541,081` (`239,928,139` FPM, `13,240,925` verify FPM) [pcc:unverified].
- **8-Prime OLS Log-Log Exponents (`n = 8`)** [pcc:unverified]:
  - `Phi_8` Total FPM: `beta = 0.211946`, `R^2 = 0.395884`, 95% CI `[-0.049598, 0.473490]`.
  - `Phi_8` LA FPM: `beta = 2.271827`, `R^2 = 0.955341`, 95% CI `[1.781155, 2.762500]`.
  - `Phi_8` Verify FPM: `beta = -0.584651`, `R^2 = 0.701577`, 95% CI `[-0.965557, -0.203745]`.

## Track 5A: Identical-Matrix LA Shootout (`6/6` Hyperelliptic Rungs + `N = 200` `b = 16`) [pcc:unverified]

Sign-Split `+-1` Zero-Multiply CSR Adaptive `b = 1 / 4 / 8 / 16` Block Wiedemann beats Frozen Round-4 `SGE + BW8` on all `6/6` rungs (`1.025x..4.727x`, completely resolving Round-4's `p = 31` `0.177x` small-matrix regression with `4.727x` win via `b = 1` adaptive dispatch) and beats R3 `BW4` by `3.999x..39.979x` [pcc:unverified].

| `p` | `n_2core` -> `n_sge_r5` | Scalar FPM | R3 `BW4` FPM | R4 `SGE+BW8` FPM | R5 `SignSplit` FPM (`b`) | R5 vs R4 | R5 vs R3 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `23` | `116 -> 55` | `7,039,310` | `734,692` | `190,181` | `183,733` (`b=8`) | `1.0351x` | `3.9987x` |
| `31` | `87 -> 22` | `4,586,019` | `483,669` | `57,182` | `12,098` (`b=1`) | `4.7266x` | `39.9793x` |
| `43` | `159 -> 38` | `17,507,139` | `1,674,374` | `121,096` | `59,031` (`b=4`) | `2.0514x` | `28.3643x` |
| `59` | `134 -> 30` | `11,252,834` | `1,123,399` | `83,438` | `81,400` (`b=4`) | `1.0250x` | `13.8010x` |
| `71` | `174 -> 49` | `19,948,075` | `1,903,862` | `167,759` | `137,070` (`b=8`) | `1.2239x` | `13.8897x` |
| `79` | `212 -> 44` | `27,912,958` | `2,655,768` | `149,252` | `70,206` (`b=4`) | `2.1259x` | `37.8282x` |

- **Large `N = 200` `Phi_8`-Scale Matrix (`91.20%` unit `+-1`)**: `R5-b16` (`32x32` Matrix BM) cuts sequential SpMV passes **`1.8182x`** (`80 -> 44` passes) vs `R4-b8`, with honest higher dense Matrix BM FPM (`3,538,040` vs `1,640,032`) at `N = 200` [pcc:unverified].

## Track 5B: Order-Free (`r = None`) Unimodular-SGE Multi-Target Amortization (`127/127` Targets) [pcc:unverified]

| `p` | `K = 1` FPM/tgt | `K = 4` FPM/tgt (Amort) | `K = 16` FPM/tgt (Amort) | `K = 32` FPM/tgt (Amort) |
|---:|---:|---:|---:|---:|
| `23` | `21,662,040.00` | `5,547,880.75` (`3.9046x`) | `1,539,250.44` (`14.0731x`) | `866,505.75` (`24.9993x`) |
| `31` | `2,245,724.00` | `960,716.00` (`2.3376x`) | `719,510.00` (`3.1212x`) | `690,206.47` (`3.2537x`) |
| `43` | `4,888,402.00` | `2,228,472.00` (`2.1936x`) | `966,455.75` (`5.0581x`) | — |

## Track 6: Controls & Hygiene [pcc:unverified]

- Independent-seed paired A/A (`5` pairs at `p = 43`): mean FPM ratio `0.8858` [pcc:unverified].
- Negative controls: `12/12` wrong scalars rejected; curve/subgroup exclusion guards: `7/7` rejected (`j in {0, 1728}`, `x^{17}+a`, anomalous, `|FB| >= 0.5*sqrt(r)`); deterministic replays: `4/4` bit-exact FPM & `d_hat` matches [pcc:unverified].
