# Round-5 Genus-9 Pure Index Calculus Results (`hecdlp_pure_ic_r5_g9_20261213`)

All numbers below are transcribed verbatim from the deterministically replayed receipt file `receipts/r5_genus9_campaign.json` (`0`-byte bitwise `--out` replay diff, `16/16` release tests passing, `0` clippy warnings, `0` non-IC matches) [pcc:unverified].

## 1. Disjoint Solve Accounting Ledger

| Category | Disjoint Verified Solves | Notes |
| --- | ---: | --- |
| Known-Order DLP (`Part A` 4 + `Part B` 24 ladder + `Part B` 8 `D_cap=4`) | `36` | `100%` coordinate-only `[d_hat] D_1 == D_2` verified [pcc:unverified] |
| Order-Free DLP (`Part A` 1 `FastKmJac9` `p=59` + `Part C` 53 `K=1..32`) | `54` | `r = None`, `100%` exact prime `r` recovery & verification [pcc:unverified] |
| Control DLP (`Part D` 4 paired A/A + 1 replay) | `5` | Independent-seed A/A + bit-exact deterministic replay [pcc:unverified] |
| **Total Disjoint DLP Solves** | **`95`** | `95/95` verified, `0` failures, `0` secret scalar access [pcc:unverified] |
| Non-DLP Benchmark Runs (`Part A` 1 group-op + 4 adjoint sweeps) | `5` | Strictly separated from DLP solve accounting [pcc:unverified] |

## 2. Part A (`R5-L2`): Pre-Factored Minimal-$d_0 = 19$ `FastKmJac9`, 2-Hit Adjoints & Multi-Prime Standalone `J(D'_9)(F_p)` DLP

### 2.1 Group-Op Speedup (`p = 59`, `d_0 = 19`, `dim = (11, 30, 49)`)

On the exact same minimal-degree $d_0 = 19$ Khuri-Makdisi curve (`p = 59`, `curve_seed = 87`), pre-factored `FastKmJac9` (`CompactRref` pivot swaps, sparse transposed basis tables, signed-flip `scalar_mul`) cuts `add + double + scalar_mul(5)` cost **`3.0223x`** vs frozen Round-4 `KhuriMakdisiJac9` (`4,197,064 -> 1,388,712` FPM, setup `5,754` FPM, `exact_group_parity = true`) [pcc:unverified].

### 2.2 2-Hit 12-Node Adjoint Quartic Bucketing (`H^0(P^2, I_Sigma(4))`, `dim = 3`)

| Prime `p` | `j(h)` | Smooth Pts | `dim(I_4)` | Anchors / Pencils | 2-Hit (`deg 5`) | 3-Hit (`deg 4`) | 4+-Hit (`deg <= 3`) | Tetragonal `deg 4` | Bucket FPM | FPM / `deg <= 5` | FPM / `deg <= 4` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `59` | `44` | `64` | `3` | `64` / `64` | `979` | `0` | `176` | `3` | `34,992` | `30.22` | `195.49` |
| `101` | `20` | `101` | `3` | `64` / `64` | `1,487` | `0` | `244` | `4` | `54,984` | `31.69` | `221.71` |
| `151` | `31` | `138` | `3` | `64` / `64` | `2,128` | `59` | `251` | `5` | `75,040` | `30.72` | `238.22` |
| `251` | `21` | `248` | `3` | `64` / `64` | `4,540` | `0` | `318` | `5` | `134,408` | `27.64` | `416.12` |

### 2.3 Multi-Prime Live Standalone `FastKmJac9` `J(D'_9)(F_p)` DLP Ladder (`p = 59..139`)

Every row below is a standalone coordinate-only `[d_hat] W_D1 == W_D2` solve directly on `FastKmJac9` (`d_0 = 19, dim = (11, 30, 49)`, Cartier-Manin rank `9`, zero `C_9` fallback, zero fake gauge rows, `d1_descent_km_verified = d2_descent_km_verified = verified_direct_fast_km = true`) [pcc:unverified].

| Prime `p` (`cseed`) | Mode (`seed`) | `j(h)` | `#J` (bits) | Subgroup `r` (bits) | `|B|` (`|B|/sqrt(r)`) | Rels (`tet/node/K`) | `SpMV` (`pm1`) | Total FPM | Harvest FPM | Descent FPM | Order-Rec FPM | LA FPM | Verify FPM |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `59` (`87`) | Known-Ord (`1`) | `48` | `13,158,950,099,549,568` (`54b`) | `729,108,493,991` (`40b`) | `78` (`0.000091`) | `84` (`2/0/82`) | `25` (`99.80%`) | `406,357,535` | `301,846,796` | `93,360,274` | `0` | `244,171` | `10,906,294` |
| `59` (`87`) | **Order-Free** (`3`) | `48` | `13,158,950,099,549,568` (`54b`) | `729,108,493,991` (`40b`) | `78` (`0.000091`) | `96` (`2/0/94`) | `25` (`99.83%`) | `660,255,308` | `370,301,511` | `118,601,439` | `159,680,860` | `246,355` | `11,425,143` |
| `73` (`326`) | Known-Ord (`1`) | `48` | `81,684,218,296,415,580` (`57b`) | `1,618,791,484,273` (`41b`) | `88` (`0.000069`) | `94` (`3/0/91`) | `29` (`99.91%`) | `401,040,066` | `251,983,456` | `135,660,884` | `0` | `317,976` | `13,077,750` |
| `101` (`130`) | Known-Ord (`1`) | `67` | `1,466,324,906,944,859,712` (`61b`) | `848,567,654,481,979` (`50b`) | `124` (`0.000004`) | `130` (`4/0/126`) | `37` (`99.93%`) | `207,656,126` | `79,222,849` | `99,128,084` | `0` | `548,733` | `28,756,460` |
| `139` (`177`) | Known-Ord (`1`) | `54` | `24,765,324,178,922,634,076` (`65b`) | `46,237,433,401,273` (`46b`) | `170` (`0.000025`) | `176` (`7/0/169`) | `49` (`99.93%`) | `232,547,004` | `80,214,940` | `115,903,123` | `0` | `975,781` | `35,453,160` |

Key takeaways:
- At `p = 59`, known-order `FastKmJac9` cuts standalone `J(D'_9)` DLP cost **`9.09x`** vs Round-4's `3.694B` FPM (`406,357,535` FPM), while the **Order-Free (`r = None`)** run recovers the exact `40`-bit subgroup prime `729,108,493,991` purely from `D'_9` relations (`660,255,308` FPM total, `159,680,860` FPM order recovery) [pcc:unverified].
- At `p = 101` (`61`-bit `#J`, `50`-bit `r`) and `p = 139` (`65`-bit `#J`, `46`-bit `r`), larger `|B|/p` ratios (`124/101`, `170/139`) drive harvest and descent costs below `p = 59` (`207.66M` and `232.55M` FPM total), with `99.93%` unit `+-1` entries and sub-`1M` FPM linear algebra (`548,733` and `975,781` FPM) [pcc:unverified].

## 3. Part B (`R5-L3 / R5-L4`): 6-Rung Hyperelliptic Scaling Ladder (`p = 19..53`)

### 3.1 Head-to-Head Across `p in {19, 23, 29, 37, 47, 53}` (Up to `52`-bit `#Jac` / `45`-bit `r`)

| Prime `p` (`#Jac`, `r`, `|B|`, `|B|/sqrt(r)`) | Arm | Total FPM | Rel FPM | LA FPM | `jops` | Active Cols (`elim`) | `SpMV` (`b`) | Zero-Mul Ops (`pm1%`) | Speedup vs R4 (LA) / vs R3 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `19` (`39b`, `23b`, `10`, `0.004328`, `2` seeds) | `Frozen-R3-OddPencil` | `29,328,316` | `26,406,098` | `549,537` | `3,524` | `97` (`0`) | `289` (`1`) | `0` (`0.00%`) | — |
| | `Frozen-R4-BiGray-BW8` | `20,518,342` | `19,450,541` | `798,352` | `1,539` | `100` (`6`) | `43` (`8`) | `0` (`0.00%`) | — |
| | **`R5-L3-SignSplitBW8`** | **`19,846,513`** | `19,450,541` | **`126,523`** | `1,539` | **`63`** (`43`) | `37` (`4`) | `233,440` (`74.84%`) | **`1.0339x`** (**`6.3099x`**) / **`1.4778x`** |
| `23` (`41b`, `16b`, `7`, `0.032678`, `2` seeds) | `Frozen-R3-OddPencil` | `48,464,851` | `46,021,662` | `803,481` | `5,307` | `123` (`0`) | `367` (`1`) | `0` (`0.00%`) | — |
| | `Frozen-R4-BiGray-BW8` | `30,900,711` | `29,407,843` | `1,269,575` | `2,720` | `129` (`9`) | `55` (`8`) | `0` (`0.00%`) | — |
| | **`R5-L3-SignSplitBW8`** | **`29,939,212`** | `29,407,843` | **`317,365`** | `2,720` | **`79`** (`62`) | **`25`** (`8`) | `397,664` (`76.58%`) | **`1.0321x`** (**`4.0004x`**) / **`1.6188x`** |
| `29` (`44b`, `23b`, `12`, `0.005035`, `1` seed) | `Frozen-R3-OddPencil` | `115,769,338` | `111,775,631` | `1,459,573` | `8,014` | `163` (`0`) | `487` (`1`) | `0` (`0.00%`) | — |
| | `Frozen-R4-BiGray-BW8` | `56,115,181` | `53,541,893` | `2,280,782` | `3,619` | `180` (`9`) | `73` (`8`) | `0` (`0.00%`) | — |
| | **`R5-L3-SignSplitBW8`** | **`54,377,927`** | `53,541,893` | **`543,528`** | `3,619` | **`105`** (`84`) | **`33`** (`8`) | `756,960` (`78.29%`) | **`1.0319x`** (**`4.1963x`**) / **`2.1290x`** |
| `37` (`47b`, `24b`, `17`, `0.004550`, `1` seed) | `Frozen-R3-OddPencil` | `117,337,719` | `109,398,416` | `5,234,357` | `6,339` | `312` (`0`) | `934` (`1`) | `0` (`0.00%`) | — |
| | `Frozen-R4-BiGray-BW8` | `50,875,385` | `44,313,044` | `6,268,963` | `2,095` | `311` (`45`) | `121` (`8`) | `0` (`0.00%`) | — |
| | **`R5-L3-SignSplitBW8`** | **`45,789,150`** | `44,313,044` | **`1,182,728`** | `2,095` | **`166`** (`190`) | **`47`** (`8`) | `1,864,544` (`81.85%`) | **`1.1111x`** (**`5.3004x`**) / **`2.5626x`** |
| `47` (`51b`, `35b`, `26`, `0.000195`, `1` seed) | `Frozen-R3-OddPencil` | `138,330,005` | `121,866,490` | `12,364,117` | `5,993` | `477` (`0`) | `1,429` (`1`) | `0` (`0.00%`) | — |
| | `Frozen-R4-BiGray-BW8` | `70,531,256` | `53,884,659` | `16,201,923` | `1,483` | `506` (`62`) | `196` (`8`) | `0` (`0.00%`) | — |
| | **`R5-L3-SignSplitBW8`** | **`57,502,897`** | `53,884,659` | **`3,173,564`** | `1,483` | **`284`** (`284`) | **`77`** (`8`) | `5,184,176` (`83.70%`) | **`1.2266x`** (**`5.1053x`**) / **`2.4056x`** |
| `53` (`52b`, `45b`, `30`, `0.000006`, `1` seed) | `Frozen-R3-OddPencil` | `160,199,563` | `135,408,598` | `19,386,117` | `6,935` | `597` (`0`) | `1,789` (`1`) | `0` (`0.00%`) | — |
| | `Frozen-R4-BiGray-BW8` | `91,907,016` | `66,255,822` | `25,120,959` | `1,621` | `635` (`74`) | `244` (`8`) | `0` (`0.00%`) | — |
| | **`R5-L3-SignSplitBW8`** | **`71,390,832`** | `66,255,822` | **`4,604,775`** | `1,621` | **`345`** (`364`) | **`93`** (`8`) | `7,900,416` (`84.41%`) | **`1.2874x`** (**`5.4554x`**) / **`2.2440x`** |

### 3.2 6-Rung Empirical OLS Log-Log Scaling Exponents

| Arm | `beta` vs `p` (Total FPM) | `beta` vs `#Jac` (Total FPM) | `beta` vs `p` (LA FPM) |
| --- | ---: | ---: | ---: |
| `Frozen-R3-OddPencilSieve-IC` | `1.5526` | `0.1672` | — |
| `Frozen-R4-BiGray-MarkowitzSGE-BW8-IC` | `1.3015` | `0.1408` | `3.4442` |
| **`R5-L3-BiGray-SGE-SignSplitBW8-IC`** | **`1.0787`** | **`0.1161`** | **`3.4072`** |

### 3.3 Identical-Matrix `D_cap = 4` Ablation (`R5-SignSplit-BW8` vs `Frozen-R4-Delayed-BW8`)

| Prime `p` | Identical Active Cols | Frozen-R4 LA FPM (`SpMV`) | R5-SignSplit LA FPM (`SpMV`) | R5 Zero-Mul `SpMV` Ops | LA FPM Speedup | `SpMV` Speedup |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `19` | `52` | `156,134` (`43`) | `91,594` (`31`) | `145,400` | `1.7046x` | `1.3871x` |
| `23` | `58` | `194,959` (`49`) | `113,306` (`35`) | `151,920` | `1.7206x` | `1.4000x` |
| `29` | `94` | `723,691` (`40`) | `431,211` (`29`) | `535,472` | `1.6783x` | `1.3793x` |
| `37` | `150` | `1,691,371` (`61`) | `985,635` (`43`) | `1,431,392` | `1.7160x` | `1.4186x` |

## 4. Part C (`R5-L4`): Order-Free (`r = None`) Unimodular-SGE Multi-Target CRT (`p = 19`)

All `53/53` disjoint targets recover exact prime subgroup order `r = 5,337,377` (`23` bits) with `all_verified = true` [pcc:unverified].

| Batch `K` | Target Slice | SGE Cols (`orig -> core`) | Cold Order+Kernel FPM | Mean Marginal Descent FPM | Amortized FPM / Target | Speedup vs `K = 1` |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| `1` | `[0..1]` | `100 -> 96` | `54,639,509` | `74,172.00` | `54,713,681.00` | `1.0000x` |
| `4` | `[1..5]` | `99 -> 93` | `36,945,595` | `697,756.75` | `9,934,155.50` | `5.5076x` |
| `16` | `[5..21]` | `101 -> 97` | `59,273,128` | `247,320.12` | `3,951,890.62` | `13.8449x` |
| `32` | `[21..53]` | `99 -> 99` | `50,829,081` | `382,406.97` | `1,970,815.75` | `27.7619x` |

## 5. Part D: Controls, Negative Tests & Policy Audit

- **Paired Independent-Seed A/A Control (`p = 19`, `R5-L3`)**: Block A (`seeds 101..=102`) median `31,117,733` FPM vs Block B (`seeds 201..=202`) median `31,323,631` FPM (**`aa_ratio = 0.9934`**) [pcc:unverified].
- **Deterministic Replay**: In-process replay (`seed = 307`) `deterministic_replay_identical = true`; independent cross-process `--out` campaign replay matches `receipts/r5_genus9_campaign.json` with **`0`-byte `cmp -s` diff** [pcc:unverified].
- **Negative & Policy Guard Rejections**: `negative_off_curve_rejected = true`, `negative_composite_order_rejected = true`, `negative_non_subgroup_rejected = true`, `policy_reject_j0 = true`, `policy_reject_j1728 = true`, `policy_reject_isotrivial = true`, `policy_reject_anomalous = true`, `policy_reject_fb_too_large = true` (`8/8` enforced) [pcc:unverified].
- **Honest Limitations**: On `Part A` (`FastKmJac9`), relation harvesting and target descent remain dominated by `deg 12 / 16 / 19` pencil buckets rather than linear algebra (`< 1M` FPM), and 2-hit 12-node adjoint quartic buckets (`deg 5 / 4`) are benchmarked as a standalone geometric primitive rather than yet wired into `J(D'_9)` relation harvesting; on `Part B`, `p = 29..53` use `1` seed per rung to keep full campaign replay practical on 2 jobs (`68.4s` user / `71.0s` wall) [pcc:unverified].

## 6. Provenance & Citations

- KB receipts: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`.
- Lab notes: `crypto:src/cryptanalysis/genus_ladder.rs`, `workspace:docs/notes/higher-genus-20261121/README.md`, `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.
- Prior rounds: `PR #6931` (Round-1), `PR #7423` (Round-2), `PR #7593` (Round-3), `PR #8108` (Round-4).
