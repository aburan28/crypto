# Round-4 Pure-IC Genus-6 Experimental Results (`hecdlp_pure_ic_r4_g6_20261210`)

Date: 2026-12-10
Branch: `codex/hecdlp-pure-ic-r4-g6-20261210`
Receipt Artifact: `research/hecdlp_pure_ic_r4_g6_20261210/receipts/r4_genus6_campaign.json` (`40,771` bytes, timestamp-free deterministic JSON, `0`-byte bitwise `--out` replay diff). [pcc:unverified]
Standing: All empirical numbers and comparisons in this document carry standing `[pcc:unverified]` and match `receipts/r4_genus6_campaign.json` verbatim. [pcc:unverified]

## 1. Cited Prior Art and Disjoint Solve Accounting

### KB and Prior-Round Lineage

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Linear Gaudry/Diem factor bases and Frobenius-orbit quotients.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Index calculus on hyperelliptic Jacobians with effective endomorphisms.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao first-fall-degree audit and explicit algebraic degree bookkeeping.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Cross-genus Poincare-factor embedding order-inflation floor.
- Prior merged Genus-6 rounds: Round 1 (`PR #6928`), Round 2 (`PR #7420`), and Round 3 (`PR #7590`), plus `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 5 plane-sextic `d(6) = 6` prediction). [pcc:unverified]

### Strictly Disjoint `solve_accounting` Ledger

| Accounting Key | Exact Count | Breakdown |
|---|---:|---|
| `disjoint_known_order_solves` | `52` | Suite 2 (`3` primes x `3` seeds x `3` arms = `27`) + Suite 3 (`4` primes x `2` seeds x `3` arms = `24`) + Suite 3 4-Node Showcase (`1`) |
| `disjoint_order_free_solves` | `159` | Suite 4 (`3` primes `p in {29, 31, 37}` x `[1 + 4 + 16 + 32 = 53]` targets) |
| `disjoint_control_solves` | `13` | Suite 2 independent-seed paired A/A (`9`) + Suite 5 disjoint bitwise replay solves (`4`) |
| `total_disjoint_dlp_solves` | `224` | `52 + 159 + 13 = 224` (`224 / 224` verified coordinate-only `[d_hat] D_1 == D_2` on `Jac(C_6)`, `0` failures) |
| `non_dlp_benchmark_runs` | `24` | Suite 1A (`12` Pellet cells) + Suite 1B (`9` scaled NTT cells) + Suite 2 (`3` 5-way LA ablations) |

Every DLP instance enforces `Aut(C_6) = {+-1}` (excluding `x^{13} + a` and `x^{13} + a x`), Cartier-Manin `p`-rank `6`, `#J != p^6`, `r != p`, MOV `k > 12`, `j(h) != 0, 1728` on `Phi_6` covers, `|FB| / sqrt(r) in [0.000083, 0.088742] < 0.50`, and `descent_group_ops == 0` on all Round-4 solvers. [pcc:unverified]

---

## 2. Suite 1A & 1B (`R4-L1`): Division-Free Pellet-Stickelberger (`0 finv`) + Scaled 2/3-Prime Cyclic-Newton NTT Remainder Tree

### Suite 1A: `deg 3..6` Pellet-Stickelberger (`0 finv`) + Addition-Chain Frobenius (`512` candidates/cell, `6,144` polynomials)

| `p` | `deg` | Splits | Pellet Rejected (`/ 512`) | `R4-Pellet+AddChain` FPM | Naive Frobenius FPM | Speedup | Exact Parity |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| `251` | `3` | `102` | `249` (`48.6%`) | `60,986` | `78,085` | `1.2804x` | `true` |
| `251` | `4` | `24` | `254` (`49.6%`) | `68,043` | `94,767` | `1.3928x` | `true` |
| `251` | `5` | `5` | `240` (`46.9%`) | `90,205` | `123,077` | `1.3644x` | `true` |
| `251` | `6` | `1` | `257` (`50.2%`) | `115,001` | `163,642` | `1.4230x` | `true` |
| `997` | `3` | `73` | `273` (`53.3%`) | `65,161` | `93,473` | `1.4345x` | `true` |
| `997` | `4` | `22` | `274` (`53.5%`) | `81,329` | `122,179` | `1.5023x` | `true` |
| `997` | `5` | `4` | `246` (`48.0%`) | `110,155` | `163,406` | `1.4834x` | `true` |
| `997` | `6` | `0` | `252` (`49.2%`) | `145,560` | `220,193` | `1.5127x` | `true` |
| `4099` | `3` | `77` | `259` (`50.6%`) | `62,720` | `100,643` | `1.6046x` | `true` |
| `4099` | `4` | `26` | `250` (`48.8%`) | `92,760` | `148,796` | `1.6041x` | `true` |
| `4099` | `5` | `6` | `261` (`51.0%`) | `118,812` | `203,960` | `1.7167x` | `true` |
| `4099` | `6` | `1` | `254` (`49.6%`) | `166,419` | `277,340` | `1.6665x` | `true` |

Division-free pseudo-remainder subresultant discriminant parity + zero-`fmul` `jacobi_u64` eliminates `46.9%..53.5%` of non-splitting `deg 3..6` polynomials with `0 finv` and `100%` (`12/12` cells) classification parity, yielding `1.2804x..1.7167x` total speedup. [pcc:unverified]

### Suite 1B: Scaled 5-Way NTT Remainder Tree Crossover (`1,024` `deg 6` candidates/cell, `9,216` classifications, `1 mul = 1 fmul` including cold twiddles)

| `p` | `\|FB\|` | Batch `M` | `R4-L1-NTT` FPM (`/cand`) | `Frozen-R3-NTT` FPM | `Karatsuba` FPM | `R4/R3-NTT` | `R4/Karatsuba` | `R4-Pellet+AC` vs `R3-Frob` (`Quad-2LP`) | Rels (`Parity`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2053` | `1024` | `256` | `7,675,516` (`7495.62`) | `14,415,398` | `10,848,647` | `1.8781x` | `1.4134x` | `636,816` vs `817,088` (`1.2831x`) | `12` (`true`) |
| `2053` | `1024` | `512` | `7,987,094` (`7799.90`) | `14,811,836` | `11,693,911` | `1.8545x` | `1.4641x` | `636,816` vs `817,088` (`1.2831x`) | `12` (`true`) |
| `2053` | `1024` | `1024` | `8,339,624` (`8144.16`) | `15,229,443` | `12,958,283` | `1.8262x` | `1.5538x` | `636,816` vs `817,088` (`1.2831x`) | `12` (`true`) |
| `4099` | `2048` | `256` | `10,044,314` (`9808.90`) | `19,374,202` | `16,712,616` | `1.9289x` | `1.6639x` | `674,358` vs `864,098` (`1.2814x`) | `25` (`true`) |
| `4099` | `2048` | `512` | `10,339,238` (`10096.91`) | `19,770,640` | `17,558,312` | `1.9122x` | `1.6982x` | `674,358` vs `864,098` (`1.2814x`) | `25` (`true`) |
| `4099` | `2048` | `1024` | `10,691,768` (`10441.18`) | `20,188,247` | `18,823,621` | `1.8882x` | `1.7606x` | `674,358` vs `864,098` (`1.2814x`) | `25` (`true`) |
| `8209` | `4056` | `256` | `13,176,548` (`12867.72`) | `26,009,794` | `30,046,894` | `1.9739x` | `2.2803x` | `760,394` vs `946,946` (`1.2453x`) | `20` (`true`) |
| `8209` | `4056` | `512` | `12,414,274` (`12123.31`) | `24,345,568` | `26,528,737` | `1.9611x` | `2.1370x` | `760,394` vs `946,946` (`1.2453x`) | `20` (`true`) |
| `8209` | `4056` | `1024` | `12,766,804` (`12467.58`) | `24,763,175` | `27,794,384` | `1.9397x` | `2.1771x` | `760,394` vs `946,946` (`1.2453x`) | `20` (`true`) |

Precomputed twiddle plans (`NttPlanR4`), 2-prime/3-prime Garner CRT (`3`-prime activating automatically at `p = 8209, |FB| = 4056`), and cyclic Bernstein-Harvey Newton-reciprocal division beat both `Frozen-R3-NTT` (`1.8262x..1.9739x`) and `Karatsuba-RemTree` (`1.4134x..2.2803x`) across **9/9** scaled cells (`9,216/9,216` exact 5-way parity); for fixed small degree `g = 6`, per-divisor `R4-L1a` Pellet + addition-chain Frobenius (`621.89..742.57 FPM/cand`) remains faster than `O(|FB| log^2 |FB|)` remainder trees, which we report transparently alongside its `1.2453x..1.2831x` gain over `Frozen-R3-Frobenius`. [pcc:unverified]

---

## 3. Suite 2 (`R4-L3` & `R4-L4a`): 2D Bi-Gray Split-Even Sieve + Barycentric Vieta `0LP/1LP/2LP` & 5-Way Matrix LA Ablation

### End-to-End Hyperelliptic Ladder (`3` seeds/rung + paired independent-seed A/A, `36` verified solves)

| `p` | Exact Kedlaya `#J(C_6)(F_p)` | Prime `r` | `\|FB\|` (`\|FB\|/sqrt(r)`) | `Frozen-R2-OddGray` Median FPM | `Frozen-R3-FusedGray` Median FPM | `R4-L3-BiGray` Median FPM (A/A) | `R4` vs `R2-Gray` | `R4` vs `R3-L2` | Mean `fmul/FB` (`Desc gops`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `73` | `161,421,122,906` | `183,361` | `38` (`0.088742`) | `7,590,803` | `2,818,143` | `1,651,672` (`1,693,149`) | `4.5958x` | `1.7062x` | `0.0684` (`0`) |
| `131` | `5,907,904,112,368` | `1,990,523` | `75` (`0.053159`) | `4,148,284` | `4,166,996` | `1,450,931` (`1,365,183`) | `2.8590x` | `2.8719x` | `0.0605` (`0`) |
| `251` | `267,581,321,248,894` | `1,183,988,147,119` | `133` (`0.000122`) | `8,088,486` | `11,529,806` | `3,624,529` (`3,541,813`) | `2.2316x` | `3.1810x` | `0.0382` (`0`) |

Combining Axis-1 Gray-code flips (`0 fmul/flip` on `cur_dense`, `cur_weier`, and top-3 scalar coefficients `(r_6, r_5, r_4)`), Axis-2 `+U_7` shifts (`0 fmul/shift`, harvesting both `deg <= 6` Padé norms and `deg = 7` shift norms), and `O(1)` division-free barycentric Vieta `0LP/1LP/2LP` cofactor extraction (`0` polynomial divisions, `0 finv`, cold `sqrt_tbl`) cuts amortized sieve multiplications down to `0.0382..0.0684 fmul/FB` (`6.2x` below Round 3's `0.2357..0.2703 fmul/FB`) and beats both `Frozen-R2-OddGrayCodeSieve-IC` (`2.2316x..4.5958x`) and `Frozen-R3-FusedGrayPade6` (`1.7062x..3.1810x`) on **3/3** rungs. [pcc:unverified]

### 5-Way Apples-to-Apples Linear Algebra Ablation (Identical Real `D_cap = 3` `Jac(C_6)` Matrices, `100%` Nullvector Proportionality)

| `p` (`Cols`, `Rows`, `nnz`) | `Scalar b=1` (`Passes / FPM / Mods`) | `Frozen-R3 b=4` (`Passes / FPM / Mods`) | `R4 Delayed b=4` (`Passes / FPM / Mods`) | `R4 Delayed b=8` (`Passes / FPM / Mods`) | `b=8` vs `b=1` Pass Red. | `Del b=8` vs `R3 b=4` FPM | `SGE+BW` vs `R3 b=4` FPM |
|---|---|---|---|---|---:|---:|---:|
| `73` (`38, 100, 1311`) | `117 / 328,142 / 327,382` | `41 / 436,751 / 435,471` | `41 / 76,790 / 73,958` | `26 / 189,414 / 158,522` | `4.5000x` | `2.3058x` | `5.6876x` |
| `131` (`75, 174, 2352`) | `228 / 1,144,908 / 1,143,408` | `68 / 1,255,357 / 1,253,357` | `68 / 227,533 / 216,589` | `41 / 527,351 / 434,523` | `5.5610x` | `2.3805x` | `2.3805x` |
| `251` (`133, 290, 3985`) | `402 / 3,416,937 / 3,414,277` | `113 / 3,454,102 / 3,450,902` | `113 / 637,414 / 600,989` | `62 / 1,322,842 / 1,077,079` | `6.4839x` | `2.6111x` | `2.6111x` |

CSR row-wise `U256Acc` delayed modular reduction + small-coefficient `+-1, +-2` dispatch cuts modular reductions `5.74x..5.89x` at `b = 4` (`3,450,902 -> 600,989` at `p = 251`, `5.4189x..5.6876x` lower LA FPM than `Frozen-R3 b=4`) and `2.75x..3.20x` at `b = 8` (`3,450,902 -> 1,077,079`, `2.3058x..2.6111x` lower LA FPM than `Frozen-R3 b=4`), while `16 x 16` Beckermann-Labahn Matrix BM (`b = 8`) reduces `SpMV` passes `4.5000x..6.4839x` vs `Scalar b=1` (`402 -> 62` at `p = 251`) and resolves Round 3's sequential `b = 4` overhead (`0.7339x..0.9120x` in R3 -> `2.3058x..5.6876x` net speedup in R4). [pcc:unverified]

---

## 4. Suite 3 (`R4-L2`): 4-Node Conic Pencil (`deg 6 -> 3`) + Markowitz SGE + Delayed `b = 8` BW + Zero-Walk `S_Phi` Descent on `Phi_6`

### Above-Threshold & Sub-Threshold `Phi_6` Ladder (`2` seeds/rung x `3` arms = `24` solves + `1` 4-Node Showcase = `25` verified solves)

| `p` (`a, b`) | Exact Kedlaya `#J(C_6)(F_p)` (`r`) | `\|D'_6\|` (`Rat Nodes`) | `R4-L2-Phi6` Median FPM | `Frozen-R3-Phi6` Median FPM | `Frozen-R2-OddGray` Median FPM | `R4` vs `R3-Phi6` | `R4` vs `OddGray` | Seed-1 Stage Breakdown (`Rel / LA / Desc`, `SGE`, `SpMV`, `Desc gops`) |
|---|---|---|---|---:|---:|---:|---:|---|
| `251` (`90, 116`) | `297,973,755,022,448` (`182,119,517`) | `289` (`1`) | `10,756,930` | `32,887,395` | `6,981,407` | `3.0573x` | `0.6490x` | `4,510,597 / 3,775,132 / 2,170,444`, `291->246`, `104p`, `0` |
| `509` (`437, 23`) | `19,794,815,160,163,168` (`861,712,361`) | `571` (`1`) | `14,622,858` | `28,146,662` | `17,971,659` | `1.9248x` | **`1.2290x`** | `2,155,586 / 10,732,644 / 100,006`, `566->431`, `173p`, `0` |
| `733` (`279, 612`) | `173,656,317,909,269,050` (`83,376,443`) | `807` (`1`) | `20,604,202` | `46,992,207` | `32,139,364` | `2.2807x` | **`1.5598x`** | `268,875 / 19,553,092 / 284,697`, `795->589`, `233p`, `0` |
| `997` (`642, 233`) | `1,002,719,713,829,403,040` (`37,526,935,397,807`) | `1013` (`1`) | `32,312,827` | `76,298,110` | `51,312,753` | `2.3612x` | **`1.5880x`** | `394,283 / 30,526,959 / 213,080`, `999->742`, `290p`, `0` |
| `251` Showcase (`246, 13`) | `276,825,203,625,988` (`61,957,297,141`) | `273` (`4`) | `8,768,376` | — | — | — | — | `1,310,710 / 2,918,081 / 4,044,579`, `276->212`, `92p`, `0` (`4n=10, 3n=291, 1n=39`) |

Key findings on `Phi_6`:
1. **Universal Riemann-Hurwitz 4-Node Conic Pencil (`deg 6 -> deg 3`)**: Extracting `N_x(x) = gcd(D_y, D_y')` (`deg 4`) and `Y_node(x) mod N_x(x)` yields an exact `F_p`-rational 4-node conic pencil `C_0 + t C_1 = 0` and reduced univariate resultant `R(x; t) = Res_y(C_t, F) / N_x^2` even when 3 of the 4 nodes are Galois-conjugate over `F_{p^3}`, producing `11..42` weight-4 relations (`conic_4node_deg3_rels`) while Pellet `deg 3` rejects `30/64..33/64` (`46.9%..51.6%`) of pointed cubics with `0 finv`; when all `4` nodes are rational (`p = 251`, `a = 246, b = 13`), `R4-L2` harvests `10` 4-node `deg 3` conics + `291` 3-node conics + `39` 1-node `deg 4` lines (`0` pointed `deg 5` lines needed!) and shrinks SGE `276 -> 212` (`8,768,376` total FPM). [pcc:unverified]
2. **First End-to-End Plane-Sextic Crossover Over Hyperelliptic Sieving**: Cavallar column-degree Markowitz SGE shrinks `Phi_6` matrices by `23.9%..25.9%` (`566 -> 431` at `p = 509`, `795 -> 589` at `p = 733`, `999 -> 742` at `p = 997`), delayed `b = 8` BW cuts `SpMV` passes `2.44x..2.55x` vs Round 3 (`733 -> 290` at `p = 997`), and zero-walk `S_Phi` descent (`C_offset = [Phi_6(inf) - 2 P_0]` subtraction, `0` group ops) cuts descent FPM **`98.0x` at `p = 997`** (`20,882,887 -> 213,080` FPM, and `94.7x` at `p = 509`: `9,475,358 -> 100,006` FPM). Combined, `R4-L2` beats `Frozen-R3-Phi6` `1.9248x..3.0573x` across all 4 rungs and **overtakes hyperelliptic `Frozen-R2-OddGrayCodeSieve-IC` end-to-end across `p = 509, 733, 997` (`1.2290x`, `1.5598x`, `1.5880x`)**, empirically realizing Theorem 5's `O(p^{3/2})` vs `O(p^{5/3})` plane-sextic advantage (`Delta alpha = -1/6`) at `g = 6` (with the honest small-`p = 251` sub-crossover `0.6490x` reported transparently). [pcc:unverified]

---

## 5. Suite 4 (`R4-L4b`): Order-Free (`r = None`) Unimodular-SGE Multi-Target (`K in {1, 4, 16, 32}`) Zero-Walk Descent (`159 / 159` Verified)

| `p` | Certified `r = ord(D_1)` | `\|FB\|` (`SGE`) | CRT Primes | `K = 1` Total FPM (`/target`) | `K = 4` Total FPM (`/target`) | `K = 16` Total FPM (`/target`) | `K = 32` Total FPM (`/target`) | `K = 32` Amortization (`Desc gops`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `29` | `9,509,029` | `17` (`17->17`) | `2` | `65,000,024` (`65,000,024.00`) | `66,544,539` (`16,636,134.75`) | `70,170,734` (`4,385,670.88`) | `78,689,666` (`2,459,052.06`) | `26.4329x` (`0`) |
| `31` | `57,727` | `20` (`20->20`) | `2` | `27,186,097` (`27,186,097.00`) | `27,257,320` (`6,814,330.00`) | `28,072,245` (`1,754,515.31`) | `29,132,568` (`910,392.75`) | `29.8619x` (`0`) |
| `37` | `374,713` | `23` (`23->23`) | `2` | `21,543,232` (`21,543,232.00`) | `21,766,533` (`5,441,633.25`) | `22,430,061` (`1,401,878.81`) | `23,311,773` (`728,492.91`) | `29.5723x` (`0`) |

Without Kedlaya or any prior group-order hint (`r = None`), 2-torsion-exact zero-walk CRT 6-tuple Half-GCD Padé relation harvesting + Unimodular-SGE multi-prime CRT (`2` 61-bit primes/curve) recovers exact `ord(D_1)` on **12/12** runs and **159/159** targets with `0` descent group operations, reaching **`26.4329x..29.8619x`** per-target amortization at `K = 32` (`728,492.91 FPM/target` at `p = 37`). [pcc:unverified]

---

## 6. Suite 5: Scientific Controls & Integrity Gates

- **Independent-Seed Paired A/A Control (`9` pairs across `p in {73, 131, 251}`)**: Median ratio `0.9863` (`min = 0.8341`, `max = 1.0873`). [pcc:unverified]
- **Classification Parity**: `pellet_parity_all_ok = true` (`12/12` cells, `6,144` polynomials) and `ntt_classification_parity_all_ok = true` (`9/9` cells, `9,216` polynomials). [pcc:unverified]
- **Negative & Special-Curve Rejections**: `7 / 7` mutated off-curve and out-of-subgroup targets rejected (`None`) across `R4-L3`, `R3-L2`, `R2-OddGray`, and `R4-L4-OrderFree`; `4 / 4` special curves (`j = 0`, `j = 1728`, `y^2 = x^{13} + 5`, `y^2 = x^{13} + 5 x`) rejected programmatically. [pcc:unverified]
- **Deterministic Replay**: `2 / 2` in-campaign disjoint bitwise solver replays (`4` control solves) + `0`-byte `cmp -s` full-campaign `--out` JSON replay (`40,771` bytes). [pcc:unverified]
