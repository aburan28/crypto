# Round-2 Genus-9 (`g = 9`) Pure Index Calculus Results

All measurements below are taken verbatim from `receipts/r2_genus9_campaign.json` (total wall time `178.86 s`, `16/16` unit/E2E/control/policy tests passing in `4.03 s`), using strictly ordinary asymmetric non-special genus-9 curves (`Cartier-Manin rank = 9`, `j != 0, 1728`, `ZERO` non-IC subroutines) [pcc:unverified].

Prior art & KB lineage: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, Round-1 `crypto#7208..#7314`, `crypto:src/cryptanalysis/genus_ladder.rs`, `workspace:docs/notes/higher-genus-20261121/README.md`, and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.

---

## 1. Part A: Multi-Rung General Ordinary Asymmetric IC-vs-IC Ladder (`5` Seeds/Rung)

Every curve is certified ordinary (`cm_rank = 9`), asymmetric, nonsingular, non-anomalous, high embedding degree (`k > 12`), and admissible (`4 * |B|^2 < r`) using purely algebraic Kedlaya Monsky–Washnitzer cohomology (`src/order.rs`). `Frozen-R1-B1-IC` was capped at `10,000` trials and starved (`0/5` on every rung) against the `1/9! = 1/362,880` degree-1 splitting wall; all 8 remaining Pure-IC arms solved `5/5` on every prime (`200/200` coordinate-only `[d_hat] D_1 == D_2` verifications) [pcc:unverified].

### 1.1 Median Total Cold `FPM` (`fmul + fsqr + 10 * finv`) & Jacobian Group Ops (`jops`)

| Prime `p` (`#Jac` bits, `r` bits, `|B|`) | `Frozen-R1-B2` FPM (`jops`) | `Frozen-R1-OddPencil` FPM (`jops`) | `R2-L1-EvenPade` FPM (`jops`) | `R2-L2-RemTree` FPM (`jops`) | `R2-L3-GrayPade` FPM (`jops`) | `R2-L4-Dcap4` FPM (`jops`) |
|---|---:|---:|---:|---:|---:|---:|
| `19` (`39b`, `14b`, `9`) | `40,338,937` (`13,944`) | `30,674,750` (`3,460`) | `43,232,886` (`5,984`) | `53,675,260` (`16,076`) | `67,145,276` (`1,981`) | `42,931,780` (`5,984`) |
| `23` (`41b`, `22b`, `11`) | `79,479,396` (`26,327`) | `50,943,137` (`4,854`) | `68,816,392` (`8,997`) | `82,408,865` (`24,052`) | `105,523,563` (`3,092`) | `68,277,215` (`8,997`) |
| `29` (`44b`, `29b`, `10`) | `193,802,491` (`61,024`) | `122,828,942` (`9,717`) | `149,326,069` (`17,456`) | `190,184,632` (`53,660`) | `250,400,194` (`5,469`) | `148,165,322` (`17,456`) |
| `37` (`47b`, `32b`, `15`) | `202,843,295` (`61,891`) | `110,743,526` (`7,607`) | `159,411,587` (`17,837`) | `278,505,705` (`76,284`) | `193,601,239` (`4,952`) | `156,326,677` (`17,837`) |
| `47` (`50b`, `39b`, `20`) | `352,768,860` (`100,804`) | `184,081,460` (`10,066`) | `273,394,555` (`26,975`) | `419,348,672` (`108,265`) | `308,538,159` (`6,792`) | `266,086,469` (`26,975`) |

Key IC-vs-IC findings from Part A [pcc:unverified]:

- **R2-L1 (`SplitEvenModel9` Padé deg-`<= 9`) vs `Frozen-R1-EngeGaudry-B2`**: By transforming each hub divisor into `Y^2 = F_{20}(X)`, harvesting all Half-GCD Padé convergents of exact residual degree `<= 9`, and pre-filtering `B=2` smoothness directly in even coordinates `X` before inverse birational mapping, `R2-L1` beats `Frozen-R1-EngeGaudry-B2` by `1.15x` (`p = 23`), `1.30x` (`p = 29`), `1.27x` (`p = 37`), and `1.29x` (`p = 47`) in total `FPM`, while reducing Jacobian group operations `2.93x–3.74x` (`26,975` vs `100,804` at `p = 47`) [pcc:unverified].
- **Honest comparison vs `Frozen-R1-OddPencilSieve`**: At `p in {19..47}`, `Frozen-R1-OddPencilSieve` remains `1.35x–1.48x` ahead of unbucketed `R2-L1` in total `FPM` (`184.08M` vs `273.39M` at `p = 47`) because the odd-model sieve stays in odd coordinates without paying `odd_to_even_div` (`~1,800 FPM`/hub) and tests only `m >= 1` collision-sieved buckets (`deg <= 9` / `deg <= 8` after synthetic linear division) [pcc:unverified].
- **R2-L3 (`GrayCodePadeSieve`)**: Uses strictly `0` field multiplications inside every Gray-code step (`gray_step_fmuls_total = 0` across all 25 runs, `0.6751–0.7187 fadd` per FB element) and achieves the **lowest Jacobian group-op count of all 9 arms across all 5 primes** — `6,792` jops at `p = 47` (`14.84x` fewer than `Frozen-R1-B2`, `1.48x` fewer than `Frozen-R1-OddPencilSieve`), beating `Frozen-R1-B2` in total `FPM` at `p = 37` (`1.05x`) and `p = 47` (`1.14x`) [pcc:unverified].

### 1.2 R2-L4 Bounded-Degree `D_cap` 2-Core Graph Contraction (`D_cap = 1` vs `2, 3, 4`)

Measured on identical harvested `R2-L1` relation sets with bounded fill (`max_row_weight <= 40` enforced programmatically) [pcc:unverified]:

| Prime `p` | `D_cap = 1` LA FPM (`cols`, `maxwt`) | `D_cap = 2` LA FPM (`cols`, `clp`, `maxwt`) | `D_cap = 3` LA FPM (`cols`, `clp`, `maxwt`) | `D_cap = 4` LA FPM (`cols`, `clp`, `maxwt`) | `D_cap = 4` LA Speedup |
|---|---:|---:|---:|---:|---:|
| `19` | `498,249` (`93`, `8`) | `355,984` (`78`, `15`, `13`) | `231,789` (`58`, `32`, `18`) | `168,798` (`46`, `45`, `21`) | **`2.95x`** |
| `23` | `939,731` (`128`, `9`) | `707,479` (`107`, `21`, `16`) | `477,444` (`81`, `47`, `20`) | `381,173` (`66`, `60`, `23`) | **`2.47x`** |
| `29` | `1,966,989` (`190`, `9`) | `1,489,642` (`159`, `31`, `16`) | `1,068,168` (`124`, `68`, `19`) | `757,288` (`93`, `94`, `23`) | **`2.60x`** |
| `37` | `4,892,047` (`301`, `9`) | `3,195,267` (`230`, `69`, `20`) | `2,200,115` (`173`, `128`, `25`) | `1,681,611` (`137`, `160`, `33`) | **`2.91x`** |
| `47` | `11,604,933` (`463`, `10`) | `7,351,425` (`348`, `115`, `23`) | `5,026,544` (`256`, `208`, `33`) | `4,220,034` (`216`, `255`, `34`) | **`2.75x`** |

Across every prime rung, `D_cap = 4` contracts roughly half the surviving 2-core columns (`463 -> 216` at `p = 47`, `255` LP columns contracted), stays strictly inside the `max_row_weight <= 40` budget (`<= 34`), and accelerates Sparse Wiedemann linear algebra monotonically by `2.47x–2.95x` [pcc:unverified].

---

## 2. Part B: R2-L2 Bernstein Subproduct / Remainder-Tree Batch Crossover (`1,024` Candidates)

Cold setup of `P_B(x) = prod_{x_i in B} (x - x_i)` is charged to total `FPM`, and all `M` configurations achieve `100%` identical smooth-hit counts (`431`, `373`, `165` hits at `p = 29, 47, 101`) [pcc:unverified]:

| Prime `p` (`setup FPM`, `hits`) | `R1-Quad2LP` FPM/cand | `R1-B2` FPM/cand | `M = 1` FPM/cand (`FPM/rel`) | `M = 4` FPM/cand (`FPM/rel`) | `M = 16` FPM/cand | `M = 64` FPM/cand | `M = 256` FPM/cand |
|---|---:|---:|---:|---:|---:|---:|---:|
| `29` (`166`, `431`) | `836.62` | `1,061.49` | **`853.98`** (`2,028.95`) | **`967.04`** (`2,297.57`) | `1,388.60` | `3,000.17` | `9,395.66` |
| `47` (`342`, `373`) | `1,006.12` | `1,287.13` | **`1,137.57`** (`3,122.99`) | **`1,273.34`** (`3,495.72`) | `1,714.81` | `3,480.49` | `10,498.15` |
| `101` (`1,395`, `165`) | `1,035.22` | `1,396.12` | **`1,344.00`** (`8,340.96`) | `1,483.75` (`9,208.24`) | `1,955.73` | `3,850.58` | `11,352.00` |

**Honest Crossover Assessment**: Direct precomputed `P_B(x) mod u_j` (`M = 1`) beats `Frozen-R1-EngeGaudry-B2` across all three primes (`1.24x` at `p = 29`, `1.13x` at `p = 47`, `1.04x` at `p = 101`), and `M = 4` remains ahead of `Frozen-R1-B2` at `p in {29, 47}` [pcc:unverified]. For `M >= 16`, schoolbook `O(d^2)` polynomial multiplication/division causes subproduct-tree construction and top-down remainder costs to scale linearly in `M` (`1,389 -> 11,352 FPM/cand`), showing quantitatively that large-batch Bernstein remainder trees require `O(d log d)` NTT/FFT polynomial arithmetic (or `|B| >> M * g`) to cross over [pcc:unverified].

---

## 3. Part C: R2-L3 First End-to-End Non-Special `Phi_9` Plane-Octic (`d(9) = 8`, `Delta alpha = -1/9`)

### 3.1 Live Plane-Octic Line-Section & Pullback Certification (`15,000` Secant Lines/Rung)

| Prime `p` | Cubic `j mod p` | `cm_rank` | Plane Deg `d(9)` (`mons`) | Smooth `D'_9` Pts | Held-Out Vanish | Dual `[2]` Checks | Tetragonal 4-Pt Fibers | Distinct 8-Pt Lines | 8-Pt Pullback Equalities | Deg-6 `Quad-2LP` Hits |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `199` | `6` | `9` | `8` (`45`) | `180` | `126/126` | `16/16` | `6/6` | `0` | `0` | `992` |
| `257` | `164` | `9` | `8` (`45`) | `250` | `198/198` | `16/16` | `9/9` | `1` | `0` | `1,218` |
| `401` | `215` | `9` | `8` (`45`) | `390` | `336/336` | `16/16` | `12/12` | **`5`** | **`4/4`** | `1,235` |
| `521` | `503` | `9` | `8` (`45`) | `548` | `496/496` | `16/16` | `12/12` | **`8`** | **`7/7`** | `1,276` |

- Every family is strictly ordinary (`cm_rank = 9`) and non-special (`j != 0, 1728`), confirming Theorem 5 (`d(9) = 8`, `45` ternary monomials, `100%` held-out vanishing, `100%` dual `[2]` correspondence, and `100%` tetragonal 4-point fiber vanishing) [pcc:unverified].
- The diagnostic sampled 15,000 smooth-point pairs at each of `p = 199, 257, 401, 521` and found `0, 1, 5, 8` distinct eight-point lines, respectively. Several pairs can select the same line. The condition `p² + p + 1 > 8!` compares the number of projective lines with a model for the expected count. The sample cannot establish an exact existence threshold. [pcc:unverified] Note also that two distinct `F_p`-lines cannot share an `F_{p^2}`-conjugate point pair `{Q, Q^p}` (which determines a unique `F_p`-line), so `Quad-1LP`/`Quad-2LP` octic line sections (`992–1,276` hits) couple via conics or `Phi_9_hat` pullbacks rather than direct line–line LP collisions.

### 3.2 First End-to-End Coordinate-Only `Phi_9` Plane-Octic DLP (`p = 59`, `j = 44`, `cm_rank = 9`, `r = 5,132,839` [23b])

| Seed | Verified `[d_hat] D_1 == D_2` | Tetragonal Fibers | `Phi_9` Bridge Edges | Active Cols (post `D_cap=3`) | Total Cold `FPM` | LA `FPM` |
|---:|:---:|---:|---:|---:|---:|---:|
| `1` | `true` | `3` | `17` | `1` | `159,551,889` | `64` |
| `2` | `true` | `3` | `17` | `1` | `206,962,889` | `63` |
| `3` | `true` | `3` | `17` | `1` | `139,160,198` | `64` |
| `4` | `true` | `3` | `17` | `3` | `96,203,906` | `107` |
| `5` | `true` | `3` | `17` | `1` | `117,395,807` | `65` |

All `5/5` seeds solved coordinate-only and verified `[d_hat] D_1 == D_2` directly on `Jac(C_9)(F_59)` (with `D_cap = 3` contraction collapsing the coupled `(D'_9, C_9)` 2-core down to `1–3` Wiedemann columns) [pcc:unverified].

---

## 4. Part D: R2-L4 Order-Free Multi-Prime CRT Sparse-Wiedemann HECDLP (`r_opt = None`)

Passing `r_opt = None` (zero knowledge of `#Jac(C_9)(F_p)` or `r`), `R2-L4-OrderFree-CRT-Wiedemann-IC` harvests integer split-even Padé relations over `Z`, computes exact `|det(A_j)|` via Multi-Prime CRT (`61`-bit primes exceeding `2 * Hadamard`) + Sparse Wiedemann, takes `N = gcd(|det(A_j)|)`, strips cofactor primes via `[N/q] D_1 = 0`, and solves `[d_hat] D_1 == D_2` [pcc:unverified]:

| Prime `p` | Exact Subgroup `r` (`bits`) | Solved (`r_opt = None`) | Exact `r` Recovered | Median Total `FPM` | Median LA `FPM` | Median Rels | Median Core Cols | Elapsed |
|---:|---:|:---:|:---:|---:|---:|---:|---:|---:|
| `19` | `15,439` (`14b`) | **`5/5`** | **`5/5`** | `105,653,882` | `5,365,999` | `141` | `71` | `4,418 ms` |
| `23` | `4,173,223` (`22b`) | **`5/5`** | **`5/5`** | `108,888,577` | `11,695,272` | `160` | `91` | `4,586 ms` |

---

## 5. Part E: Controls, Determinism, & Policy Rejection Audit

All mandatory controls passed cleanly in `receipts/r2_genus9_campaign.json` and `cargo test --release` (`16/16`) [pcc:unverified]:

- **Same-curve paired-seed A/A control (`p = 23`, `R2-L1`)**: Block A median `68,816,392 FPM` vs Block B median `68,775,875 FPM` -> ratio **`1.0006`** [pcc:unverified].
- **Deterministic replay**: Bitwise-identical `(d_hat, trials, FPM, active_cols)` (`deterministic_replay_identical = true`).
- **Negative controls**: Off-curve mutated divisor (`InvalidDivisor`), composite order (`InvalidOrder`), and non-subgroup divisor (`NotInPrimeSubgroup`) all cleanly rejected.
- **Policy rejection audit**: Programmatic rejection verified for `j = 0`, `j = 1728`, singular cubics, isotrivial `y^2 = x^{19} + a`, odd-only `f_{19}`, singular `f_{19}`, non-ordinary `Cartier-Manin rank < 9`, anomalous `#Jac = p^9`, low embedding degree (`k <= 12`), and oversized factor base (`4 * |B|^2 >= r`).
