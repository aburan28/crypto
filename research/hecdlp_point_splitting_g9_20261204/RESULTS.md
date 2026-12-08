# Results: Genus-9 (`g = 9`) Divisor Splitting and Hyperelliptic Curve Index Calculus

All metrics below are taken directly from the committed pure-Rust campaign receipt `receipts/genus9_campaign.json` (`108` coordinate-only `[d_hat] d1 == d2` recoveries, `86.175s` wall time, `FPM = fmul + fsqr + 10 * finv`, `16/16` unit/E2E/control tests passing) [pcc:unverified].

Prior-art receipts: KB `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`; lab notes `crypto:src/cryptanalysis/genus_ladder.rs`, `workspace:docs/notes/higher-genus-20261121/README.md`, `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.

---

## 1. Lead G9-L1: Degree-9 `S_9` Point-Splitting Hierarchy (`p = 191`, `N = 5,000` trials)

Over `5,000` random squarefree monic degree-9 polynomials in `F_{191}[x]`, Pellet-Stickelberger `chi(disc(u)) == +1` passes `2,557 / 5,000` (`51.14%`) candidates while `0` complete degree-1 `(1^9)` splits occur (`~100%` false-positive rate at `g = 9`), confirming the `1 / 9! = 1 / 362,880` (`0.000276%`) splitting wall [pcc:unverified]. By contrast, the Frobenius composition chain `h_1 = x^p mod u`, `g_1 = gcd(h_1 - x, u)`, `h_2 = h_1(h_1) mod (u/g_1)` captures the quadratic large-prime hierarchy cleanly [pcc:unverified]:

| Splitting Tier | `S_9` Theory Count (`/ 362,880`) | Theory Yield | Gain vs `B=1` | Empirical Hits (`/ 5,000`) | Empirical Rate | Charged `FPM / trial` |
|:--|--:|--:|--:|--:|--:|--:|
| `B=1` `(1^9)` (Pellet + `x^p` + CZ) | `1` | `0.000276%` | `1x` | `0` (`2,557` Pellet surv.) | `0.00%` | `711` |
| `Quad-1LP` `(1^9) + (1^7, 2)` | `37` | `0.01020%` | `37x` | `0` | `0.00%` | — |
| `Quad-2LP` `(1^9) + (1^7,2) + (1^5,2,2)` | `415` | `0.11436%` | `415x` | `4` | `0.08%` | `1,120` |
| `Enge-Gaudry B=2` (all deg `<= 2`, `I_9`) | `2,620` | `0.72200%` | `2,620x` | `31` | `0.62%` | `1,496` |
| `Enge-Gaudry B=3` (all deg `<= 3`) | `31,068` | `8.56151%` | `31,068x` | `400` | `8.00%` | — |

---

## 2. General Monic `y^2 = f_{19}(x)` Multi-Rung Ladder (`p in {19, 23, 29, 37, 47}`, `5` seeds/rung)

Every curve order `#Jac(C_9)(F_p)` (`39..50` bits) is computed exactly via the `p`-adic Monsky-Washnitzer (Kedlaya) Weil `L`-polynomial `L_C(T)` and checked against `#C_9(F_p)`, the functional equation, and `[#Jac] D == 0` [pcc:unverified]. Across all `25` target instances (`r = 30..38` bits):

- `Baseline-IC-B1` starves completely (`0 / 25` recoveries, `0` relations in `2,000` Cantor steps per seed) [pcc:unverified].
- `Lead-G9-L1-Quad2LP` recovers `5 / 5` at `p = 19` (`56,227,436` median FPM, `61` active cols) and `1 / 5` at `p = 23` within `60,000` trials [pcc:unverified].
- `Lead-G9-L1-EngeGaudry-B2` recovers `25 / 25` (`5 / 5` on every prime `p = 19..47`) [pcc:unverified].
- `Lead-G9-L2-PencilSieve` (Function-Pencil Sieve + 10-Tuple Single-Step Reduction + Collision-Pencil Target Splitter) recovers `25 / 25` (`5 / 5` on every prime), achieving `1.27x` to `2.07x` lower median total FPM than `EngeGaudry-B2` while reducing Jacobian group operations by up to `27.3x` at `p = 47` (`93,249 -> 3,421` Jacobian ops) and outperforming calibrated `Baseline-Rho` by `2.42x` to `42.52x` [pcc:unverified].

| Prime `p` | `#Jac` bits | Prime `r` (`r` bits) | `Baseline-IC-B1` | `G9-L1-B2` Median FPM (`jops`) | `G9-L2-PencilSieve` Median FPM (`jops`) | `L2` vs `L1-B2` | Calibrated `Rho` Proj. FPM | `L2` vs `Rho` |
|--:|--:|--:|:--|--:|--:|--:|--:|--:|
| `19` | `39` | `31,883,364,217` (`35`) | `0/5` (starved) | `34,156,687` (`12,267`) | **`26,517,375`** (`7,592`) | `1.29x` | `1.13e9` | `42.52x` |
| `23` | `41` | `12,117,973,229` (`34`) | `0/5` (starved) | `67,087,824` (`22,615`) | **`52,877,740`** (`9,789`) | `1.27x` | `6.81e8` | `12.87x` |
| `29` | `44` | `183,431,230,373` (`38`) | `0/5` (starved) | `134,802,649` (`42,561`) | **`95,910,115`** (`11,275`) | `1.41x` | `2.96e9` | `30.88x` |
| `37` | `48` | `766,332,949` (`30`) | `0/5` (starved) | `141,480,090` (`43,379`) | **`68,315,200`** (`8,591`) | `2.07x` | `1.65e8` | `2.42x` |
| `47` | `50` | `64,425,111,763` (`36`) | `0/5` (starved) | `326,538,627` (`93,249`) | **`258,003,986`** (`3,421`) | `1.27x` | `1.78e9` | `6.92x` |

---

## 3. Lead G9-L4: High-Bit `Zeta_{19}` Automorphism-Folded Ladder (`y^2 = x^{19} + 1`)

On cyclic `y^2 = x^{19} + 1` over `p == 1 mod 38`, exact cyclotomic `Z[zeta_{19}]` Jacobi sums certify `#Jac(C_9)(F_p)` at `p = 191` (`69` bits), `p = 229` (`71` bits), `p = 419` (`79` bits, `345,038,580,893,204,020,461,568`, largest prime `56` bits), and `p = 457` (`80` bits, `1,165,026,631,495,674,962,378,752`, largest prime `29` bits) [pcc:unverified].

Folding both degree-1 and irreducible-quadratic prime divisors by `19x` under `phi_zeta(x, y) = (zeta x, y)` (using the publicly discovered eigenvalue `lambda` satisfying `phi_zeta(d1) == [lambda] d1`) compresses `p = 191` to `363` active 2-core columns (`2,981` nonzeros) and `p = 229` to `573` active columns (`4,763` nonzeros) [pcc:unverified]. `Lead-G9-L4-Zeta19-Folded` recovers `5/5` seeds at both `p = 191` and `p = 229`, requiring only `2,120` and `1,724` Jacobian group operations respectively and achieving `363.1x` lower FPM than calibrated `38x`-automorphism-folded Pollard rho at `p = 191` (`r = 47` bits) [pcc:unverified]:

| Prime `p` | `#Jac` (`bits`) | Subgroup Prime `r` (`bits`) | `Baseline-IC-B1` | `G9-L4-Zeta19-Folded` Median FPM (`jops`, `cols`, `LA FPM`) | `Rho-Auto38` (`budget 1000`) | Calibrated `Rho-Auto38` Proj. FPM | `G9-L4` vs `Rho-Auto38` |
|--:|--:|--:|:--|:--|:--|--:|--:|
| `191` | `380,115,208,062,162,436,096` (`69`) | `76,317,076,043,011` (`47`) | `0/5` | **`5/5`**, `79,524,521` (`2,120`, `363`, `7,437,912`) | `0/5` | `2.89e10` | **`363.12x`** |
| `229` | `1,635,233,181,174,979,100,672` (`71`) | `1,242,949,943` (`31`) | `0/5` | **`5/5`**, `131,669,992` (`1,724`, `573`, `18,705,226`) | `0/5` | `7.87e7` | `0.60x` (crossover regime: `r` is only `31` bits vs `229^9` `71`-bit Jacobian) |

On the paired `2LP-Tree` vs `Implicit-2Core` linear-algebra audit (`90` rows, `12` dense FB cols, `40` LP cols mod a `70`-bit prime `r`), both methods recover identical `d_hat` (`d_hat_match = true`); `Implicit-2Core` preserves exact sparse row weight (`546` nnz across `53` cols, `753,604` LA FPM) without LP path materialization, whereas `2LP-Tree` eliminates LP columns down to `13` dense FB cols (`435` nnz, `115,556` LA FPM) at the cost of higher per-row fill (`435/51 = 8.53` vs `546/90 = 6.07` nnz/row) [pcc:unverified].

---

## 4. Lead G9-L3: Polynomial-Cubic `(2^9)`-Isogeny `Phi_9 : J(C_9) -> J(D'_9)` & Plane-Octic `d(9) = 8`

Across `p in {199, 257, 521}`, smooth polynomial-cubic genus-9 curves `C_9 : y^2 = T(h(x))/W(x)` (`deg W = 10`, `deg F_{20} = 20`, odd model `deg f_{19} = 19`) confirm all geometric and homomorphic predictions of Theorem 4 and Theorem 5 (`workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`) [pcc:unverified]:

| Prime `p` | `(deg W, deg F, deg f)` | Nullities `d = 1..7` | Nullity `d = 8` (`45` mons) | Held-Out Vanish (`Smooth`) | Dual `Phi_9_hat(Phi_9(P)) = [2]P` | Additive Homomorphism | Plane-Octic `deg 6` Line `Quad-2LP` Hits (`/ 2,400`) |
|--:|:--|:--|--:|--:|--:|--:|--:|
| `199` | `(10, 20, 19)` | `0, 0, 0, 0, 0, 0, 0` | **`1`** (`d(9) = 8`) | `130 / 130` (`130`) | `16 / 16` | `15 / 15` | `208` (`8.67%`) |
| `257` | `(10, 20, 19)` | `0, 0, 0, 0, 0, 0, 0` | **`1`** (`d(9) = 8`) | `180 / 180` (`178`) | `16 / 16` | `15 / 15` | `179` (`7.46%`) |
| `521` | `(10, 20, 19)` | `0, 0, 0, 0, 0, 0, 0` | **`1`** (`d(9) = 8`) | `440 / 440` (`438`) | `16 / 16` | `15 / 15` | `152` (`6.33%`) |

All `750 / 750` independent held-out points on `D_9` vanish on the unique interpolated plane octic `d(9) = 8`, all `48 / 48` dual-correspondence checks satisfy `Phi_9_hat(Phi_9(P)) == [2] P`, and all `45 / 45` additive checks match on `Jac(C_9)(F_p)` [pcc:unverified]. Line sections on the plane octic `D'_9` have residual degree `6`, lifting `Quad-2LP` smoothness to `6.33%-8.67%` (vs `0.114%` on degree-9 hyperelliptic divisors, a `~65x` geometric jump) [pcc:unverified].

---

## 5. Matched Small-Subgroup `Baseline-Rho` Calibration and Controls

On matched small prime subgroups (`p in {19, 23, 29}`, `r in {541, 14177, 23203}`), `Baseline-Rho` finishes `15 / 15` (`1,887,469` to `3,652,958` median FPM, calibrating `16,021.7` to `23,302.1 FPM/step` on `Jac(C_9)`), and every completed `Lead-G9-L2-PencilSieve` recovery (`12 / 15` within cap) matches `Baseline-Rho`'s scalar identically [pcc:unverified].

Scientific control gates (`receipts/genus9_campaign.json`):
- **A/A Control (`p = 191`, `5` independent seed pairs on `G9-L4-Zeta19-Folded`):** mean FPM ratio `1.0718`, `10 / 10` exact coordinate recoveries [pcc:unverified].
- **Negative Controls (`p = 191`):** `10 / 10` cleanly rejected (`5 / 5` mutated off-curve targets -> `InvalidDivisor`, `5 / 5` valid cofactor-shifted non-subgroup targets -> `NotInPrimeSubgroup`).
- **Deterministic Replay (`p = 191`):** `5 / 5` bitwise-identical replays across `d_hat`, `trials`, and `OpCounter` [pcc:unverified].
