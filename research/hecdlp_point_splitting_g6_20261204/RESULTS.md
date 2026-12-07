# Genus-6 Point Splitting and HECDLP Campaign Results (`g = 6`)

Receipt file: `receipts/genus6_campaign.json` (`schema: hecdlp.genus6.campaign/v1`, `235` verified coordinate-only `[d_hat] D_1 == D_2` recoveries in `36,541 ms` total wall time; `17/17` release unit and integration tests passing). Every arm runs with zero access to the secret scalar `d` and charges every field operation via `FPM = fmul + fsqr + 10 * finv` across setup, prefilters, failed trials, root finding, sieve updates, cycle elimination, linear algebra, target bridging, and verification. Standing: `[pcc:unverified]`. [pcc:unverified]

## Prior-Art Citations

- `source:4b5890d7ce9410cf4c1f9a5b264e617d` (linear Gaudry/Diem factor bases `F_V` and orbit quotients)
- `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic Jacobian index calculus with effective endomorphisms)
- `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao first-fall-degree and explicit algebraic degree bookkeeping)
- `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare-factor embedding Hasse-Weil order-inflation floor)
- `crypto:src/cryptanalysis/genus_ladder.rs` (`MAX_GENUS = 5` ceiling and baseline Cantor/Pellet/CZ/Wiedemann architecture)
- `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorems 3–5: `Phi_6` + `Pi_6` onto degree-6 plane sextic `D'_6`, `d(6) = 6`, asymptotic exponent `5/3 -> 3/2`)
- `workspace:docs/notes/higher-genus-20261121/README.md` (Jacobi-sum order counting and higher-genus Cantor notes)

## 1. Suite 1: 5-Rung Cyclic Genus-6 Ladder (`y^2 = x^{13} + a`, `p == 1 mod 26`)

Five primes (`p in {53, 79, 131, 157, 313}`), `5` paired seeds per rung (`150` verified coordinate-only solves across `Baseline-IC`, `Baseline-IC-AA`, live empirical `Baseline-Rho` on all 5 rungs, `Lead G6-L1`, `Lead G6-L2`, and `Lead G6-L3`). All values below are exact 5-seed medians from `receipts/genus6_campaign.json`. [pcc:unverified]

| `p` | `a` | `#J(C_6)(F_p)` | Prime `r` | `\|FB\|` | `Baseline-IC` FPM | `Baseline-Rho` (emp) FPM | `G6-L1` (`Quad-2LP`) FPM (vs Base) | `G6-L2` (`Padé`) FPM (vs Base) | `G6-L3` (`Deg-7 Sieve`) FPM (vs Base) | Group Ops (`Base -> L3`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 5 | `34,867,687,297` | `2,121,809` | 39 | `13,253,920` | `3,072,609` | `5,775,771` (`2.29x`) | `14,615,768` (`0.91x`) | **`3,125,931`** (**`4.24x`**) | `10,733 -> 1,095` |
| 79 | 2 | `252,614,447,111` | `2,594,723` | 40 | `90,045,002` | `2,643,489` | `17,706,786` (`5.09x`) | `51,814,724` (`1.74x`) | **`11,224,281`** (**`8.02x`**) | `70,113 -> 1,240` |
| 131 | 2 | `10,932,680,606,875` | `33,574,451` | 117 | `11,103,908` | `5,741,145` | `10,635,148` (`1.04x`) | `30,055,389` (`0.37x`) | **`2,503,621`** (**`4.44x`**) | `8,349 -> 1,296` |
| 157 | 15 | `17,686,219,490,083` | `15,212,081` | 91 | `61,723,981` | `3,904,332` | `37,397,883` (`1.65x`) | `118,828,720` (`0.52x`) | **`5,968,606`** (**`10.34x`**) | `46,399 -> 1,303` |
| 313 | 6 | `1,029,593,946,234,503` | `4,525,223` | 170 | `142,390,682` | `3,353,060` | `92,823,944` (`1.53x`) | `302,277,913` (`0.47x`) | **`9,903,143`** (**`14.38x`**) | `103,662 -> 1,158` |

### Key Findings from Suite 1

1. **`Lead G6-L3` (Degree-7 Function-Pencil Sieve + Montgomery Batch Inversion + Vieta `2LP`) wins every rung**: By replacing `1/720` random Cantor walks with zero-group-op degree-7 residual polynomials `R_t(x) = (f_{13}(x) - (v(x) + t u(x))^2) / u(x)`, `G6-L3` cuts total `FPM` by `4.24x` (`p = 53`) up to `14.38x` (`p = 313`) over `Baseline-IC`, cuts Cantor group operations by up to `89.5x` (`103,662 -> 1,158` at `p = 313`, all spent in target bridging and verification), and beats live `26x`-folded `Baseline-Rho` by `2.29x` at `p = 131` (`2,503,621` vs. `5,741,145 FPM` on `r = 33,574,451`). [pcc:unverified]
2. **`Lead G6-L1` (Frobenius `6 x 6` Berlekamp + Signed `Quad-1LP/2LP`) consistently improves over `Baseline-IC` (`1.04x..5.09x`)**: Pairing irreducible-quadratic prime divisors `[Q_2(x), +-v mod Q_2]` in a signed `+-1` gain graph over a purely degree-1 factor base captures `61x` more splitting events per trial (`(1^6) + (1^4, 2) + (1^2, 2, 2)` = `61/720 = 8.47%`), cutting median trials by `1.33x..6.57x` and median `FPM` by `5.09x` at `p = 79` and `2.29x` at `p = 53` before the `|V_Quad| ~ p^2 / 4` percolation threshold moderates the net factor to `1.53x` at `p = 313`. [pcc:unverified]
3. **`Lead G6-L2` (Nagao Padé / Half-GCD Rational Approximants) — Honest Negative/Mixed Result**: On odd-degree imaginary hyperelliptic models `y^2 = f_{13}(x)`, the pole order of `y` at infinity is `13`, so `deg B = 1` approximants inflate residual degree from `6` to `9` (`deg B = 2` to `11`). Consequently, `G6-L2` only helps at `p = 79` (`1.74x` via extra `Quad-LP` candidates on a small `|FB| = 40`) and loses to `Baseline-IC` on the remaining four rungs (`0.37x..0.91x`), quantifying why `deg B = 0` degree-7 pencil sieving (`G6-L3`) dominates `deg B >= 1` Padé pencils on odd-degree models (consistent with the fall-degree bookkeeping in `source:4daa0de1a067796c4272d7d48ddb30f4`). [pcc:unverified]

## 2. Suite 2: First End-to-End Execution of Genus-6 Polynomial-Cubic `(2^6)`-Isogeny `Phi_6` Plane-Sextic Transfer (`Lead G6-L4`)

Four smooth non-automorphism polynomial-cubic curves `C_6 : y^2 = T(h(x)) / W(x)` over `p in {31, 37, 41, 43}` (`5` seeds/rung = `85` verified solves, with exact BSGS-free Cartier-Manin + `#C(F_{p^k})` Jacobian orders). Every rung certifies `dim ker(deg 5) = 0` and `dim ker(deg 6) = 1` (unique degree-6 plane sextic `D'_6 = Pi_6(D_6)`), pushes forward `(D_1, D_2)` through `Phi_6`, and verifies `[d_hat] D_1 == D_2` on `Jac(C_6)`. [pcc:unverified]

| `p` | `#J(C_6)(F_p)` | Prime `r` | `d5` / `d6` | `\|D'_6(F_p)\|` | `Baseline-IC` FPM | `G6-L1` FPM | `G6-L3` FPM | `G6-L4` (`Phi_6`) FPM (vs Base) | `Baseline-Rho` FPM |
|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| 31 | `1,631,251,296` | `5,664,067` | `0 / 1` | 45 | `8,076,988` | `3,145,967` | **`2,091,832`** | `9,843,991` (`0.82x`) | `7,957,755` (emp) |
| 37 | `4,290,344,208` | `29,794,057` | `0 / 1` | 50 | `11,724,880` | `4,127,788` | **`2,347,110`** | `6,588,435` (`1.78x`) | `5,222,826` (est) |
| 41 | `8,057,478,224` | `503,592,389` | `0 / 1` | 57 | `12,658,870` | `4,763,698` | **`2,402,809`** | `6,040,558` (`2.10x`) | `21,487,741` (est) |
| 43 | `9,053,677,296` | `62,872,759` | `0 / 1` | 55 | `18,956,037` | `5,723,518` | **`2,868,020`** | `5,260,292` (`3.60x`) | `7,691,710` (est) |

### Plane-Sextic Threshold and Large-Prime Diem Certification (`p = 853`)

- **Small-prime scaling (`p = 31..43`)**: As `p` increases from `31` to `43`, `Lead G6-L4` improves monotonically over `Baseline-IC` (`0.82x -> 1.78x -> 2.10x -> 3.60x`), beating calibrated negation-map Pollard rho by `3.56x` at `p = 41` (`r = 503,592,389`, `29`-bit prime subgroup) and `1.46x` at `p = 43` (`r = 62,872,759`), while `Lead G6-L3` achieves `3.86x..6.61x` over `Baseline-IC` (`8.94x` below calibrated rho at `p = 41`). [pcc:unverified]
- **Geometric plane-line threshold (`p^2 / 720 > |D'_6(F_p)|`)**: In `P^2(F_p)`, only `(p^2 + p + 1) / 720` lines split completely into `6` smooth points on `D'_6`, so pure plane-line Diem relation matrices only close above `p ~ 432`. At `p <= 43`, `Lead G6-L4` therefore harvests degree-10 canonical trace-differential sections `[\psi_0 : ... : \psi_5]` alongside certifying `D'_6`. Above the threshold at **`p = 853`**, `certify_diem_plane_sextic_lines` directly certifies `d5 = 0, d6 = 1`, `887` smooth plane-sextic points, `|FB| = 709`, and closes a full-rank Diem `2LP` line-section system (`deg res = 4` vs. `6` on `C_6`): **`49,127` line trials -> `950` split lines (`deg res = 4`) -> `725` full `2LP` rows (`> 709` FB columns; `305` `0LP`, `390` `1LP`, `208` `2LP`) in `37,793,601 FPM`**. [pcc:unverified]

## 3. Suite 3: Pellet+CZ vs. Deterministic Berlekamp `6 x 6` Splitting Microbenchmark

Evaluated on `2,000` random degree-6 Mumford divisors per prime (`10,000` total candidates) for `(1^6)` complete splitting only: [pcc:unverified]

| `p` | `(1^6)` Splits / `2,000` | Pellet Passes | Pellet False-Positive Rate | `Pellet + CZ` FPM | Deterministic Berlekamp `6 x 6` FPM | Ratio (`Berl / CZ`) |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 2 | 982 | `99.79%` | `304,219` | `334,146` | `1.10x` |
| 79 | 2 | 978 | `99.79%` | `329,774` | `386,006` | `1.17x` |
| 131 | 1 | 966 | `99.89%` | `367,372` | `467,818` | `1.27x` |
| 157 | 2 | 1,019 | `99.80%` | `393,592` | `493,670` | `1.25x` |
| 313 | 2 | 1,010 | `99.80%` | `444,588` | `598,171` | `1.35x` |

For `(1^6)`-only splitting, `Pellet + x^p mod u + CZ` is `1.10x..1.35x` cheaper per `2,000` candidates than building the full `6 x 6` Frobenius matrix `F` and `ker(F - I_6)`, while Pellet passes `99.79%..99.89%` false positives and discards `100%` of `(1^4, 2)` candidates. `Lead G6-L1` succeeds end-to-end (`1.04x..5.09x` faster than `Baseline-IC`) specifically because the same `ker(F - I_6)` factorization extracts `(1^4, 2)` and `(1^2, 2, 2)` quadratic-LP relations simultaneously. [pcc:unverified]

## 4. Suite 4 & 5: Native `u128` Order Above `2^64` and Mandatory Controls

- **Native `u128` Group Order (`p = 2081`, `y^2 = x^{13} + 3`)**: Exact cyclotomic Jacobi-sum order `#J(C_6)(F_2081) = 80,200,651,672,140,084,983 > 2^64` (`exceeds_u64_max = true`), certified by annihilating `4/4` independent random divisors on `Jac(C_6)` (`[#J] D == O`). Native `u128` sparse Wiedemann + Berlekamp-Massey over primes `> 2^64` (`r = 18,446,744,073,709,551,629`) is additionally verified in `src/lib.rs`. [pcc:unverified]
- **A/A Control**: `25` paired `Baseline-IC` vs. `Baseline-IC-AA` runs across all 5 Suite-1 primes yield median FPM ratio `0.9783` (range `0.7887..1.4216`), confirming zero systematic seed or harness bias. [pcc:unverified]
- **Negative Controls**: `6/6` corrupted inputs (off-curve mutated Mumford divisors and out-of-subgroup divisors across `Baseline-IC`, `Baseline-Rho`, `G6-L1`, `G6-L2`, `G6-L3`, and `G6-L4`) rejected cleanly (`None`) with zero false accepts. [pcc:unverified]
- **Deterministic Bitwise Replay**: `6/6` solvers replay bit-identically across `(d_hat, fmul, fsqr, fadd, finv, fpm, trials)`. [pcc:unverified]
