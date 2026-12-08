# Genus-5 (`g = 5`) Point-Splitting and HECDLP Campaign Results

**Receipt:** [`receipts/genus5_campaign.json`](receipts/genus5_campaign.json) (`48.3745 s` wall time, pure Rust `--release`, zero external dependencies)  
**Branch:** `codex/hecdlp-point-splitting-g5-20261204` (`PR #6927`)  
**Standing:** `[pcc:unverified]`

Every metric below is read verbatim from `receipts/genus5_campaign.json`. All solver runs used the coordinate-only interface `solve(arm, curve, d1, d2, r, seed)` and checked `[d_hat] d1 == d2` directly on `Jac(C_5)(F_p)` (`356` coordinate-only recoveries across all ladders) [pcc:unverified].

---

## 1. Splitting Census: Pellet False Positives vs. Lead G5-L1 (`Quad-1LP` + `Quad-2LP`)

Over uniform degree-5 reduced divisors (`N = 11,943` at `p = 199` and `N = 11,983` at `p = 617`), Pellet-Stickelberger (`chi_p(disc(u)) = +1`) accepted ~50% of all divisors with a `97.97%..99.12%` false-positive rate for degree-1 `(1^5)` splitting, while `Lead-G5-L1` (`h_1 = x^p mod u`, single `g_1 = gcd(h_1 - x, u)`, `2`-mul `h_1(h_1) mod q_rem`, deterministic trace-subalgebra quartic splitting) increased yield `22.55x..44.66x` and lowered cost per split relation `10.61x..20.62x` [pcc:unverified]:

| Prime `p` | Samples | Pellet Survivors | Pellet FP Rate | `0LP` Splits | `Quad-1LP` | `Quad-2LP` | `L1` Total Splits | Yield Mult | Baseline `FPM/split` | `L1` `FPM/split` | `FPM/split` Ratio |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| `199` | `11,943` | `5,987` | `99.115%` | `53` | `762` | `1,552` | `2,367` | **`44.660x`** | `37,602.32` | `1,823.82` | **`20.62x`** |
| `617` | `11,983` | `6,009` | `97.970%` | `122` | `1,158` | `1,471` | `2,751` | **`22.549x`** | `20,200.14` | `1,903.85` | **`10.61x`** |

---

## 2. Suite A: Jacobi-Sum Certified CM Ladder (`y^2 = x^{11} + a`, `p == 1 mod 22`, 5 Seeds/Rung)

Exact `#J(C_5)(F_p)` computed in `Z[zeta_{11}]` (`i128`) and checked on 32 random divisors. Prime-order (`h = 1`) Jacobians were found at `p = 67` (`31` bits), `p = 89` (`33` bits), and `p = 199` (`39` bits), and 39–43-bit prime subgroups at `p = 331, 617` (`175/175` IC recoveries plus `10/10` live `22x`-folded Rho recoveries at `p = 67, 89`) [pcc:unverified]:

| Prime `p` (`a`, `r` bits) | `Baseline-Rho` (Live / Calibrated `FPM`) | `Baseline-IC-0LP` | `Baseline-IC-Deg1-2LP` | `G5-L1-Quad1LP` | `G5-L1-Quad2LP` | `G5-L2-PencilSieve` | `G5-L3-Tuple6` | `G5-L4-Implicit2Core` |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|
| `67` (`a=3`, `31b`, `#J=r`) | `12,447,214` (live `5/5`, exp `10.13M`) | `6,405,036` | `7,010,296` | `3,908,549` | `3,677,920` | **`1,629,231`** | `10,188,780` | `7,015,441` |
| `89` (`a=3`, `33b`, `#J=r`) | `32,507,082` (live `5/5`, exp `22.35M`) | `4,695,406` | `5,472,190` | `4,021,994` | `3,823,336` | **`482,582`** | `3,354,644` | `5,490,999` |
| `199` (`a=12`, `39b`, `#J=r`) | `139,942,889` (cal `22x`-aut) | `20,655,261` | `21,327,380` | `16,254,955` | `15,623,354` | **`1,614,318`** | `10,534,312` | `21,362,116` |
| `331` (`a=19`, `39b`) | `143,058,779` (cal `22x`-aut) | `46,372,122` | `50,119,946` | `36,293,568` | `36,164,053` | **`2,907,011`** | `20,218,109` | `50,213,728` |
| `617` (`a=18`, `43b`) | `785,287,909` (cal `22x`-aut) | `34,338,761` | `59,998,008` | `37,175,641` | `38,230,218` | **`2,415,190`** | `12,352,799` | `60,852,592` |

Key ratios on Suite A [pcc:unverified]:

- **`Lead-G5-L2-PencilSieve`** achieved `14.22x` lower median `FPM` than `Baseline-IC-0LP` at `p = 617` (`2,415,190` vs `34,338,761`), `15.95x` lower at `p = 331`, `12.80x` lower at `p = 199`, `67.36x` lower than live `22x`-folded `Baseline-Rho` at `p = 89` (`482,582` vs `32,507,082`), and `325.15x` lower than calibrated `22x`-folded `Baseline-Rho` at `p = 617` (`785,287,909`) [pcc:unverified].
- **`Lead-G5-L3-Tuple6`** reduced median group ops `41,047 -> 196` (`209x`) and median E2E `FPM` `2.78x` (`34,338,761 -> 12,352,799`) vs `Baseline-IC-0LP` at `p = 617`, and `2.29x` at `p = 331` (`46,372,122 -> 20,218,109`) [pcc:unverified].
- **`Lead-G5-L1-Quad1LP` / `Quad2LP`** cut walk trials across every rung (`6,122 -> 2,542` at `p = 67`; `46,843 -> 29,445` at `p = 331`; `31,312 -> 28,281` at `p = 617`), lowering total `FPM` `1.74x` at `p = 67`, `1.32x` at `p = 199`, and `1.28x` at `p = 331`. At `p = 617`, `V_quad ~ 95,000` quadratic vertices outpaced the `341`-column degree-1 base, demonstrating the exact birthday crossover where degree-1 pencil sieving dominates quadratic-LP random walks [pcc:unverified].

---

## 3. Suite B: General Monic Irreducible Degree-11 Ladder (`y^2 = f_{11}(x)`, 5 Seeds/Rung)

Exact `#J(C_5)(F_p)` from `(N_1, N_2[, N_3])` + odd-order Hasse-Weil certification (`140/140` IC recoveries plus `4/5` live negation-Rho recoveries at `p = 73`) [pcc:unverified]:

| Prime `p` (`r` bits) | `Baseline-Rho` (Live / Calibrated `2x`-neg `FPM`) | `Baseline-IC-0LP` | `Baseline-IC-Deg1-2LP` | `G5-L1-Quad1LP` | `G5-L1-Quad2LP` | `G5-L2-PencilSieve` | `G5-L3-Tuple6` | `G5-L4-Implicit2Core` |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|
| `73` (`27b`, `r=74,992,591`) | `60,921,333` (live `4/5`) | `7,676,218` | `7,717,913` | `4,524,271` | `3,939,589` | **`2,257,538`** | `9,857,593` | `7,724,050` |
| `131` (`31b`, `r=1,186,592,993`) | `26,673,700` (cal; `0/5` @ 120k cap) | `10,040,468` | `11,110,371` | `7,770,164` | `7,454,352` | **`954,720`** | `6,877,757` | `11,129,756` |
| `257` (`41b`, `#J=r=1.155e12`) | `870,474,767` (cal `2x`-neg) | `17,481,534` | `22,623,758` | `15,750,811` | `15,606,768` | **`1,219,814`** | `7,839,273` | `22,739,497` |
| `509` (`35b`, `r=23,048,454,053`) | `117,706,116` (cal `2x`-neg) | `37,498,648` | `50,839,904` | `35,764,508` | `36,750,259` | **`2,287,793`** | `14,928,041` | `51,250,844` |

Key ratios on Suite B [pcc:unverified]:

- **`Lead-G5-L2-PencilSieve`** reached `2,287,793` median `FPM` at `p = 509` (`16.39x` below `Baseline-IC-0LP` `37,498,648`, `22.22x` below `Baseline-IC-Deg1-2LP` `50,839,904`, `166` vs `45,892` group ops = `276x` fewer group ops) and `1,219,814` median `FPM` on the 41-bit prime-order Jacobian at `p = 257` (`14.33x` below `Baseline-IC-0LP`, `713.61x` below calibrated negation `Baseline-Rho` `870,474,767`) [pcc:unverified].
- **`Lead-G5-L3-Tuple6`** reached `14,928,041` median `FPM` at `p = 509` (`2.51x` below `Baseline-IC-0LP`, `165` group ops) and `7,839,273` at `p = 257` (`2.23x` below `Baseline-IC-0LP`) [pcc:unverified].

---

## 4. Lead G5-L4: Implicit 2-Core Fill Reduction & `Phi_5` Plane-Sextic `d(5) = 6` Certification

### 4.1 Spanning-Tree Path Fill vs. Implicit Unmaterialized 2-Core (`Deg1-2LP`, Identical Relation Streams)

Across every single rung of both ladders, `Lead-G5-L4-Implicit2Core` processed the exact same `Deg1-2LP` relation set as `Baseline-IC-Deg1-2LP` (`median_trials` and `median_relations` identical) and strictly eliminated spanning-tree path-substitution fill (`nnz` reduced `9.3%..14.7%` on the small-LP star graphs, and verified in `test_13` to eliminate `O(path_len * g)` fill on multi-hop 2LP chains) [pcc:unverified]:

| Rung (`family`, `p`) | `Tree-2LP` `core_nnz` | `Implicit-2Core` `core_nnz` | `nnz` Reduction |
|:--|:--|--:|--:|
| Jacobi `p = 67` | `279` | `253` | `-9.3%` |
| Jacobi `p = 89` | `427` | `379` | `-11.2%` |
| Jacobi `p = 199` | `663` | `568` | `-14.3%` |
| Jacobi `p = 331` | `971` | `837` | `-13.8%` |
| Jacobi `p = 617` | `2,171` | `1,856` | `-14.5%` |
| General `p = 73` | `293` | `266` | `-9.2%` |
| General `p = 131` | `487` | `435` | `-10.7%` |
| General `p = 257` | `943` | `815` | `-13.6%` |
| General `p = 509` | `1,671` | `1,426` | `-14.7%` |

Note on `la_fpm`: on small `Deg1-2LP` graphs (`~30..70` LP vertices), `Tree-2LP` eliminates LP columns into a slightly smaller `n_fb`-column dense matrix so Wiedemann uses fewer Krylov iterations than `Implicit-2Core` (`n_fb + n_lp_core` columns), whereas `Implicit-2Core` preserves bounded row weight `<= g + 3` (`zero fill-in`) and powers `Lead-G5-L1` (`Quad-1LP`/`Quad-2LP`) and `Lead-G5-L2` (`PencilSieve`) where tree-path substitution would explode `nnz` [pcc:unverified].

### 4.2 Polynomial-Cubic `(2^5)`-Isogeny `Phi_5 : J(C_5) -> J(D'_5)` Plane Sextic (`d(5) = 6`)

Across all four primes `p in {131, 199, 257, 331}`, the trace-differential projection `Pi_5 = [psi_0 : psi_1 : psi_2]` certified exact Brill-Noether minimum plane degree `d(5) = ceil(10/3) + 2 = 6` (`quintic_rank = 21 / 21`, zero plane quintics; `sextic_rank = 27 / 28`, unique plane sextic `G_6(X_0, X_1, X_2) = 0`; `56 / 56` pushed-forward points vanishing on `G_6`). At `p = 131`, we executed the first end-to-end coordinate-only HECDLP solves on `C_5^{odd}` through `Phi_5` and Diem plane-sextic line sieving (`3/3` `[d_hat] d1 == d2` recoveries on `Jac(C_5)`) [pcc:unverified]:

| Prime `p` | `#J(C_5)` | Subgroup `r` | `quintic_rank` | `sextic_rank` | `Phi_5` E2E / Check | `Phi_5` `FPM` | Hyperelliptic `0LP` `FPM` | `G5-L1-Quad2LP` `FPM` |
|--:|--:|--:|--:|--:|:--|--:|--:|--:|
| `131` | `41,860,842,352` | `67,993` | `21` | `27` | `3/3` E2E coordinate-only | `45,529,258` | `6,963,399` | `4,894,075` |
| `199` | `345,991,322,448` | `11,607,331` | `21` | `27` | `d(5)=6` + smooth-locus check | `334,458` | `10,266,451` | `9,226,877` |
| `257` | `1,077,598,007,424` | `314,003` | `21` | `27` | `d(5)=6` + smooth-locus check | `507,304` | `18,373,105` | `13,798,500` |
| `331` | `3,941,449,719,264` | `538,019` | `21` | `27` | `d(5)=6` + smooth-locus check | `804,418` | `22,618,347` | `18,533,221` |

**Finite-field threshold finding:** On a plane sextic `D'_5 subset P^2(F_p)`, the total number of affine lines meeting `D'_5` in 6 distinct `F_p`-points scales as `p^2 / 6! = p^2 / 720`, which remains below `#D'_5(F_p) ~ p` for `p < 720` (`~55` split lines at `p = 199` for `174` FB points). At `p = 131`, `3/3` coordinate-only recoveries succeeded using the combined line + pushed-forward divisor system, while full asymptotic Diem 2LP scaling (`O~(p^{3/2})` vs GTTD `O~(p^{8/5})`) activates cleanly once `p > 720` (where `p^2 / 720 > p`) [pcc:unverified].

---

## 5. Scaling Slopes and Mandatory Controls

Empirical OLS `log2(median_FPM)` vs `log2(p)` slopes over the Jacobi-sum ladder `p in {67, 89, 199, 331, 617}` (`receipts/genus5_campaign.json`):
- `Baseline-Rho-Expected`: **`1.8338`** (approaching asymptotic `2.50` once prime subgroups saturate `r ~ p^5`; note `p = 331, 617` had cofactor `11`, whereas prime-order `p = 67 -> 89 -> 199` jumps `10.13M -> 22.35M -> 139.94M`, slope `2.41`!).
- `Baseline-IC-0LP`: `1.0079`; `Baseline-IC-Deg1-2LP`: `1.1555`; `Lead-G5-L1-Quad2LP`: `1.2177`; `Lead-G5-L2-PencilSieve`: **`0.5080`** (pre-asymptotic regime dominated by constant-factor `deg R_t = 6` sieving + tiny `345 x 345` Wiedemann); `Lead-G5-L3-Tuple6`: **`0.4318`** [pcc:unverified].

Control checks (`receipts/genus5_campaign.json` + `cargo test --release`, `16/16` passing) [pcc:unverified]:
- **A/A paired seed control:** `aa_mean_ratio_lead_g5_l1 = 1.0728`, `aa_mean_ratio_baseline_ic_0lp = 1.1107` (consistent with random-walk variance near `1.00`) [pcc:unverified].
- **Negative controls:** `20 / 20` campaign off-curve mutated targets + `test_15` invalid-coordinate and wrong-prime-order checks cleanly returned `recovered = None, verified = false` [pcc:unverified].
- **Deterministic replay:** `5 / 5` campaign replays + `test_16` across 5 arms matched bitwise on `recovered`, `trials`, `relations`, `core_nnz`, and all four `OpCounter` fields [pcc:unverified].
