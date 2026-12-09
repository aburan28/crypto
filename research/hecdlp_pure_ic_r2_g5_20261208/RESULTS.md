# Experimental Results — Round-2 Pure Index Calculus (`g = 5`)

All numbers in this report come verbatim from `receipts/r2_genus5_campaign.json` (`schema = hecdlp_pure_ic_r2_g5_20261208.v1`, `261/261` live coordinate-only `[d_hat] D_1 == D_2` recoveries in `176.06s`, strictly ordinary asymmetric non-special curves with Cartier–Manin rank `5`, zero non-IC subroutines, `FPM = fmul + fsqr + 10 * finv`, `Total Ops = FPM + fadd`) [pcc:unverified].

Prior art & lab references: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, Round-1 `isogeny-labs/crypto#7208..#7314` (`workspace#472`), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.

---

## 1. Suite 1 — General Ordinary Non-Special Curve Ladder (IC-vs-IC)

Every prime rung uses a single Kedlaya-certified asymmetric curve `C_5 : y^2 = f_{11}(x)` (`HW_rank = 5`, `hw_trace_matches = true`, `|B| / sqrt(r) <= 0.096` at `p = 73` and `<= 0.014` for `p >= 131`) across `5` identical paired seeds per arm (`175/175` verified recoveries) [pcc:unverified]:

| Prime `p` (`#J` bits / `r` bits) | Arm | Verif. | `|B|` (`|B|/sqrt(r)`) | Median FPM | Median `FPM + fadd` | Median Rel FPM | Median Grp Ops | Ratio vs R1 Cantor | Ratio vs R1 OddSieve |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `73` (`31b` / `18b`) | `Frozen-R1-Cantor-IC` | `5/5` | `37` (`0.0957`) | `8,344,648` | `17,381,776` | `7,648,956` | `10,114` | `1.00x` | `0.24x` |
| `73` | `Frozen-R1-Quad2LP-IC` | `5/5` | `37` (`0.0957`) | `3,854,577` | `8,012,735` | `3,030,086` | `3,997` | `2.16x` | `0.52x` |
| `73` | `Frozen-R1-OddPencilSieve-IC` | `5/5` | `30` (`0.0776`) | `1,990,246` | `4,047,811` | `527,421` | `1,621` | `4.19x` | `1.00x` |
| `73` | `R2-L1-EvenPade-Split` | `5/5` | `37` (`0.0957`) | `5,072,716` | `10,564,151` | `4,366,205` | `3,080` | `1.64x` | `0.39x` |
| `73` | `R2-L1-EvenPade-Sieve` | `5/5` | `30` (`0.0776`) | `2,113,182` | `4,110,334` | `557,086` | `1,097` | `3.95x` | `0.94x` |
| `73` | `R2-L2-RemTree-IC` | `5/5` | `30` (`0.0776`) | `8,001,700` | `16,955,701` | `7,186,498` | `6,312` | `1.04x` | `0.25x` |
| `73` | **`R2-L3-GrayCode-Sieve`** | `5/5` | `30` (`0.0776`) | **`1,022,083`** | **`2,621,575`** | **`106,442`** | **`788`** | **`8.16x`** | **`1.95x`** |
| `131` (`36b` / `32b`) | `Frozen-R1-Cantor-IC` | `5/5` | `76` (`0.0014`) | `7,912,295` | `16,515,849` | `6,426,258` | `9,235` | `1.00x` | `0.28x` |
| `131` | `Frozen-R1-Quad2LP-IC` | `5/5` | `76` (`0.0014`) | `6,897,629` | `14,365,509` | `5,140,919` | `6,834` | `1.15x` | `0.32x` |
| `131` | `Frozen-R1-OddPencilSieve-IC` | `5/5` | `62` (`0.0012`) | `2,226,712` | `4,543,710` | `371,907` | `1,671` | `3.55x` | `1.00x` |
| `131` | `R2-L1-EvenPade-Split` | `5/5` | `76` (`0.0014`) | `5,513,230` | `11,535,782` | `3,990,027` | `3,566` | `1.44x` | `0.40x` |
| `131` | `R2-L1-EvenPade-Sieve` | `5/5` | `62` (`0.0012`) | `1,999,844` | `4,028,325` | `290,564` | `1,355` | `3.96x` | `1.11x` |
| `131` | `R2-L2-RemTree-IC` | `5/5` | `62` (`0.0012`) | `12,410,240` | `26,131,162` | `10,740,610` | `8,940` | `0.64x` | `0.18x` |
| `131` | **`R2-L3-GrayCode-Sieve`** | `5/5` | `62` (`0.0012`) | **`1,697,306`** | **`3,804,322`** | **`54,847`** | **`1,289`** | **`4.66x`** | **`1.31x`** |
| `257` (`40b` / `34b`) | `Frozen-R1-Cantor-IC` | `5/5` | `118` (`0.0010`) | `26,505,875` | `55,340,965` | `24,451,369` | `30,513` | `1.00x` | `0.16x` |
| `257` | `Frozen-R1-Quad2LP-IC` | `5/5` | `118` (`0.0010`) | `21,913,692` | `45,750,085` | `19,348,084` | `21,174` | `1.21x` | `0.20x` |
| `257` | `Frozen-R1-OddPencilSieve-IC` | `5/5` | `96` (`0.0009`) | `4,321,046` | `8,599,160` | `1,211,185` | `2,308` | `6.13x` | `1.00x` |
| `257` | `R2-L1-EvenPade-Split` | `5/5` | `118` (`0.0010`) | `15,967,894` | `33,530,743` | `13,886,444` | `8,400` | `1.66x` | `0.27x` |
| `257` | `R2-L1-EvenPade-Sieve` | `5/5` | `96` (`0.0009`) | `4,090,459` | `7,970,083` | `900,117` | `1,782` | `6.48x` | `1.06x` |
| `257` | `R2-L2-RemTree-IC` | `5/5` | `96` (`0.0009`) | `53,982,650` | `115,400,412` | `51,717,531` | `27,776` | `0.49x` | `0.08x` |
| `257` | **`R2-L3-GrayCode-Sieve`** | `5/5` | `96` (`0.0009`) | **`2,869,059`** | **`7,144,743`** | **`109,277`** | **`1,534`** | **`9.24x`** | **`1.51x`** |
| `509` (`45b` / `29b`) | `Frozen-R1-Cantor-IC` | `5/5` | `260` (`0.0140`) | `38,809,526` | `80,019,544` | `34,036,581` | `36,151` | `1.00x` | `0.21x` |
| `509` | `Frozen-R1-Quad2LP-IC` | `5/5` | `260` (`0.0140`) | `44,079,038` | `90,693,736` | `38,038,820` | `31,553` | `0.88x` | `0.19x` |
| `509` | `Frozen-R1-OddPencilSieve-IC` | `5/5` | `213` (`0.0115`) | `8,253,301` | `15,985,003` | `1,404,927` | `1,445` | `4.70x` | `1.00x` |
| `509` | `R2-L1-EvenPade-Split` | `5/5` | `260` (`0.0140`) | `31,455,281` | `64,535,325` | `26,254,581` | `9,855` | `1.23x` | `0.26x` |
| `509` | `R2-L1-EvenPade-Sieve` | `5/5` | `213` (`0.0115`) | `7,830,620` | `15,015,492` | `957,434` | `1,229` | `4.96x` | `1.05x` |
| `509` | `R2-L2-RemTree-IC` | `5/5` | `213` (`0.0115`) | `110,918,080` | `247,336,837` | `105,421,718` | `35,199` | `0.35x` | `0.07x` |
| `509` | **`R2-L3-GrayCode-Sieve`** | `5/5` | `213` (`0.0115`) | **`6,789,247`** | **`14,625,567`** | **`162,763`** | **`1,144`** | **`5.72x`** | **`1.22x`** |
| `733` (`48b` / `40b`) | `Frozen-R1-Cantor-IC` | `5/5` | `344` (`0.0004`) | `71,121,632` | `147,129,649` | `63,104,550` | `67,276` | `1.00x` | `0.19x` |
| `733` | `Frozen-R1-Quad2LP-IC` | `5/5` | `344` (`0.0004`) | `77,266,013` | `159,650,153` | `67,569,001` | `56,782` | `0.92x` | `0.18x` |
| `733` | `Frozen-R1-OddPencilSieve-IC` | `5/5` | `282` (`0.0003`) | `13,634,359` | `26,356,593` | `2,312,225` | `2,046` | `5.22x` | `1.00x` |
| `733` | `R2-L1-EvenPade-Split` | `5/5` | `344` (`0.0004`) | `55,710,403` | `114,962,198` | `47,078,546` | `17,719` | `1.28x` | `0.24x` |
| `733` | `R2-L1-EvenPade-Sieve` | `5/5` | `282` (`0.0003`) | `12,483,414` | **`23,713,403`** | `1,737,332` | **`1,645`** | `5.70x` | `1.09x` |
| `733` | `R2-L2-RemTree-IC` | `5/5` | `282` (`0.0003`) | `230,332,411` | `524,404,799` | `221,882,141` | `65,288` | `0.31x` | `0.06x` |
| `733` | **`R2-L3-GrayCode-Sieve`** | `5/5` | `282` (`0.0003`) | **`11,680,328`** | `25,392,122` | **`231,350`** | `1,756` | **`6.09x`** | **`1.17x`** |

Key mechanisms observed in Suite 1 [pcc:unverified]:
- **Lead R2-L1 (`EvenPade-Split` & `EvenPade-Sieve`)**: Mapping to the balanced split even-degree model `Y^2 = F_{12}(X)` with exact regulator multiplicity `2k + 12 - (5 + d_R)` on `P_0` gives 3 independent degree-`<= 5` Padé residuals (`k = 0, 1, 2`) per Cantor divisor. In walk mode (`R2-L1-EvenPade-Split`), this cuts Jacobian group ops `2.59x..3.80x` (`67,276 -> 17,719` at `p = 733`) and total FPM `1.23x..1.66x` vs `Frozen-R1-Cantor-IC`. In sieve mode (`R2-L1-EvenPade-Sieve`), the rank-1 update `t_i = (s_i - s_4)/(X_i - X_4)` on degree-10 norms plus Padé target descent beats `Frozen-R1-OddPencilSieve-IC` across `p = 131..733` in both FPM (`1.05x..1.11x`) and total field ops (`1.06x..1.13x`), achieving the lowest `FPM + fadd` of all arms at `p = 733` (`23.71M` vs `26.36M`) and lower `core_nnz` (`3,942` vs `4,062`).
- **Lead R2-L3 (`GrayCode-Sieve`)**: Binary-reflected Gray-code stepping `b_i(a) = s_i - a X_i mod p` (`0 fmul`, `0 finv`, `1 fadd` per FB point per line) collapses relation-collection FPM by `4.96x..11.08x` vs `Frozen-R1-OddPencilSieve-IC` (`2,312,225 -> 231,350` at `p = 733`), making `R2-L3-GrayCode-Sieve` the fastest arm in FPM across all 5 primes (`1.17x..1.95x` over Round 1's best sieve) while remaining `1.04x..1.54x` below `Frozen-R1-OddPencilSieve-IC` even when counting every `fadd` at full `1.0x` weight. At `p = 733`, Sparse Wiedemann linear algebra (`9.62M FPM`) now accounts for `82.4%` of total FPM in `R2-L3-GrayCode-Sieve`.

---

## 2. Suite 2 — Bernstein Remainder-Tree Batch-Size Crossover (Lead R2-L2)

Measured on `N = 512` random degree-5 divisors per prime with cold `P_B(x)` setup reported separately [pcc:unverified]:

| `p` (`|B|`) | Cold `P_B` Setup FPM | `M = 16` FPM/cand | `M = 64` FPM/cand | `M = 256` FPM/cand | `M = 512` FPM/cand | Total Hits (`0/1/2/Q1`) | Per-Div Pellet+CZ FPM/cand (`0LP` hits) | Per-Div Single-GCD FPM/cand (hits) |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| `131` (`62`) | `2,061` | `558.29` | `844.82` | `1,478.50` | `2,043.78` | `27` (`2/1/1/23`) | `165.62` (`4`) | `313.57` (`56`) |
| `257` (`96`) | `4,446` | `1,130.39` | `1,419.80` | `2,057.32` | `2,627.90` | `21` (`1/1/0/19`) | `177.45` (`2`) | `335.39` (`43`) |
| `509` (`213`) | `16,855` | `2,903.38` | **`2,625.81`** | `3,266.62` | `3,840.55` | `37` (`3/3/0/31`) | `336.20` (`7`) | `623.01` (`52`) |
| `733` (`282`) | `26,761` | `3,685.73` | **`3,129.63`** | `3,769.22` | `4,343.22` | `32` (`2/2/0/28`) | `328.58` (`4`) | `609.89` (`50`) |

**Honest Crossover Finding**: At `p = 509` (`|B| = 213`) and `p = 733` (`|B| = 282`), batch size `M = 64` (`deg T_1 = 320 > |B|`) is the optimal remainder-tree batch size because root reduction `P_B mod T_1` becomes free (`0` ops), lowering cost vs `M = 16` (`1.18x`) and `M = 512` (`1.39x`). However, at prime sizes `p <= 733` (`log_2 p <= 10`), Karatsuba remainder trees remain `5.1x` more expensive per candidate than degree-5 Frobenius Single-GCD (`3,129.6` vs `609.9 FPM/cand` at `p = 733`), explaining the honest negative E2E ratio of `R2-L2-RemTree-IC` in Suite 1 (`5/5` verified on every prime) [pcc:unverified]. Asymptotic crossover favors Bernstein remainder trees only at much larger fields (`log p >> log^2 M`) with NTT-scale polynomial arithmetic.

---

## 3. Suite 3 — Bounded-Degree `D_cap` 2-Core Graph Contraction (Lead R2-L4 Part A)

Measured on identical harvested `Jac(C_5)` `2LP` relation streams (`70%` FB / `30%` LP, `16/16` verified) [pcc:unverified]:

| `p` | `D_cap = 0` (`cols` / `nnz` / `LA FPM`) | `D_cap = 2` (`cols` / `nnz` / `LA FPM`) | `D_cap = 3` (`cols` / `nnz` / `LA FPM`) | `D_cap = 4` (`cols` / `nnz` / `LA FPM`) | `D_cap = 4` LA Speedup |
|---|---|---|---|---|---:|
| `131` | `78` / `1,080` / `587,248` | `77` / `1,074` / `576,170` | `72` / `1,070` / `533,632` | `70` / `1,074` / `519,244` | **`1.13x`** |
| `257` | `119` / `1,539` / `1,276,642` | `117` / `1,529` / `1,245,731` | `112` / `1,540` / `1,194,353` | `108` / `1,574` / `1,169,705` | **`1.09x`** |
| `509` | `257` / `3,059` / `5,489,428` | `251` / `3,038` / `5,313,514` | `238` / `3,083` / `5,070,204` | `230` / `3,151` / `4,974,784` | **`1.10x`** |
| `733` | `337` / `3,946` / `9,287,864` | `328` / `3,901` / `8,919,350` | `314` / `3,940` / `8,565,486` | `298` / `4,098` / `8,362,004` | **`1.11x`** |

At `D_cap = 2`, both active columns AND matrix `nnz` decrease strictly on every prime (`3,946 -> 3,901` at `p = 733`); extending to `D_cap = 4` contracts up to `39` LP columns at `p = 733` (`337 -> 298`, `-11.6%`) with only `+3.8%` `nnz` fill, yielding a monotonic `1.09x..1.13x` Sparse Wiedemann LA reduction across all four rungs [pcc:unverified].

---

## 4. Suite 4 — Above-Threshold (`p > 720`) `Phi_5` Plane-Sextic (`d(5) = 6`) Diem `2LP` HECDLP

Overcoming Round 1's `p < 720` line-starvation barrier, all three above-threshold primes (`p in {733, 853, 997}`) use strictly ordinary non-special `Phi_5` models (`j(h) != 0, 1728`, `HW_rank = 5`, certified `quintic_rank = 21`, `sextic_rank = 27`, `N^6 / (720 p^4) > 1.06 N` sixth-power split-line surplus). All `36/36` coordinate-only recoveries (`3` seeds per arm per prime) verified on `Jac(C_5)` [pcc:unverified]:

| `p` (`#J` / `r`, `smooth_pts`) | Arm | Verif. | `|B|` | Median Rel FPM | Median Ind FPM | Median LA FPM | Median Total FPM | Ratio vs R1 Cantor |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `733` (`48b` / `32b`, `N = 747`) | **`R2-L3-Phi5-PlaneSextic`** | `3/3` | `627` | **`1,118,130`** | `35,638,781` | `30,724,094` | `69,437,305` | `0.81x` |
| `733` (`a = 724, b = 185`) | `Frozen-R1-Cantor-IC` | `3/3` | `376` | `47,557,409` | `0` | `7,769,626` | `56,473,768` | `1.00x` |
| `733` | `Frozen-R1-OddPencilSieve-IC` | `3/3` | `308` | `1,866,428` | `1,321,810` | `11,637,448` | `14,761,384` | `3.83x` |
| `733` | `R2-L1-EvenPade-Sieve` | `3/3` | `308` | `1,269,118` | `1,129,523` | `11,117,478` | **`13,772,271`** | `4.10x` |
| `853` (`49b` / `34b`, `N = 869`) | **`R2-L3-Phi5-PlaneSextic`** | `3/3` | `729` | **`879,513`** | `24,042,627` | `43,385,651` | `70,459,950` | `0.92x` |
| `853` (`a = 496, b = 16`) | `Frozen-R1-Cantor-IC` | `3/3` | `439` | `52,721,700` | `0` | `10,564,802` | `64,531,939` | `1.00x` |
| `853` | `Frozen-R1-OddPencilSieve-IC` | `3/3` | `359` | `2,017,863` | `1,768,504` | `15,728,227` | `19,426,335` | `3.32x` |
| `853` | `R2-L1-EvenPade-Sieve` | `3/3` | `359` | `1,513,591` | `1,284,902` | `14,980,427` | **`17,833,524`** | `3.62x` |
| `997` (`50b` / `34b`, `N = 1,020`) | **`R2-L3-Phi5-PlaneSextic`** | `3/3` | `856` | **`676,802`** | `14,634,823` | `57,968,794` | **`75,637,802`** | **`1.04x`** |
| `997` (`a = 720, b = 826`) | `Frozen-R1-Cantor-IC` | `3/3` | `511` | `62,989,704` | `0` | `14,215,471` | `78,369,019` | `1.00x` |
| `997` | `Frozen-R1-OddPencilSieve-IC` | `3/3` | `419` | `2,347,577` | `1,029,445` | `20,946,874` | `24,353,794` | `3.22x` |
| `997` | `R2-L1-EvenPade-Sieve` | `3/3` | `419` | `1,727,350` | `1,248,618` | `20,175,496` | **`23,195,825`** | `3.38x` |

Key scaling takeaways from Suite 4 [pcc:unverified]:
- **First Live `Phi_5` Plane-Sextic Crossover Above `p > 720`**: Across `p = 733 -> 853 -> 997`, `R2-L3-Phi5-PlaneSextic` total FPM rises only `+8.9%` (`69.44M -> 70.46M -> 75.64M`) while `Frozen-R1-Cantor-IC` rises `+38.8%` (`56.47M -> 64.53M -> 78.37M`), crossing below `Frozen-R1-Cantor-IC` at `p = 997` (`1.04x`) on a 50-bit ordinary Jacobian (`#J = 1,009,974,100,078,872`).
- **Relation-Phase Advantage vs Linear-Algebra Overhead**: Because batched point-pencil slope collisions harvest `1,118` split 6-point lines early at `p = 997`, `Phi_5` relation FPM drops *monotonically* (`1.12M -> 0.88M -> 0.68M`), beating `Frozen-R1-OddPencilSieve-IC` by `3.47x` and `R2-L1-EvenPade-Sieve` by `2.55x` in relation collection. In total E2E FPM at `p = 997`, `R2-L1-EvenPade-Sieve` (`23.20M`) remains `3.26x` ahead of `Phi_5` (`75.64M`) because `Phi_5` carries a `2.04x` wider plane factor base (`856` vs `419` columns, driving `57.97M` LA FPM vs `20.18M`) plus `14.63M` target pushforward FPM; `THEORY.md`'s `Delta alpha = -1/10` (`3/2` vs `8/5`) asymptotic advantage over sieved hyperelliptic `2LP` is expected at larger primes where `2LP` shrinks the plane factor base well below `p`.

---

## 5. Suite 5 — Order-Free Multi-Prime CRT Sparse Wiedemann (`r_opt = None`)

All `6/6` runs received `r_opt = None` (zero knowledge of `#J` or `r`) and recovered BOTH exact prime subgroup order `r = ord(D_1)` and exact `d_hat` (`[d_hat] D_1 == D_2`) directly from integer relation matrices [pcc:unverified]:

| `p` | Seed | True `r` | Recovered `r` | Verified | `|B|` | CRT Primes | `den` Bits `(A_1, A_2)` | GCD Annihilator | Total FPM |
|---|---:|---:|---:|---|---:|---:|---|---:|---:|
| `73` | `6074` | `149,489` | `149,489` | `true` | `37` | `8` | `(32, 29)` | `18,536,636` | `2,289,488` |
| `73` | `6171` | `149,489` | `149,489` | `true` | `37` | `8` | `(28, 33)` | `17,191,235` | `1,730,058` |
| `131` | `6132` | `2,848,251,313` | `2,848,251,313` | `true` | `76` | `10` | `(66, 62)` | `11,393,005,252` | `3,060,214` |
| `131` | `6229` | `2,848,251,313` | `2,848,251,313` | `true` | `76` | `10` | `(59, 63)` | `11,393,005,252` | `2,877,322` |
| `257` | `6258` | `12,755,553,163` | `12,755,553,163` | `true` | `118` | `12` | `(93, 96)` | `701,555,423,965` | `7,380,546` |
| `257` | `6355` | `12,755,553,163` | `12,755,553,163` | `true` | `118` | `12` | `(98, 95)` | `25,511,106,326` | `7,263,564` |

Extracting `u^T A^{-T} v mod q_l` directly from first-pass Krylov minimal polynomials needs only `8..12` 60-bit CRT primes (`1.73M..7.38M` total FPM — only `1.4x..1.8x` above known-order `R2-L1-EvenPade-Sieve`!) [pcc:unverified].

---

## 6. Suite 6 — Scientific Controls

- **Same-curve paired-seed A/A control (`p = 257`, 5 pairs)**: Mean FPM ratio `1.0187` for `R2-L1-EvenPade-Sieve` and `1.1302` for `Frozen-R1-OddPencilSieve-IC` (`20/20` verified) [pcc:unverified].
- **Negative & curve-eligibility controls (`10/10` passed)**: Programmatically rejected `j = 0`, `j = 1728`, singular depressed cubic, isotrivial `y^2 = x^{11} + a`, `y^2 = x^{11} + a x`, anomalous `#J == p^5`, anomalous `r == p`, low embedding degree `r | (p^k - 1)`, wrong subgroup order `r + 2`, and corrupted Mumford divisor `v` [pcc:unverified].
- **Live bitwise deterministic replay (`4/4` exact)**: Re-running `Frozen-R1-OddPencilSieve-IC`, `R2-L1-EvenPade-Sieve`, `R2-L2-RemTree-IC`, and `R2-L3-GrayCode-Sieve` at `p = 257` with identical seeds produced bitwise identical `recovered`, `total_ops` (`fmul, fsqr, fadd, finv`), `relations`, `core_cols`, and `core_nnz` (`8/8` verified) [pcc:unverified].
