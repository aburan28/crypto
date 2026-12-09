# Round-3 Genus-7 Pure Index Calculus Results

All numbers below match `receipts/r3_genus7_campaign.json` verbatim (`cargo run --release --bin r3_g7_campaign`) on strictly ordinary general asymmetric genus-7 curves (`Cartier-Manin rank = 7`, zero non-IC code) [pcc:unverified].

## 1. R3-L1: 2-Prime NTT + Newton-Reciprocal Remainder Tree vs Schoolbook & Frobenius

Every NTT butterfly, twiddle, Garner CRT, and Newton-reciprocal multiplication is charged `1 mul = 1 fmul`; `100%` classification parity (`473/473`, `502/502`, `501/501` hits matched) holds across all three primes [pcc:unverified].

| `p` | `|FB_1|` | Frobenius (512 divs) | `M = 16` SB / NTT | `M = 64` SB / NTT | `M = 256` SB / NTT | `M = 512` SB / NTT | `M = 512` NTT vs SB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `257` | `132` | `623,479` | `1,047,305` / `3,421,205` | `1,604,159` / `3,950,325` | `3,835,999` / `4,532,599` | `6,826,897` / `4,854,572` | `1.406x` |
| `509` | `268` | `1,159,106` | `2,005,690` / `9,181,607` | `2,587,780` / `7,995,440` | `4,914,001` / `8,577,842` | `8,016,877` / `8,899,879` | `0.901x` |
| `1009` | `505` | `1,225,903` | `2,873,411` / `13,739,326` | `3,464,921` / `10,515,318` | `5,835,438` / `11,097,808` | `8,987,808` / `11,419,889` | `0.787x` |

At `p = 257, M = 512`, `R3-L1-NTT-RemainderTree` beats `Frozen-R2-Schoolbook-RemTree` by `1.406x` (`4,854,572` vs `6,826,897` FPM), while at `p = 509, 1009` 2-prime CRT overhead keeps `M = 512` at `0.901x` and `0.787x` (honestly mapping the crossover regime) [pcc:unverified].

## 2. R3-L2 & Kedlaya Multi-Rung Live Coordinate-Only E2E HECDLP

### Multi-Rung Kedlaya `Jac(C_7)` E2E Ladder (`p in {23, 31, 41, 53}`)

| `p` | Kedlaya `#J(C_7)(F_p)` | Prime Subgroup `r` | `|FB_1|` | Verified `[d_hat] D_1 == D_2` | Total FPM (`BlockWiedemann-b4-D3`) |
|---:|---:|---:|---:|---:|---:|
| `23` | `4,212,521,840` | `52,656,523` | `13` | `true` | `6,381,402` |
| `31` | `41,447,964,029` | `24,510,919` | `22` | `true` | `8,541,519` |
| `41` | `268,627,007,344` | `482,767` | `27` | `true` | `14,963,843` |
| `53` | `1,296,614,859,400` | `44,887` | `29` | `true` | `56,426,854` |

### Head-to-Head at `p = 41, r = 482767` (`3` Seeds Each, `15/15` Verified)

| Pure-IC Arm | Median Total FPM | Median Relation FPM | Median LinAlg FPM |
|---|---:|---:|---:|
| `R2-L3-GrayCodeSieve` | `20,471,544` | `18,419,327` | `97,525` |
| `R2-L1-SplitEvenPadeSieve` | `26,189,854` | `24,075,505` | `94,919` |
| `R3-L2-FusedSplitEvenGraySieve` | `26,863,879` | `25,914,122` | `92,210` |
| `R2-L4-BoundedDcap-3` | `14,268,924` | `13,390,571` | `104,141` |
| `R3-L4-BlockWiedemann-b4-D3` | `14,815,319` | `13,390,571` | `111,330` |

At `p = 41`, fusing Gray-code stepping onto split-even Padé (`26,863,879` FPM) does not beat odd-model `R2-L3-GrayCodeSieve` (`20,471,544` FPM) because per-family even-model `u_ev` interpolation dominates evaluation savings at small `|FB|` (honest negative) [pcc:unverified].

## 3. R3-L3: Node-Anchored (`deg 7 -> deg 5`) `Phi_7` Plane-Pencil Sieve & Genuine Khuri–Makdisi `J(D'_7)` Arithmetic

| `p` | `R2` Diem FPM/Rel (`rels`) | `R3` Node-Anchored FPM/Rel (`deg 5` hits) | Speedup vs `R2` | Genuine `KmJacobian7` (`J(D'_7)`) |
|---:|---:|---:|---:|---:|
| `31` | `11,647.89` (`9`) | `228.00` (`6`) | `51.09x` | `false` (`M < 115`) |
| `47` | `35,581.80` (`5`) | `1,704.00` (`1`) | `20.88x` | `false` (`M < 115`) |
| `61` | `252,446.00` (`1`) | `0.00` (`0`) | `0.00x` | `false` (`M < 115`) |
| `89` | `86,179.29` (`7`) | `735.00` (`4`) | `117.25x` | `false` (`M < 115`) |
| `127` | `71,819.53` (`19`) | `376.00` (`12`) | `191.01x` | `true` (`dim V1=13, V2=32, V3=51`) |

Node-anchored line-pencil sieving slashes `Phi_7` relation cost by `20.88x` to `191.01x` (`228.00` FPM/rel at `p = 31`, `376.00` FPM/rel at `p = 127`), and `src/khuri_makdisi.rs` verifies genuine Khuri–Makdisi Jacobian arithmetic (`is_zero`, identity `[A + 0] == [A]`, inverse `[A + (-A)] == 0`, commutativity `[A + B] == [B + A]`) on `J(D'_7)(F_{127})` with zero fake gauge rows [pcc:unverified].

## 4. R3-L4: Block Wiedemann (`b = 4`) & Order-Free Multi-Target (`K in {1, 4, 16}`)

- **Block Wiedemann (`b = 4`) on real harvested `Jac(C_7)(F_{41})` `D_cap = 3` 2-core (`31` cols)**: cuts sequential `SpMV` passes by `3.72x` (`25` vs `93` passes; `90,172` vs `86,912` total LA FPM) with exact solution parity [pcc:unverified].
- **Order-Free (`r = None`) Multi-Target HECDLP on `Jac(C_7)(F_{17})`**:
  - `K = 1`: `1/1` verified, `44,450,379.00` FPM/target (`1.00x`) [pcc:unverified].
  - `K = 4`: `4/4` verified, `11,707,959.25` FPM/target (`3.80x` amortization) [pcc:unverified].
  - `K = 16`: `16/16` verified, `5,025,937.94` FPM/target (`8.84x` amortization) [pcc:unverified].

## 5. Controls & Reproducibility

- **Same-curve / same-target paired-seed A/A (`p = 41`, `3` seeds)**: `ratio_a_over_b = 1.1267` [pcc:unverified].
- **Negative controls**: `6/6` cleanly rejected [pcc:unverified].
- **Deterministic replay**: bitwise exact (`deterministic_replay_exact = true`) [pcc:unverified].
