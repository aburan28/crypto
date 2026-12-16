# Results: Round-4 Pure Index Calculus Frontier at Genus 3 (`g = 3`)

- **Campaign Receipt**: `research/hecdlp_pure_ic_r4_g3_20261210/receipts/r4_genus3_campaign.json` (`38,673` bytes, `0`-byte bitwise `--out` replay diff) [pcc:unverified]
- **Verification Gates**: `14/14` `cargo test --release` pass, `0` `cargo clippy --all-targets -- -D warnings` findings, `rustfmt --edition 2021 --check` clean, `0` non-IC `grep` matches across `src/`, and `0` `tools/pcc/pcc.py lint-prose` findings [pcc:unverified].
- **Prior Art & KB Citations**: `source:2d3669196affd19d5c651097061df1a6`, `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, Round-1 PR `#6925`, Round-2 PR `#7417`, Round-3 PR `#7587`.

---

## 1. Disjoint Solve Accounting (`solve_accounting`)

All coordinate-only $[\hat d] D_1 = D_2$ discrete-logarithm recoveries are partitioned with zero overlap in `receipts/r4_genus3_campaign.json` [pcc:unverified]:

| Ledger Key | Count | Breakdown |
|---|---:|---|
| `disjoint_known_order_solves` | `162` | `126` primary 6-rung hyperelliptic solves (`7` arms $\times$ `6` primes $\times$ `3` seeds) + `36` live coordinate-only `QuarticJacobian3` (`Jac(Q_4)(F_p)`) solves (`3` arms $\times$ `4` primes $\times$ `3` seeds) [pcc:unverified] |
| `disjoint_order_free_solves` | `318` | `3` primes ($p \in \{127, 257, 521\}$) $\times$ `2` seeds $\times$ $(1 + 4 + 16 + 32) = 53$ targets (`24/24` exact subgroup orders certified with `r = None`) [pcc:unverified] |
| `disjoint_control_solves` | `8` | `6` paired independent-seed A/A solves (`3` instances at $p = 257$) + `2` identical-seed bitwise replay solves [pcc:unverified] |
| `total_disjoint_dlp_solves` | **`488`** | **`488/488` (`100%`) verified coordinate-only $[\hat d] D_1 = D_2$ solves with `0` walk group ops in Round-4 solvers** [pcc:unverified] |
| `non_dlp_benchmark_runs` | `13` | `4` `R4-L1a` Pellet–Stickelberger prefilter sweeps + `9` `R4-L1b` scaled NTT remainder-tree crossover cells [pcc:unverified] |

---

## 2. Primary 6-Rung Hyperelliptic Pure-IC Ladder (`p = 127..4099`, `126/126` Verified)

All `18` paired instances (`3` seeds per prime across $p \in \{127, 257, 521, 1031, 2053, 4099\}$, up to $\mean \log_2 r = 32.594$) are general ordinary asymmetric monic septics ($\operatorname{Aut}(C_3) = \{\pm 1\}$, Cartier–Manin $p$-rank $3$, $\#J \neq p^3$, $r \neq p$, MOV $k > 12$, $|\mathcal{B}|/\sqrt{r} \in [0.00358, 0.05587] < 0.50$) [pcc:unverified].

### 2.1 Mean Total Cold FPM (`fmul + fsqr + 10*finv`) Across All 7 Arms

| Prime $p$ | $\mean \log_2 r$ | `Frozen-R3-OddGray-GTTD` | `Frozen-R3-SplitEven-GTTD` | `Frozen-R3-BW-b4-GTTD` | `R4-L3a-BiGraySplitEven-GTTD` | `R4-L3b-OddGray-SGE-Scalar` | `R4-L4a-OddGray-SGE-BW-b8` | `R4-L4b-BiGray-SGE-BW-b8` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `127` | `18.755` | `56,395.67` | `81,220.00` | `107,900.00` | `40,337.33` | **`34,388.67`** | `35,357.00` | `38,188.33` |
| `257` | `19.364` | `81,512.33` | `122,457.67` | `175,914.00` | `69,284.67` | **`46,436.33`** | `54,722.00` | `62,251.67` |
| `521` | `22.673` | `143,530.33` | `240,868.33` | `327,018.00` | `127,404.67` | **`104,564.00`** | `114,684.00` | `129,130.00` |
| `1031` | `26.283` | **`252,216.67`** | `430,201.00` | `618,563.33` | `272,250.33` | `280,288.67` | `390,914.00` | `374,604.33` |
| `2053` | `30.267` | **`588,676.33`** | `893,111.33` | `1,419,564.33` | `621,442.67` | `602,930.33` | `842,184.33` | `906,605.67` |
| `4099` | `32.594` | `1,463,293.67` | `1,947,458.67` | `3,420,086.00` | `1,399,113.33` | **`1,318,366.67`** | `2,003,206.33` | `2,054,722.67` |

### 2.2 SGE Compression, Delayed-Reduction `b = 8` / `b = 4` Block Wiedemann Telemetry, & Stage Breakdown at `p = 4099`

| Arm (`p = 4099`) | Setup FPM | Rel/Split FPM | 0-Walk Descent FPM | LA FPM | Verify FPM | SGE `orig -> core` (`drop %`) | BW Width $b$ | Seq `SpMV` Passes | Mod Reds (`delayed / naive`) | Core `nnz` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Frozen-R3-OddGrayCodeSieve-GTTD` | `5,698.33` | `124,495.33` | `31,083.67` | `1,263,345.67` | `38,670.67` | `258.00 -> 258.00` (`0.00%`) | `1` | `516.00` | `0 / 0` | `9,122.33` |
| `Frozen-R3-SplitEvenGraySieve-GTTD` | `9,181.67` | `561,282.33` | `84,497.67` | `1,253,784.33` | `38,712.67` | `259.00 -> 259.00` (`0.00%`) | `1` | `518.00` | `0 / 0` | `11,018.33` |
| `Frozen-R3-BlockWiedemann-b4-GTTD` | `5,698.33` | `124,495.33` | `31,083.67` | `3,220,138.00` | `38,670.67` | `258.00 -> 258.00` (`0.00%`) | `4` | `516.00` | `0 / 0` | `9,122.33` |
| `R4-L3a-BiGraySplitEven-GTTD` | `8,589.33` | `186,263.33` | `22,584.67` | `1,156,066.33` | `25,609.67` | `257.67 -> 257.67` (`0.00%`) | `1` | `515.33` | `0 / 0` | `6,538.00` |
| `R4-L3b-OddGray-MarkowitzSGE-Scalar` | `5,698.33` | `125,205.67` | `23,623.33` | **`1,138,229.67`** | `25,609.67` | `258.00 -> 191.33` (`25.84%`) | `1` | `765.33` | `0 / 0` | `9,992.00` |
| `R4-L4a-OddGray-SGE-BlockWiedemann-b8` | `5,698.33` | `125,205.67` | `23,623.33` | `1,823,069.33` | `25,609.67` | `258.00 -> 191.33` (`25.84%`) | `8` | **`75.00`** | **`83,569.67 / 4,081,674.67`** | `9,992.00` |
| `R4-L4b-BiGraySplitEven-SGE-BW-b8` | `8,589.33` | `186,263.33` | `22,584.67` | `1,811,675.67` | `25,609.67` | `258.00 -> 189.00` (`26.74%`) | `8` | **`74.00`** | **`81,459.00 / 3,960,890.00`** | `9,587.33` |

### 2.3 Fitted Power-Law Scaling Slopes (`FPM ~ C * p^beta`) & Key Primary Takeaways

| Arm | $\beta_{\mathrm{total}}$ | $R^2_{\mathrm{total}}$ | $\beta_{\mathrm{LA}}$ | $R^2_{\mathrm{LA}}$ |
|---|---:|---:|---:|---:|
| `Frozen-R3-OddGrayCodeSieve-GTTD` | `0.9370` | `0.97485` | `1.2002` | `0.99399` |
| `Frozen-R3-SplitEvenGraySieve-GTTD` | `0.9230` | `0.99128` | `1.1686` | `0.99938` |
| `Frozen-R3-BlockWiedemann-b4-GTTD` | `0.9951` | `0.98773` | `1.0963` | `0.99414` |
| `R4-L3a-BiGraySplitEven-GTTD` | `1.0318` | `0.99214` | `1.2363` | `0.99839` |
| `R4-L3b-OddGray-MarkowitzSGE-Scalar` | `1.1072` | `0.98481` | `1.3514` | `0.98507` |
| `R4-L4a-OddGray-SGE-BlockWiedemann-b8` | `1.2184` | `0.98488` | `1.4508` | `0.98889` |
| `R4-L4b-BiGraySplitEven-SGE-BW-b8` | `1.1944` | `0.98895` | `1.4580` | `0.99398` |

- **2D Bi-Gray Split-Even Sieve (`R4-L3a`)**: Hoisted 8-anchor $(X_c - X_a)^{-1}$ windows + zero-`fmul` sign-cube flips + Pellet degree-2 Jacobi prefiltering cut split-even relation-harvest FPM by **`2.435x..3.013x`** (`561,282.33 -> 186,263.33` at $p = 4099$) and beat `Frozen-R3-SplitEvenGraySieve-GTTD` end-to-end on **`6/6` primes (`1.392x..2.014x`)**, while also overtaking `Frozen-R3-OddGrayCodeSieve-GTTD` on **`4/6` primes** ($p \in \{127, 257, 521, 4099\}$, `1,399,113.33` vs `1,463,293.67` at $p = 4099$, **`1.046x`**) [pcc:unverified].
- **Markowitz SGE + CSR Delayed-Reduction Scalar (`R4-L3b`)**: Unimodular $\pm 1$ Markowitz SGE shrinks active columns by **`25.84%..55.56%`** across $p = 127..4099$, achieving the **lowest total cold FPM at $p \in \{127, 257, 521, 4099\}$** (`1,318,366.67` FPM at $p = 4099$, **`1.110x` faster than `Frozen-R3-OddGrayCodeSieve-GTTD`** and **`2.594x` faster than `Frozen-R3-BlockWiedemann-b4-GTTD`**; **`1.473x` faster under addition-weighted `FPM_add015`** `2,175,386.27` vs `2,986,154.17`) [pcc:unverified].
- **CSR Row-Wise Delayed-Reduction `b = 8` / `b = 4` Block Wiedemann (`R4-L4a`, `R4-L4b`)**: Beats `Frozen-R3-BlockWiedemann-b4-GTTD` on **`6/6` primes (`1.582x..3.214x`**, `3,420,086.00 -> 2,003,206.33` = **`1.707x`** at $p = 4099$), beats `Frozen-R3-OddGrayCodeSieve-GTTD` on $p \in \{127, 257, 521\}$ (**`1.252x..1.595x`**), cuts sequential `SpMV` passes by **`6.88x..7.00x`** at $p = 4099$ (`516 -> 75`, `518 -> 74`) and **`7.68x..8.08x`** at $p = 1031$ (`207.33 -> 27.00`, `210.00 -> 26.00`), and reduces modular reductions by **`48.62x..48.84x`** at $p = 4099$ (`4,081,674.67 -> 83,569.67`) via `U256Acc` / `u128` row-wise accumulation; on single-target $K = 1$ sequential `fmul` accounting at $p \ge 1031$, $16\times 16$ Beckermann–Labahn Matrix-BM polynomial updates leave `R4-L4a` `1.519x` above `B = 1` `R4-L3b` at $p = 4099$ (`2,003,206.33` vs `1,318,366.67`) while shining in wall-clock throughput and multi-target amortization [pcc:unverified].

---

## 3. Lead R4-L2: Live Coordinate-Only Smooth Plane-Quartic `QuarticJacobian3` (`Jac(Q_4)(F_p)`) DLP Ladder (`36/36` Verified)

Closing Round 3's #1 open gap (`PR #7587`), `src/quartic_jac.rs` and `src/quartic_ic.rs` implement 100% genuine zero-dependency Khuri–Makdisi Jacobian arithmetic on ordinary non-hyperelliptic smooth plane quartics $Q_4/\mathbb{F}_p$ ($D_0 = 2K$, $\dim(V_1, V_2, V_3) = (6, 14, 22)$ at `41` distinct affine points, exact $3\times 3$ Hasse–Witt matrix $W$ verifying $\operatorname{tr}(W) \equiv (p+1) - N_1 \pmod p$ and $\det W \not\equiv 0 \pmod p$, $\operatorname{Aut}(Q_4) = \{\mathrm{id}\}$), Unimodular-SGE 60-bit CRT subgroup-order certification, zero-walk 2D-pencil target descent on $H^0(2D_0 - D_Q)$, and live $[\hat d] D_1 = D_2$ verification (`3` seeds/rung, `3` arms = `36/36` live solves) [pcc:unverified]:

| Prime $p$ | $\mean \log_2 r$ | $|\mathcal{B}|$ (`LP known`) | SGE Core | `R3-Diem-Live` Rel FPM | `R3-Diem-Live` Total FPM | `R4-L2a` Setup FPM | `R4-L2a` Rel FPM | `R4-L2a` LA FPM | `R4-L2a` 0-Walk Descent | `R4-L2a` Verify FPM | `R4-L2a` Total FPM | `R4-L2b` Conic Total FPM | Rel Speedup (`R4-L2a / R3`) | Matched Hyp `R4-L4a` Total FPM |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `73` | `13.434` | `23.00` (`48.33`) | `16.00` | `52,543.00` | `3,858,448.33` | `5,937.67` | `26,678.67` | `16,979.67` | `12,585.00` | `3,759,498.00` | **`3,821,679.00`** | `3,828,486.67` | **`1.969x`** | — |
| `127` | `19.573` | `30.00` (`98.33`) | `16.00` | `93,638.00` | `5,588,210.67` | `10,948.33` | `49,724.67` | `16,382.33` | `22,764.00` | `5,448,016.33` | **`5,547,835.67`** | `5,557,292.67` | **`1.883x`** | `35,357.00` |
| `257` | `17.026` | `42.00` (`206.67`) | `27.67` | `156,628.00` | `4,988,060.67` | `14,407.67` | `96,561.67` | `45,463.67` | `44,332.00` | `4,749,344.33` | **`4,950,109.33`** | `4,966,958.00` | **`1.622x`** | `54,722.00` |
| `521` | `22.176` | `60.00` (`424.00`) | `43.67` | `268,503.67` | `6,545,940.67` | `25,390.00` | `158,434.00` | `111,388.00` | `86,433.67` | `6,112,215.00` | **`6,493,860.67`** | `6,517,431.67` | **`1.695x`** | `114,684.00` |

- **Pointed-Line `deg 4 -> deg 3` Pencil (`R4-L2a`) vs Diem `2LP` (`Frozen-R3-PlaneQuartic-Diem2LP-LiveDLP`)**: Cuts plane-quartic relation-harvest FPM by **`1.622x..1.969x`** across **`4/4` primes** ($\beta_{\mathrm{rel}} = 0.9058$, $R^2 = 0.99006$) and achieves lower total live-DLP FPM on **`4/4` primes** (`1.007x..1.010x`, $\beta_{\mathrm{tot}} = 0.2182$ dominated by Khuri–Makdisi scalar-multiplication verification); `R4-L2b` 3-anchor+tangent conic supplement adds `0.33` conic relations only when needed at tiny $p = 73$ and `0.00` at $p \ge 127$ where pointed-line fibers already saturate rank [pcc:unverified].
- **Definitive Answer to Round 3's Open Plane-Quartic vs Hyperelliptic DLP Question**: Once genuine coordinate-only `[r]D_1 == 0` and `[d_hat]D_1 == D_2` verification in `QuarticJacobian3` (`22 x 41` Riemann–Roch linear algebra per group operation) and zero-walk 2D-pencil target descent (`12,585.00..86,433.67` FPM) are included, end-to-end plane-quartic IC at $p \in \{127, 257, 521\}$ costs `4.95M..6.49M` FPM (`94.1%` in Khuri–Makdisi verification; `381,645.67` FPM pre-verify solve cost at $p = 521$) versus `35,357.00..114,684.00` total FPM (`21,457.33..96,784.33` pre-verify) on Mumford hyperelliptic `R4-L4a`, leaving hyperelliptic IC **`56.62x..156.91x` faster end-to-end** (`3.94x` faster pre-verify at $p = 521$) in this small-$p$ regime while confirming $Q_4$'s flatter non-verify relation scaling ($\beta_{\mathrm{rel}} = 0.9058$) [pcc:unverified].

---

## 4. Lead R4-L1: Pellet–Stickelberger Discriminant-Parity Oracle & Scaled NTT Remainder-Tree Crossover

### 4.1 `R4-L1a` Pellet–Stickelberger Degree-3 Prefilter (`4,000/4,000` Classification Parity)

| Prime $p$ | Candidates | Parity Matches | Complete `(1,1,1)` Splits | Pellet Jacobi Kills | Pellet Early-Reject Rate | `R4-L1a` AddChain FPM/cand | `R4-L1a` Pellet-ZeroCZ FPM/cand | `Frozen-R3` ZeroCZ FPM/cand | Speedup (`Pellet-ZeroCZ / R3`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1031` | `1000` | `1000` | `176` | `472` | `47.20%` | `94.18` | **`31.34`** | `34.34` | **`1.096x`** |
| `2053` | `1000` | `1000` | `170` | `497` | `49.70%` | `92.03` | **`23.08`** | `26.08` | **`1.130x`** |
| `4099` | `1000` | `1000` | `149` | `490` | `49.00%` | `94.14` | **`19.44`** | `22.44` | **`1.154x`** |
| `16381` | `1000` | `1000` | `167` | `499` | `49.90%` | `118.52` | **`24.17`** | `27.17` | **`1.124x`** |

### 4.2 `R4-L1b` Scaled Multi-Prime NTT + Newton-Reciprocal Remainder-Tree Sweep (`5,376/5,376` 3-Way Parity, Honest `1 mul = 1 fmul`)

| Prime $p$ | $|\mathcal{B}|$ | Batch $M$ | 3-Way Parity | `R4-NTT` Setup FPM | `R2-Karatsuba` Setup FPM | `R4-NTT` FPM/cand | `R2-Karatsuba` FPM/cand | `R4-L1a` Pellet-ZeroCZ FPM/cand | `R4-NTT` Speedup vs `R2-Karatsuba` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `16381` | `1024` | `256` | `256/256` | `229,304` | `177,200` | `4,788.43` | `4,167.43` | `197.27` | `0.870x` |
| `16381` | `1024` | `512` | `512/512` | `229,304` | `177,184` | `4,945.15` | `4,375.24` | `197.00` | `0.885x` |
| `16381` | `1024` | `1024` | `1024/1024` | `229,304` | `177,216` | `5,112.64` | `4,685.84` | `201.19` | `0.917x` |
| `32771` | `2048` | `256` | `256/256` | `628,222` | `539,120` | `7,430.84` | `7,204.17` | `224.53` | `0.969x` |
| `32771` | `2048` | `512` | `512/512` | `628,222` | `539,136` | `6,755.15` | `6,435.19` | `219.86` | `0.953x` |
| `32771` | `2048` | `1024` | `1024/1024` | `628,222` | `539,120` | `6,922.78` | `6,745.86` | `232.49` | `0.974x` |
| `65537` | `4096` | `256` | `256/256` | **`1,618,708`** | `1,634,304` | **`11,050.79`** | `15,009.74` | `254.32` | **`1.358x`** |
| `65537` | `4096` | `512` | `512/512` | **`1,618,708`** | `1,634,288` | **`9,574.43`** | `10,931.43` | `253.56` | **`1.142x`** |
| `65537` | `4096` | `1024` | `1024/1024` | **`1,618,699`** | `1,634,263` | **`8,887.21`** | `9,793.67` | `254.00` | **`1.102x`** |

- Under honest auxiliary-prime charging (`1 mul = 1 fmul` across $P_1, P_2, P_3$ and Garner CRT), 2-/3-prime NTT + cyclic Bernstein–Harvey Newton-reciprocal remainder trees narrow the gap from `0.870x..0.917x` at $|\mathcal{B}| = 1024$ (`p = 16381`) to `0.953x..0.974x` at $|\mathcal{B}| = 2048$ (`p = 32771`), and **cross cleanly ahead of single-prime Karatsuba across all `3/3` batch sizes at $|\mathcal{B}| = 4096, p = 65537$ (`1.102x..1.358x`, including lower cold tree setup `1,618,708` vs `1,634,304`)**, while `R4-L1a` per-candidate Pellet-ZeroCZ (`197.00..254.32 FPM/cand`) remains `~35x..43x` cheaper for degree-3 cubics [pcc:unverified].

---

## 5. Lead R4-L4c: Unimodular-SGE Order-Free (`r = None`) Multi-Target Ladder (`318/318` Targets Verified)

Across $p \in \{127, 257, 521\}$, $K \in \{1, 4, 16, 32\}$, `2` seeds/cell (`c_base = 0.8`), `solve_r4_order_free_multi_target` compresses the exact $\mathbb{Z}$-relation lattice ONCE via unimodular $\pm 1$ Markowitz SGE (`21.43%..26.92%` column drop), recovers `24/24` exact subgroup orders via 60-bit CRT Wiedemann (`2.00..5.50` primes), runs ONE delayed-reduction Block Wiedemann full-vector solve + reverse backsubstitution (`3.000x..4.714x` fewer sequential `SpMV` passes), and descends all $K$ targets with **zero group-walk steps** [pcc:unverified]:

| Prime $p$ | Targets $K$ | Exact Orders | Targets Verified | CRT Primes | $\mathbb{Z}$-SGE `orig -> core` (`drop %`) | BW Seq Passes (`vs scalar`) | Rel FPM | CRT Order FPM | Kernel BW FPM | 0-Walk Descent FPM | Total FPM | **FPM / Target** | **Amortization vs $K=1$** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `127` | `1` | `2/2` | `2/2` | `2.00` | `21.00 -> 16.50` (`21.43%`) | `14.00` (`3.000x`) | `6,800.00` | `132,900.00` | `12,118.00` | `1,222.50` | `159,529.50` | `159,529.50` | `1.000x` |
| `127` | `4` | `2/2` | `8/8` | `2.00` | `21.00 -> 16.50` (`21.43%`) | `14.00` (`3.000x`) | `6,800.00` | `108,481.00` | `12,038.00` | `3,013.00` | `157,561.00` | `39,390.25` | `4.050x` |
| `127` | `16` | `2/2` | `32/32` | `2.00` | `21.00 -> 16.50` (`21.43%`) | `14.00` (`3.000x`) | `6,800.00` | `110,882.00` | `13,264.50` | `12,462.00` | `253,933.00` | `15,870.81` | `10.052x` |
| `127` | `32` | `2/2` | `64/64` | `2.00` | `21.00 -> 16.50` (`21.43%`) | `14.00` (`3.000x`) | `6,800.00` | `104,604.00` | `12,729.50` | `20,276.50` | `360,339.00` | **`11,260.59`** | **`14.167x`** |
| `257` | `1` | `2/2` | `2/2` | `3.00` | `33.00 -> 25.00` (`24.24%`) | `14.00` (`4.714x`) | `10,138.00` | `294,714.50` | `18,648.50` | `2,499.50` | `332,490.00` | `332,490.00` | `1.000x` |
| `257` | `4` | `2/2` | `8/8` | `3.00` | `33.00 -> 25.00` (`24.24%`) | `14.00` (`4.714x`) | `10,138.00` | `275,938.50` | `18,686.50` | `6,195.50` | `338,249.50` | `84,562.38` | `3.932x` |
| `257` | `16` | `2/2` | `32/32` | `3.00` | `33.00 -> 25.00` (`24.24%`) | `14.00` (`4.714x`) | `10,138.00` | `262,135.00` | `17,651.50` | `21,003.50` | `418,151.00` | `26,134.44` | `12.722x` |
| `257` | `32` | `2/2` | `64/64` | `3.00` | `33.00 -> 25.00` (`24.24%`) | `14.00` (`4.714x`) | `10,138.00` | `254,846.50` | `18,659.50` | `40,542.50` | `537,728.50` | **`16,804.02`** | **`19.786x`** |
| `521` | `1` | `2/2` | `2/2` | `5.50` | `52.00 -> 38.00` (`26.92%`) | `24.50` (`4.245x`) | `19,016.50` | `823,436.00` | `59,203.00` | `4,275.00` | `914,764.00` | `914,764.00` | `1.000x` |
| `521` | `4` | `2/2` | `8/8` | `5.50` | `52.00 -> 38.00` (`26.92%`) | `24.50` (`4.245x`) | `19,016.50` | `789,672.00` | `58,209.50` | `10,759.50` | `910,405.00` | `227,601.25` | `4.019x` |
| `521` | `16` | `2/2` | `32/32` | `5.50` | `52.00 -> 38.00` (`26.92%`) | `24.50` (`4.245x`) | `19,016.50` | `803,986.00` | `57,751.00` | `36,527.50` | `1,046,082.50` | `65,380.16` | `13.991x` |
| `521` | `32` | `2/2` | `64/64` | `5.50` | `52.00 -> 38.00` (`26.92%`) | `24.50` (`4.245x`) | `19,016.50` | `804,623.50` | `56,399.50` | `71,204.00` | `1,213,942.00` | **`37,935.69`** | **`24.114x`** |

- At $p = 521, K = 32$, order-free (`r = None`) amortized cost drops to **`37,935.69 FPM/target`** (`2,225.12 FPM/target` zero-walk descent), which is **`3.784x` below known-order single-target `Frozen-R3-OddGrayCodeSieve-GTTD` (`143,530.33`)**, **`2.756x` below known-order single-target `R4-L3b` (`104,564.00`)**, and improves on Round 3's $K = 16$ order-free mark (`71,330 FPM/target` in `PR #7587`) by **`1.880x`** (`65,380.16` at $K = 16$, `37,935.69` at $K = 32$) [pcc:unverified].

---

## 6. Controls & Hygiene Audit

- **Programmatic Curve-Eligibility Rejections (`11/11` passed)**: Rejects singular $\Delta = 0$, $j = 0$, $j = 1728$, supersingular $t \equiv 0 \pmod p$, anomalous $\#E = p$, low-MOV-embedding elliptic curves, isotrivial $y^2 = x^7 + a$, $y^2 = x^7 + a x$, singular septics, singular plane quartics, and high-automorphism Fermat/bielliptic quartics [pcc:unverified].
- **Independent-Seed Paired A/A Control (`3` paired instances at $p = 257$, `6` disjoint solves)**: `aa_independent_seed_mean_ratio = 0.976319` (`aa_independent_seed_rel_diff = 0.023681`, `2.37%` independent-seed noise floor) [pcc:unverified].
- **Negative Controls (`4/4` rejected)**: Identity generator $D_1 = 0$, invalid off-curve divisor $u \nmid f_7 - v^2$, wrong subgroup order $[r_{\mathrm{bad}}] D_1 \neq 0$, and mismatched challenge $D_2$ out of $\langle D_1 \rangle$ are all rejected with `verified == false` [pcc:unverified].
- **Deterministic Replay (`2` disjoint solves + `--out` JSON check)**: Identical seeds produce bitwise-identical `OpCount` and a `0`-byte `diff -u` on `receipts/r4_genus3_campaign.json` [pcc:unverified].
