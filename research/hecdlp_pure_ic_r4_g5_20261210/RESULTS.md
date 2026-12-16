# Round-4 Pure Index Calculus Results — Genus 5 (`g = 5`, `2026-12-10`)

All numbers below match `receipts/r4_genus5_campaign.json` verbatim (deterministic 0-byte replay verified; zero non-index-calculus algorithms; zero random or sequential group-walk steps; strictly ordinary non-special genus-5 curves with $\mathrm{Aut}(C_5) = \{\pm 1\}$, Cartier–Manin rank $5$, $j(h) \neq 0, 1728$, non-anomalous, MOV $k > 12$, $|\mathcal{B}|/\sqrt{r} \in [0.000116, 0.031423] < 0.50$) [pcc:unverified].

## 1. Disjoint Solve Accounting (`solve_accounting`)

| Ledger Bucket | Count | Scope |
|---|---:|---|
| `disjoint_known_order_solves` | `99` | `45` Suite 1 (`5` primes $\times$ `3` arms $\times$ `3` seeds) + `30` Suite 3 (`5` primes $\times$ `3` arms $\times$ `2` seeds) + `24` Suite 4 (`4` primes $\times$ `3` LA engines $\times$ `2` seeds) [pcc:unverified] |
| `disjoint_order_free_solves` | `318` | Suite 5 Order-Free (`r = None`): `3` primes ($p \in \{73, 131, 257\}$) $\times$ `2` seeds $\times$ $(1 + 4 + 16 + 32)$ targets [pcc:unverified] |
| `disjoint_control_solves` | `12` | Suite 6: `10` independent-seed paired A/A solves ($5$ pairs at $p = 257$) + `2` identical-seed deterministic replay solves [pcc:unverified] |
| `total_disjoint_dlp_solves` | `429` | `100%` (`429/429`) coordinate-only `[d_hat] D_1 == D_2` verified on $\mathrm{Jac}(C_5)(\mathbb{F}_p)$ with zero bucket overlap [pcc:unverified] |
| `non_dlp_benchmark_runs` | `48` | Suite 2: `12` `R4-L1a` Pellet–Stickelberger prefilter runs + `36` `R4-L1b` scaled NTT remainder-tree runs [pcc:unverified] |

## 2. Suite 1 — Ordinary Non-Special Multi-Rung Ladder (IC-vs-IC vs Frozen Round 3 `PR #7589`)

Mean costs over `3` seeds per arm (`45/45` verified solves) [pcc:unverified]:

| $p$ | $\#J(C_5)(\mathbb{F}_p)$ | Prime $r$ | $|\mathcal{B}|/\sqrt{r}$ | `Frozen-R3-FusedEvenGray-IC` ($b=1$) Total FPM | `Frozen-R3-BlockWiedemann4-IC` ($b=4$) Total FPM | `R4-L3+L4-BiGray-SGE-BW8-IC` Total FPM | R4 Speedup vs R3-$b1$ | R4 Speedup vs R3-$b4$ | R4 Rel Speedup | R4 LA Speedup vs $b1$ | R4 SpMV Speedup vs $b1$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `73` | `2270763920` | `28384549` | `0.006757` | `663,928.00` | `651,519.67` | `588,203.00` | `1.128740x` | `1.107644x` | `1.775815x` | `1.045271x` | `3.764706x` (`128.00 -> 34.00`) |
| `131` | `38510252056` | `2333389` | `0.031423` | `5,757,873.33` | `5,721,926.33` | `1,261,044.00` | `4.565958x` | `4.537452x` | `2.507725x` | `1.135837x` | `4.255319x` (`200.00 -> 47.00`) |
| `257` | `1132851216342` | `492972679` | `0.004369` | `5,647,358.00` | `5,503,631.67` | `2,475,501.33` | `2.281299x` | `2.223239x` | `2.183821x` | `1.007800x` | `8.795455x` (`387.00 -> 44.00`) |
| `509` | `33776933712848` | `2111058357053` | `0.000116` | `15,987,105.33` | `15,512,098.33` | `7,038,688.67` | `2.271319x` | `2.203834x` | `2.409040x` | `1.065872x` | `9.025532x` (`707.00 -> 78.33`) |
| `733` | `201554424007126` | `412013279` | `0.011430` | `16,269,437.33` | `15,403,973.00` | `10,019,250.00` | `1.623818x` | `1.537438x` | `2.465616x` | `1.008094x` | `8.713846x` (`944.00 -> 108.33`) |

- `R4-L3+L4-BiGray-SGE-BW8-IC` wins all `5/5` rungs against both frozen Round-3 champions (`1.128740x..4.565958x` vs R3-$b1$, `1.107644x..4.537452x` vs R3-$b4$), cutting relation-collection FPM by `1.775815x..2.507725x`, shrinking the active matrix by up to `21.204188%` (`254.67 -> 200.67` cols at $p = 509$), and executing live $b = 8$ delayed-reduction Block Wiedemann on all rungs $p \ge 257$ (saving up to `7,163,282.67` modular reductions per solve at $p = 733$) [pcc:unverified].

## 3. Suite 2 — Lead `R4-L1a` (Pellet–Stickelberger Prefilter) & Lead `R4-L1b` (Scaled NTT Crossover)

### Part A: `R4-L1a` Division-Free Pellet–Stickelberger (`0 finv`, `0 fmul` Integer Jacobi) + Addition-Chain Frobenius (`512` candidates/cell, `6,144/6,144` exact parity)

| $p$ | $\deg$ | Candidate Source | `(1^d)` Hits | Pellet Rejected | Reject % | `R4-L1a` FPM | `Frozen-R3-SingleGCD` FPM | Speedup vs R3 |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `257` | `3` | `uniform_monic_polys` | `80` | `256` | `50.000000%` | `27,231` | `63,346` | `2.326246x` |
| `257` | `4` | `uniform_monic_polys` | `21` | `262` | `51.171875%` | `57,480` | `103,747` | `1.804923x` |
| `257` | `5` | `mixed_random_jac_divisors` | `5` | `252` | `49.218750%` | `85,798` | `146,871` | `1.711823x` |
| `509` | `3` | `uniform_monic_polys` | `94` | `244` | `47.656250%` | `34,301` | `109,114` | `3.181073x` |
| `509` | `4` | `uniform_monic_polys` | `17` | `263` | `51.367188%` | `64,516` | `190,515` | `2.952988x` |
| `509` | `5` | `mixed_random_jac_divisors` | `0` | `246` | `48.046875%` | `100,505` | `282,835` | `2.814139x` |
| `733` | `3` | `uniform_monic_polys` | `75` | `272` | `53.125000%` | `32,256` | `108,885` | `3.375651x` |
| `733` | `4` | `uniform_monic_polys` | `25` | `222` | `43.359375%` | `75,414` | `187,739` | `2.489445x` |
| `733` | `5` | `mixed_random_jac_divisors` | `4` | `248` | `48.437500%` | `106,480` | `277,487` | `2.606001x` |
| `1009` | `3` | `uniform_monic_polys` | `82` | `253` | `49.414062%` | `35,746` | `108,709` | `3.041151x` |
| `1009` | `4` | `uniform_monic_polys` | `32` | `253` | `49.414062%` | `70,840` | `187,018` | `2.640006x` |
| `1009` | `5` | `mixed_random_jac_divisors` | `2` | `246` | `48.046875%` | `108,652` | `280,573` | `2.582309x` |

### Part B: `R4-L1b` Scaled 2-Prime / 3-Prime NTT + Cyclic Newton Remainder Tree (`100%` 4-way parity, `1 mul = 1 fmul`)

| $p$ | $|\mathcal{B}|$ | $M$ | Schoolbook Batch FPM | Karatsuba Batch FPM | Frozen-R3-NTT Batch FPM | R4-Scaled-NTT Batch FPM | R4 Batch vs SB | R4 Batch vs Kara | R4 Batch vs R3-NTT | R4 Total vs SB | R4 Total vs Kara |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2053` | `1024` | `256` | `2,159,872` | `2,099,996` | `4,983,472` | `2,122,963` | `1.017386x` | `0.989182x` | `2.347413x` | `1.136972x` | `0.965976x` |
| `2053` | `1024` | `512` | `5,954,372` | `4,494,188` | `10,233,889` | `4,513,655` | `1.319191x` | `0.995687x` | `2.267318x` | `1.363074x` | `0.983798x` |
| `2053` | `1024` | `1024` | `18,469,549` | `9,868,837` | `21,044,876` | `9,611,862` | `1.921537x` | `1.026735x` | `2.189469x` | `1.927648x` | `1.020217x` |
| `4099` | `2048` | `256` | `3,474,998` | `3,144,901` | `6,423,995` | `3,578,694` | `0.971024x` | `0.878785x` | `1.795067x` | `1.289471x` | `0.855562x` |
| `4099` | `2048` | `512` | `8,589,097` | `6,582,993` | `13,114,794` | `7,423,898` | `1.156952x` | `0.886730x` | `1.766564x` | `1.308511x` | `0.873681x` |
| `4099` | `2048` | `1024` | `23,734,781` | `14,046,020` | `26,814,096` | `15,432,095` | `1.538014x` | `0.910182x` | `1.737554x` | `1.596732x` | `0.902487x` |
| `8209` | `4096` | `256` | `6,097,846` | `5,871,337` | `8,593,118` | `5,747,961` | `1.060871x` | `1.021464x` | `1.494985x` | `1.851797x` | `0.964343x` |
| `8209` | `4096` | `512` | `13,837,120` | `9,718,460` | `16,299,782` | `10,513,476` | `1.316132x` | `0.924381x` | `1.550370x` | `1.765749x` | `0.905012x` |
| `8209` | `4096` | `1024` | `34,221,511` | `20,314,618` | `33,181,250` | `21,608,406` | `1.583713x` | `0.940126x` | `1.535571x` | `1.799217x` | `0.928424x` |

- `R4-Scaled-NTT` beats `Frozen-R3-NTT` across all `9/9` cells (`1.494985x..2.347413x`), beats Schoolbook in total FPM across all `9/9` cells (`1.136972x..1.927648x`), and crosses over Karatsuba at $|\mathcal{B}| = 1024, M = 1024$ (`1.026735x` batch, `1.020217x` total) and $|\mathcal{B}| = 4096, M = 256$ (`1.021464x` batch), while honestly reporting `0.878785x..0.995687x` batch ratios against Karatsuba on intermediate cells due to 3-prime CRT NTT butterfly charging (`1 mul = 1 fmul`) when $p^2 \cdot \deg \ge P_1 P_2$ triggers the 3rd NTT prime [pcc:unverified].

## 4. Suite 3 — Lead `R4-L2` 5-Nodal $\Phi_5$ Plane-Sextic Adjoint Conic ($\deg 3$) + Cubic Ladder

Mean costs over `2` seeds per prime (`30/30` verified solves across `3` arms $\times$ `5` primes, all with `5` rational ordinary nodes and $j(h) \neq 0, 1728$) [pcc:unverified]:

| $p$ | $(a, b)$ | Prime $r$ | Smooth Pts | `Frozen-R3-Phi5` Mean FPM | `R4-L2-Phi5` Mean FPM | `R4-Hyp` Mean FPM | R4-$\Phi_5$ Speedup vs R3-$\Phi_5$ | R4-$\Phi_5$ / R4-Hyp Ratio | 4-Node Conic $\deg 3$ Rels | 5-Node Adjoint Cubic Rels | SGE `orig -> core` ($b$) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `257` | `(27, 18)` | `30738901` | `241` | `6,726,103.00` | `5,151,677.00` | `2,220,903.50` | `1.305614x` | `2.319631x` | `88` | `386` | `249 -> 162` (`b=8`) |
| `509` | `(305, 146)` | `1053142514551` | `494` | `17,348,962.50` | `12,840,607.50` | `7,432,249.00` | `1.351101x` | `1.727688x` | `172` | `738` | `499 -> 310` (`b=8`) |
| `733` | `(252, 617)` | `989140063` | `752` | `32,380,879.00` | `24,716,859.00` | `11,152,280.50` | `1.310073x` | `2.216305x` | `310` | `994` | `757 -> 460` (`b=8`) |
| `853` | `(692, 406)` | `834827479` | `860` | `40,986,215.50` | `31,035,116.00` | `14,951,631.50` | `1.320640x` | `2.075701x` | `360` | `1,122` | `868 -> 513` (`b=8`) |
| `997` | `(947, 309)` | `185796866791` | `969` | `52,036,481.00` | `40,451,105.50` | `18,236,780.50` | `1.286404x` | `2.218106x` | `394` | `1,292` | `975 -> 585` (`b=8`) |

- Unlocks $p = 257 < 509$ (below Round 3's $p = 509$ floor), audits `636` pointed $\deg 3$ Cremona resultant residuals via `pellet_disc_jacobi` (`324` rejected early, `50.94%`), shrinks the $\Phi_5$ relation matrix by `34.94%..40.90%` (`975 -> 585` at $p = 997$), beats `Frozen-R3-Phi5` on all `5/5` primes (`1.286404x..1.351101x`), and closes Round 3's `3.05x` hyperelliptic ratio down to `1.727688x..2.319631x` [pcc:unverified].

## 5. Suite 4 — 3-Way Identical-Matrix LA Head-to-Head (`Scalar b=1` vs `Block b=4 D_cap` vs `SGE + Delayed BW b=8`)

Mean over `2` seeds per prime (`24/24` verified solves on identical raw $\mathrm{Jac}(C_5)$ matrices) [pcc:unverified]:

| $p$ | `D_cap` Cols | `SGE` Cols (Shrink vs `D_cap`) | $b$ Used | SpMV Passes (`b1` / `b4` / `SGE+b8`) | SpMV Speedup vs `b1` / `b4` | LA FPM (`b1` / `b4` / `SGE+b8`) | LA Speedup vs `b1` / `b4` | Mod Reductions Saved |
|---:|---:|---|---:|---|---|---|---:|---:|
| `131` | `66.00` | `58.50` (`11.363636%`) | `4` | `200.00` / `52.00` / `46.50` | `4.301075x` / `1.118280x` | `580,901.00` / `541,450.00` / `506,972.00` | `1.145825x` / `1.068008x` | `422,474.00` |
| `257` | `131.00` | `112.00` (`14.503817%`) | `8` | `395.00` / `101.00` / `45.00` | `8.777778x` / `2.244444x` | `1,820,497.00` / `1,682,473.00` / `1,812,182.50` | `1.004588x` / `0.928424x` | `1,439,109.00` |
| `509` | `237.00` | `203.00` (`14.345992%`) | `8` | `713.00` / `180.50` / `79.00` | `9.025316x` / `2.284810x` | `5,410,080.00` / `4,952,941.00` / `5,147,782.00` | `1.050954x` / `0.962150x` | `4,005,236.00` |
| `733` | `318.50` | `276.00` (`13.343799%`) | `8` | `957.50` / `241.50` / `106.50` | `8.990610x` / `2.267606x` | `9,469,729.50` / `8,634,178.00` / `8,986,890.50` | `1.053727x` / `0.960753x` | `6,919,241.00` |

## 6. Suite 5 — Lead `R4-L4` Order-Free (`r = None`) Unimodular-SGE Multi-Target ($K \in \{1, 4, 16, 32\}$)

`318/318` targets verified with `100%` exact prime order $r$ recovery from integer `0LP` relations (`2` seeds/cell) [pcc:unverified]:

| $p$ | True Recovered $r$ | Active FB $\to$ Unimodular SGE Core (Shrink) | Mean Cold FPM | $K=1$ Amortized FPM/Target | $K=4$ Amortized FPM/Target | $K=16$ Amortized FPM/Target | $K=32$ Amortized FPM/Target | Max Amortization Speedup |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `73` | `28384549` | `40.00 -> 30.50` (`23.750000%`) | `587,081.00` | `611,183.00` | `433,377.13` (`1.410280x`) | `298,823.06` (`2.045301x`) | `290,780.73` (`2.101869x`) | `2.101869x` |
| `131` | `2333389` | `65.00 -> 44.00` (`32.307692%`) | `1,352,070.00` | `1,697,591.00` | `492,905.50` (`3.444050x`) | `369,782.41` (`4.590784x`) | `298,988.63` (`5.677778x`) | `5.677778x` |
| `257` | `492972679` | `97.00 -> 66.50` (`31.443299%`) | `3,340,701.50` | `3,540,000.50` | `1,120,566.00` (`3.159118x`) | `488,464.81` (`7.247197x`) | `551,725.39` (`6.416236x`) | `7.247197x` |

## 7. Suite 6 — Scientific Controls

- **Independent-Seed Paired A/A Control ($p = 257$, `5` pairs = `10` disjoint solves)**: `aa_mean_fpm_ratio = 0.992144` [pcc:unverified].
- **Identical-Seed Deterministic Replay ($p = 257$, `2` disjoint solves)**: `identical_seed_exact_replay = true`, exact telemetry match at `2,093,079` FPM [pcc:unverified].
- **Negative & Special-Curve Controls (`10/10` rejected)**: Rejects $j = 0$ ($a = 0$), $j = 1728$ ($b = 0$), isotrivial $y^2 = x^{11} + 1$, odd-symmetric $f_{11}(-x) = -f_{11}(x)$, singular $(x-1)^2 \mid f_{11}(x)$, anomalous $r = p$, low-MOV $r = 5$, composite $r = 21$, wrong prime $r = 1009$, and identity generator $D_1 = 0$ [pcc:unverified].
