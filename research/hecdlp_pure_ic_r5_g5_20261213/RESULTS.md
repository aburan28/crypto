# Round-5 Pure Index Calculus Results — Genus 5 (`g = 5`, `2026-12-13`)

All numbers below match `receipts/r5_genus5_campaign.json` verbatim (`0`-byte bitwise `--out` replay verified in `12.3s`, `16/16` release unit tests pass, `0` clippy warnings, `0` non-IC grep hits, zero group-walk steps, strictly ordinary non-special genus-5 curves with $\mathrm{Aut}(C_5) = \{\pm 1\}$, Cartier–Manin rank $5$, $j(h) \neq 0, 1728$, non-anomalous, MOV $k > 12$, $|\mathcal{B}|/\sqrt{r} \in [0.000163, 0.031423] < 0.50$) [pcc:unverified]. Prior-art provenance: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, and frozen baselines `PR #6927`, `PR #7419`, `PR #7589`, `PR #8104`.

## 1. Disjoint Solve Accounting (`solve_accounting`)

| Ledger Bucket | Count | Scope |
|---|---:|---|
| `disjoint_known_order_solves` | `57` | `20` Suite 1 (`6` primes $\times$ `2` arms) + `21` Suite 2 (`5` primes $\times$ `3` arms) + `16` Suite 3 (`4` primes $\times$ `4` LA engines) [pcc:unverified] |
| `disjoint_order_free_solves` | `159` | Suite 4 Order-Free (`r = None`): `3` primes ($p \in \{73, 131, 257\}$) $\times$ $(1 + 4 + 16 + 32)$ verified targets [pcc:unverified] |
| `disjoint_control_solves` | `8` | Suite 5: `6` paired independent-seed A/A solves (`3` pairs at $p = 257$) + `2` identical-seed deterministic replay solves ($p = 131$) [pcc:unverified] |
| `total_disjoint_dlp_solves` | `224` | `100%` (`224/224`) coordinate-only `[d_hat] D_1 == D_2` verified on $\mathrm{Jac}(C_5)(\mathbb{F}_p)$ with zero bucket overlap [pcc:unverified] |
| `non_dlp_benchmark_runs` | `8` | Suite 5: `4` `SignSplitCsr` bit-exact SpMV parity benchmarks + `4` Pellet–Stickelberger mixed-divisor oracle benchmarks [pcc:unverified] |

## 2. Suite 1 — 6-Rung Hyperelliptic `Jac(C_5)` Scaling Ladder (`p = 73..997`)

Comparison of `Frozen-R4-BiGray-SGE-BW8-IC` (`PR #8104`) vs `R5-L3+L4-BiGray-SignSplitBW8-IC` (`20/20` verified solves) [pcc:unverified]:

| $p$ | $\#J(C_5)(\mathbb{F}_p)$ | Prime $r$ | $|\mathcal{B}|/\sqrt{r}$ | $b$ | Unit % | `fmul`s Saved | Frozen-R4 Total FPM | R5 Total FPM | Frozen-R4 LA FPM | R5 LA FPM | R5 LA Speedup | R5 Total Speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `73` | `2270763920` | `28384549` | `0.006757` | `4` | `84.15%` | `373,870` | `525,056.0` | `338,121.0` | `275,369.0` | `88,434.0` | `3.1138x` | `1.5529x` |
| `131` | `38510252056` | `2333389` | `0.031423` | `4` | `86.91%` | `719,482` | `1,441,714.0` | `1,081,973.0` | `516,116.5` | `156,375.5` | `3.3005x` | `1.3325x` |
| `257` | `1100083788988` | `30738901` | `0.016954` | `8` | `86.60%` | `1,976,768` | `2,629,988.0` | `1,641,604.0` | `1,710,672.5` | `722,288.5` | `2.3684x` | `1.6021x` |
| `509` | `33700560465632` | `1053142514551` | `0.000163` | `8` | `90.31%` | `6,061,696` | `5,752,210.5` | `2,721,362.5` | `5,080,829.0` | `2,049,981.0` | `2.4785x` | `2.1137x` |
| `733` | `218338820946368` | `989140063` | `0.008013` | `8` | `91.17%` | `6,207,056` | `10,909,157.0` | `4,702,101.0` | `10,427,599.0` | `4,220,543.0` | `2.4707x` | `2.3201x` |
| `997` | `964657332378872` | `185796866791` | `0.000742` | `8` | `91.39%` | `9,818,676` | `18,337,795.0` | `8,519,119.0` | `16,587,906.0` | `6,769,230.0` | `2.4505x` | `2.1525x` |

- Across all `6/6` rungs, `R5-L3+L4-BiGray-SignSplitBW8-IC` achieves `2.6971x` mean LA speedup and `1.8456x` mean end-to-end FPM speedup over `Frozen-R4-BiGray-SGE-BW8-IC`, reducing the empirical OLS log-log FPM exponent from $\beta_{\text{hyp,R4}} = 1.2874$ ($R^2 = 0.989583$) to $\beta_{\text{hyp,R5}} = 1.0955$ ($R^2 = 0.963455$) [pcc:unverified].

## 3. Suite 2 — Lead `R5-L2` 2-Hit 4-Node Conic `deg 2` Pellet Bucketing on 5-Nodal `Phi_5` (`p = 257..1277`)

Head-to-head comparison of `Frozen-R4-Phi5-AdjointConic-SGE-BW8`, `R5-L2-Phi5-TwoHitDeg2-SignSplitBW8`, and `R5-L3+L4-BiGray-SignSplitBW8-IC` on identical certified 5-nodal $\Phi_5$ curves (`21/21` verified solves) [pcc:unverified]:

| $p$ | $\#J$ | Prime $r$ | Smooth / Nodes | Frozen-R4 $\Phi_5$ Total FPM | R5-L2 $\Phi_5$ Total FPM | R5-L2 Rel / LA FPM | 4-Hit / 3-Hit / 2-Hit Conic Rels | `deg 2` Pellet Chk / Hit | Unit % | R5 $\Phi_5$ vs R4 $\Phi_5$ | R5 $\Phi_5$ LA Speedup | R5 Hyp Total FPM | R5 $\Phi_5$ / R5 Hyp |
|---:|---:|---:|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `257` | `1100083788988` | `30738901` | `241` / `5` | `5,426,726.5` | `3,635,829.0` | `500,005.0` / `1,452,446.0` | `22` / `42` / `22` | `366` / `22` | `89.44%` | `1.4926x` | `2.2417x` | `2,064,440.5` | `1.7612x` |
| `509` | `33700560465632` | `1053142514551` | `494` / `5` | `13,209,309.5` | `6,807,623.5` | `698,249.0` / `4,657,769.0` | `54` / `88` / `22` | `752` / `22` | `90.53%` | `1.9404x` | `2.3811x` | `2,517,104.0` | `2.7045x` |
| `733` | `218338820946368` | `989140063` | `752` / `5` | `24,918,621.0` | `13,423,414.0` | `515,235.0` / `9,686,949.0` | `41` / `64` / `41` | `511` / `41` | `90.64%` | `1.8564x` | `2.3759x` | `4,736,004.0` | `2.8343x` |
| `997` | `964657332378872` | `185796866791` | `969` / `5` | `38,717,103.0` | `17,765,024.0` | `697,141.0` / `15,474,689.0` | `51` / `89` / `43` | `650` / `44` | `91.10%` | `2.1794x` | `2.3569x` | `8,712,570.0` | `2.0390x` |
| `1277` | `3548118999900824` | `14306931451213` | `1330` / `5` | `61,392,779.0` | `27,983,020.0` | `680,252.0` / `25,180,128.0` | `76` / `123` / `89` | `956` / `91` | `90.17%` | `2.1939x` | `2.3287x` | `11,059,295.0` | `2.5303x` |

- `R5-L2-Phi5-TwoHitDeg2-SignSplitBW8` wins `5/5` rungs over `Frozen-R4-Phi5-AdjointConic-SGE-BW8` (`1.4926x..2.1939x` total FPM, `2.2417x..2.3811x` LA FPM, saving up to `34,013,520` `fmul`s at $p = 1277$), lowers the empirical OLS log-log exponent from $\beta_{\Phi_5,\text{R4}} = 1.5093$ ($R^2 = 0.995831$) to $\beta_{\Phi_5,\text{R5}} = 1.2733$ ($R^2 = 0.982491$, $\Delta\beta = 0.2360$), and at $p = 997$ (`17,765,024.0` FPM) crosses below Frozen Round-4 hyperelliptic (`18,337,795.0` FPM) [pcc:unverified].
- Honest note: `r5_phi5_rel_speedup_vs_r4` sits at `0.9041x..0.9749x` because building `FourNodeReducedResultant` across all `5` quartets adds a small relation-phase overhead that is overwhelmingly outweighed by the `10%..12%` smaller factor base plus `2.2417x..2.3811x` Sign-Split LA reduction; native hyperelliptic `R5-L3+L4-BiGray-SignSplitBW8-IC` ($\beta_{\text{hyp}} = 1.1174$, $R^2 = 0.901484$) remains `1.7612x..2.8343x` faster than `R5-L2-Phi5` across $p \le 1277$ [pcc:unverified].

## 4. Suite 3 — 4-Way Identical-Matrix LA Head-to-Head (`p = 131..733`)

All `4` sparse LA engines run on the exact same raw `Jac(C_5)` relation matrix (`16/16` verified solves) [pcc:unverified]:

| $p$ | Raw Rows $\times$ Cols | SGE Core (Shrink vs `D_cap`) | `ScalarB1` LA FPM (Passes) | `BlockB4` LA FPM (Passes) | `Frozen-R4-SGE-BW8` LA FPM (Passes, $b$) | `R5-SGE-SignSplitBW8` LA FPM (Passes, $b$) | Unit % (`fmul`s Saved) | R5 vs R4-B8 | R5 vs B4 | R5 vs B1 |
|---:|---|---|---:|---:|---:|---:|---|---:|---:|---:|
| `131` | `123 x 67` | `117 x 61` (`7.58%`) | `587,303` (`200`) | `546,668` (`52`) | `520,921` (`49`, `4`) | `156,557` (`49`, `4`) | `87.44%` (`364,364`) | `3.3274x` | `3.4918x` | `3.7514x` |
| `257` | `184 x 128` | `163 x 107` (`15.75%`) | `1,723,577` (`383`) | `1,593,853` (`98`) | `1,685,599` (`43`, `8`) | `699,679` (`43`, `8`) | `85.52%` (`985,920`) | `2.4091x` | `2.2780x` | `2.4634x` |
| `509` | `309 x 253` | `258 x 202` (`14.77%`) | `5,353,188` (`713`) | `4,912,884` (`181`) | `5,093,291` (`79`, `8`) | `2,093,067` (`79`, `8`) | `89.06%` (`3,000,224`) | `2.4334x` | `2.3472x` | `2.5576x` |
| `733` | `434 x 380` | `348 x 292` (`15.12%`) | `10,853,523` (`1,034`) | `9,891,406` (`260`) | `9,989,999` (`112`, `8`) | `4,107,563` (`112`, `8`) | `89.91%` (`5,882,436`) | `2.4321x` | `2.4081x` | `2.6423x` |

## 5. Suite 4 — Order-Free (`r = None`) Unimodular `Z`-SGE Multi-Target (`K = 1..32`)

`159/159` verified targets with exact prime subgroup order $r$ recovery from scratch (`0` prior knowledge of $r$) [pcc:unverified]:

| $p$ | $K$ | Verified | FB $\to$ `Z`-SGE Core (Shrink) | CRT Primes | $b$ | Cold FPM | Total FPM | Amortized FPM / Target | Mean Descent FPM |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `73` | `1` | `1/1` | `40 -> 32` (`20.00%`) | `8` | `4` | `498,351` | `530,506` | `530,506.0` | `10,425.0` |
| `73` | `4` | `4/4` | `40 -> 28` (`30.00%`) | `8` | `4` | `488,172` | `1,179,956` | `294,989.0` | `150,636.0` |
| `73` | `16` | `16/16` | `40 -> 30` (`25.00%`) | `8` | `4` | `506,752` | `4,585,765` | `286,610.3` | `231,109.6` |
| `73` | `32` | `32/32` | `40 -> 29` (`27.50%`) | `8` | `4` | `504,077` | `9,200,602` | `287,518.8` | `247,894.7` |
| `131` | `1` | `1/1` | `65 -> 47` (`27.69%`) | `9` | `4` | `1,054,035` | `1,653,560` | `1,653,560.0` | `578,145.0` |
| `131` | `4` | `4/4` | `65 -> 43` (`33.85%`) | `10` | `4` | `1,018,349` | `2,374,783` | `593,695.8` | `317,213.8` |
| `131` | `16` | `16/16` | `65 -> 45` (`30.77%`) | `10` | `4` | `1,100,797` | `5,522,060` | `345,128.8` | `255,655.6` |
| `131` | `32` | `32/32` | `65 -> 45` (`30.77%`) | `9` | `4` | `1,060,361` | `13,578,143` | `424,317.0` | `370,833.6` |
| `257` | `1` | `1/1` | `94 -> 64` (`31.18%`) | `12` | `8` | `2,956,830` | `3,017,264` | `3,017,264.0` | `33,876.0` |
| `257` | `4` | `4/4` | `94 -> 65` (`30.85%`) | `12` | `8` | `3,017,978` | `4,898,551` | `1,224,637.8` | `446,479.2` |
| `257` | `16` | `16/16` | `94 -> 67` (`28.72%`) | `11` | `8` | `2,880,331` | `13,677,204` | `854,825.2` | `650,161.6` |
| `257` | `32` | `32/32` | `94 -> 68` (`27.66%`) | `12` | `8` | `3,149,503` | `20,862,493` | `651,952.9` | `529,030.2` |

## 6. Suite 5 — Controls, Negative Guards & Non-DLP Oracle Parity Benchmarks

- **Paired A/A (`p = 257`, `3` independent-seed pairs, `6` solves)**: `aa_mean_fpm_ratio = 0.9885` [pcc:unverified].
- **Identical-Seed Deterministic Replay (`p = 131`, `2` solves)**: exact scalar, `total_ops`, and `fmuls_saved_signsplit` parity, plus `0`-byte `cmp -s` full-campaign JSON replay [pcc:unverified].
- **Negative & Special-Curve Guards**: `10/10` rejected ($j = 0$, $j = 1728$, isotrivial $x^{11} + 1$, odd-symmetric, singular, anomalous $r = p$, low-MOV $r = 3$, wrong composite order $2r$, identity generator, wrong target subgroup $r = 101$) [pcc:unverified].
- **`SignSplitCsr` SpMV Bit-Exact Parity (`4` runs, `N in {48, 72, 96, 128}`)**: `100%` scalar and $b = 8$ exact vector parity at `80.00%` unit density, saving `6,144`, `9,216`, `12,288`, and `16,384` `fmul`s and `6,816`, `10,224`, `13,632`, and `18,176` modular reductions per block-8 pass [pcc:unverified].
- **Pellet–Stickelberger + Frobenius Mixed-Divisor Parity (`4` runs, `p in {73, 131, 257, 509}`)**: `100%` classification parity against `SingleGCD` (`58/119`, `66/118`, `67/120`, `65/120` early rejected) with `1.9102x`, `1.8381x`, `1.8452x`, and `3.0592x` oracle speedups [pcc:unverified].
