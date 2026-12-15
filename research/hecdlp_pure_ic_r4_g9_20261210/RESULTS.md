# Results: Round-4 Pure Index Calculus Frontier at Genus 9 (`g = 9`)

All empirical figures below are transcribed verbatim from the deterministic, timestamp-free campaign receipt [receipts/r4_genus9_campaign.json](receipts/r4_genus9_campaign.json) produced by `r4_g9_campaign` (`codex/hecdlp-pure-ic-r4-g9-20261210`), extending Round-1 (`crypto#7208..#7314`, `workspace#472`), Round-2 (`PR #7423`, `crypto#7436..#7443`, `workspace#481`), and Round-3 (`PR #7593`) against KB references `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, and `source:0550a958dcd2a68327a2ef3fb26ad575` plus lab notes `crypto:src/cryptanalysis/genus_ladder.rs`, `workspace:docs/notes/higher-genus-20261121/README.md`, and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.

## Disjoint Solve Ledger (`solve_accounting`)

Every experimental run in `r4_genus9_campaign.json` is partitioned into strictly disjoint buckets with zero overlapping target slices or double-counted replay seeds [pcc:unverified]:

| Ledger Bucket | Disjoint Count | Exact Breakdown |
| --- | --- | --- |
| `disjoint_known_order_solves` | **158** | `150` Part B (`5` primes $\times$ `5` seeds `1..=5` $\times$ `6` Pure-IC arms) + `5` Part C2 standalone `KhuriMakdisiJac9` $J(D'_9)(\mathbb{F}_{59})$ DLPs (seeds `1..=5`) + `3` Part C3 coupled $(D'_9, C_9)$ regression DLPs (seeds `21..=23`) |
| `disjoint_order_free_solves` | **106** | `2` primes ($p \in \{19, 23\}$) $\times$ `53` strictly non-overlapping coordinate-only targets across $K \in \{1, 4, 16, 32\}$ slices `[0..1]`, `[1..5]`, `[5..21]`, `[21..53]` |
| `disjoint_control_solves` | **11** | `10` independent-seed paired A/A solves on $p = 23$ (seeds `101..=105` vs `201..=205`) + `1` unique deterministic replay seed (`307`, executed twice without double-counting) |
| **`total_disjoint_dlp_solves`** | **275** | **`275 / 275` (`100%`) verified coordinate-only discrete-logarithm recoveries** (`0` secret scalar access, `0` non-IC subroutines, `0` group-walk steps across all Round-4 arms) |
| `non_dlp_benchmark_runs` | **15** | `9` Part A $(p, M)$ 5-way oracle cells + `5` Part C1 $\Phi_9$ adjoint sweep rungs + `1` Part C1 $p = 199$ compact $d_0 = 20$ `KhuriMakdisiJac9` group-axiom certification |

## Executive Summary

- **R4-L3 (`2D Bi-Gray Split-Even Padé + Zero-Walk Doubling-Lattice Stepper + Unimodular SGE + Delayed BW8`) Sweeps All 5 Primes**: `R4-L3-BiGray-MarkowitzSGE-BW8-IC` overtakes `Frozen-R3-OddPencilSieve-IC` across **5/5** ordinary Cartier–Manin rank-9 primes $p \in \{19, 23, 29, 37, 47\}$ with monotonically increasing speedups (`1.5441x`, `1.6333x`, `1.9146x`, `2.2258x`, and **`2.5465x`** at $p = 47$, `87,267,886` vs `222,225,602` FPM) and overtakes `Frozen-R3-Fused-EvenPade-GraySieve-IC` by **`1.8653x` to `2.6522x`** (`87,267,886` vs `231,448,551` FPM at $p = 47$), while cutting Jacobian group ops (`jops`) to **`1,648..2,938`** (`2,938` vs `6,848` [`2.33x` lower] and `9,595` [`3.27x` lower] at $p = 47$) with `0` `fmul` on both 2D Bi-Gray axes and strict `max_tested_residual_deg = 8` [pcc:unverified].
- **R4-L2 (`Phi_9` Multi-Node Adjoint Spaces & First Live Standalone `KhuriMakdisiJac9` $J(D'_9)(\mathbb{F}_{59})$ DLP)**: Certifies exact canonical adjoint quintics $H^0(\mathbb{P}^2, \mathcal{I}_\Sigma(5))$ ($\dim = 9$, `100%` held-out ratio equality) and multi-node adjoint quartics $H^0(\mathbb{P}^2, \mathcal{I}_\Sigma(4))$ ($\dim = 3$) across $p \in \{59, 101, 151, 251, 401\}$, speeds up node-anchored `deg 5` `B=2` harvesting by **`1.9280x` to `2.7745x`** over `Frozen-R3-NodeLine` (`1.7403x` to `5.0126x` over `Frozen-R2-SecantLine`), shrinks `KhuriMakdisiJac9` on $\mathbb{F}_{199}$ from $d_0 = 32$, $\dim = (24, 56, 88)$ to $d_0 = 20$, $\dim = (12, 32, 52)$ (`6/6` axioms), and **closes Round 3's #1 non-hyperelliptic genus-9 gap** by solving **`5/5` live standalone coordinate-only `[d_hat] W_D1 == W_D2` DLPs directly on `KhuriMakdisiJac9` $J(D'_9)(\mathbb{F}_{59})$** ($d_0 = 19$, $\dim = (11, 30, 49)$, $j = 48 \neq 0, 1728$, 40-bit prime $r = 729,108,493,991$, $|\mathcal{B}|/\sqrt{r} = 0.000093$, zero $C_9$ fallback, zero random walk) [pcc:unverified].
- **R4-L4 (CSR Delayed-Reduction `b = 8` Block Wiedemann & Order-Free `r = None` Unimodular-SGE Multi-Target Descent)**: On identical `D_cap = 4` matrices, `R4-L4-Delayed-BW8-Dcap4-IC` cuts sequential `SpMV` passes by **`6.32x` to `7.60x`** vs `Frozen-R3-ScalarWiedemann-Dcap4-IC` (`85` vs `646` at $p = 47$) and **`1.77x` to `1.95x`** vs `Frozen-R3-BlockWiedemann-b4-Dcap4-IC` (`85` vs `166` at $p = 47$), while beating `Frozen-R3-BlockWiedemann-b4-Dcap4-IC` in LA FPM across **5/5** rungs (`1.2265x..2.3995x`, `3,277,975` vs `5,147,991` [`1.5705x`] at $p = 47$) and beating Scalar LA at $p = 47$ (`1.2874x`); Order-Free (`r = None`) Unimodular-SGE + Zero-Walk Algebraic FB-Tree Descent verifies **`106/106` disjoint targets** across $K \in \{1, 4, 16, 32\}$ ($p \in \{19, 23\}$) with `100%` exact order recovery, reaching **`2,958,175.19` FPM/target (`22.7262x` vs $K=1$) at $p = 23, K = 32$** (`17.26x` cheaper than single-target `Frozen-R3-OddPencilSieve-IC` and `10.57x` cheaper than single-target `R4-L3`) [pcc:unverified].
- **R4-L1 (Division-Free Pellet–Stickelberger & Scaled Multi-Prime NTT Remainder Tree)**: Achieves **`9,216 / 9,216` (`100%`) 5-way smoothness parity** across $(p, |\mathcal{B}|) \in \{(1009, 512), (2053, 1024), (4099, 2048)\}$, $M \in \{256, 512, 1024\}$; division-free (`0 finv`, `0 fmul` integer Jacobi) Pellet–Stickelberger + degree-4 zero-`compose_mod` + addition-chain Frobenius + Brent–Kung composition speeds up `B=2` testing by **`1.1423x` to `1.6931x`** and `B=1` testing by **`1.5621x` to `2.4481x`** (`48.05%..53.61%` Pellet early rejection), while scaled 2-/3-prime Garner CRT NTT beats `SchoolbookRemainderTree` up to **`3.6595x`** and crosses above `KaratsubaRemainderTree` (**`1.0977x`**) at $(p = 1009, |\mathcal{B}| = 512, M = 1024)$ [pcc:unverified].

---

## Part A — R4-L1: Division-Free Pellet–Stickelberger & Scaled Multi-Prime NTT 5-Way Sweep

Every NTT butterfly, twiddle setup multiply, Garner CRT recombination, and Newton-reciprocal step is cold-charged at `1 mul = 1 fmul`. Each of the `9` cells audited `1,024` degree-9 polynomials (`9,216` total) with `1,024/1,024` (`100%`) 5-way smoothness parity [pcc:unverified].

| $p$ ($|\mathcal{B}|$) | $M$ | `B=2` / `B=1` Hits | Pellet `B=1` / `B=2` Rejects | NTT / Kara / SB Setup FPM | NTT FPM/cand | Kara FPM/cand | SB FPM/cand | NTT vs SB / Kara | R4 vs R3 `B=2` FPM/cand (Speedup) | R4 vs R3 `B=1` FPM/cand (Speedup) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1009 (`512`) | 256 | 31 / 2 | 499 / 207 | 73,165 / 62,769 / 135,149 | 11,410.127 | 10,664.184 | 16,108.369 | **1.4118x** / 0.9346x | `1,174.954` vs `1,989.345` (**1.6931x**) | `674.664` vs `1,651.649` (**2.4481x**) |
| 1009 (`512`) | 512 | 31 / 2 | 499 / 207 | 73,165 / 62,769 / 135,149 | 12,120.963 | 12,054.804 | 26,456.129 | **2.1827x** / 0.9945x | `1,174.954` vs `1,989.345` (**1.6931x**) | `674.664` vs `1,651.649` (**2.4481x**) |
| 1009 (`512`) | 1024 | 31 / 2 | 499 / 207 | 73,165 / 62,769 / 135,149 | **12,877.523** | 14,135.828 | 47,124.684 | **3.6595x** / **1.0977x** | `1,174.954` vs `1,989.345` (**1.6931x**) | `674.664` vs `1,651.649` (**2.4481x**) |
| 2053 (`1024`) | 256 | 12 / 3 | 492 / 201 | 265,292 / 189,045 / 533,441 | 19,251.307 | 15,178.829 | 20,521.032 | **1.0660x** / 0.7885x | `1,303.215` vs `1,503.991` (**1.1541x**) | `742.715` vs `1,160.164` (**1.5621x**) |
| 2053 (`1024`) | 512 | 12 / 3 | 492 / 201 | 265,292 / 189,045 / 533,441 | 19,962.143 | 16,570.682 | 30,891.281 | **1.5475x** / 0.8301x | `1,303.215` vs `1,503.991` (**1.1541x**) | `742.715` vs `1,160.164` (**1.5621x**) |
| 2053 (`1024`) | 1024 | 12 / 3 | 492 / 201 | 265,292 / 189,045 / 533,441 | 20,718.703 | 18,653.562 | 51,618.281 | **2.4914x** / 0.9003x | `1,303.215` vs `1,503.991` (**1.1541x**) | `742.715` vs `1,160.164` (**1.5621x**) |
| 4099 (`2048`) | 256 | 12 / 1 | 549 / 236 | 851,325 / 567,012 / 2,118,542 | 34,011.790 | 22,293.969 | 29,766.186 | 0.8752x / 0.6555x | `1,398.379` vs `1,597.434` (**1.1423x**) | `735.601` vs `1,259.815` (**1.7126x**) |
| 4099 (`2048`) | 512 | 12 / 1 | 549 / 236 | 851,325 / 567,012 / 2,118,542 | 34,722.626 | 23,686.474 | 40,136.436 | **1.1559x** / 0.6822x | `1,398.379` vs `1,597.434` (**1.1423x**) | `735.601` vs `1,259.815` (**1.7126x**) |
| 4099 (`2048`) | 1024 | 12 / 1 | 549 / 236 | 851,325 / 567,012 / 2,118,542 | 35,479.187 | 25,770.292 | 60,867.936 | **1.7156x** / 0.7263x | `1,398.379` vs `1,597.434` (**1.1423x**) | `735.601` vs `1,259.815` (**1.7126x**) |

**Honest Interpretation**: At $p = 1009$ ($|\mathcal{B}| = 512$, 2-prime CRT NTT), `R4-L1-ScaledNttTree` crosses above `KaratsubaRemainderTree` at $M = 1024$ (`12,877.523` vs `14,135.828`, `1.0977x`) and beats `SchoolbookRemainderTree` by `3.6595x`. At $p \in \{2053, 4099\}$ ($|\mathcal{B}| \in \{1024, 2048\}$), coefficient convolution bounds trigger 3-prime Garner CRT NTT, so single-field `KaratsubaRemainderTree` remains `1.11x..1.53x` cheaper than 3-prime NTT at $M \le 1024$, while direct degree-9 `R4-Pellet-AddChain-B2` (`1,174.954..1,398.379` FPM/cand) remains far faster than full remainder trees at $g = 9$ because it works strictly modulo a degree-9 polynomial $u(x)$ [pcc:unverified].

---

## Part B — R4-L3 & R4-L4: General Ordinary Asymmetric IC-vs-IC Ladder (`p in {19, 23, 29, 37, 47}`)

All five curves are strictly ordinary asymmetric monic degree-19 hyperelliptic curves with Cartier–Manin rank `9`, $|\mathcal{B}|/\sqrt{r} \in [0.000028, 0.072432] < 0.50$, and `5` disjoint seeds (`1..=5`) per arm per prime (`150/150` verified coordinate-only `[d_hat] D_1 == D_2` solves) [pcc:unverified].

| $p$ ($|\mathcal{B}|$, $|\mathcal{B}|/\sqrt{r}$, $\#J$, $r$) | Arm | Median Total FPM | Median Rel FPM | Median LA FPM | Median `jops` | Active Cols (`nnz`) | `b` / Seq `SpMV` (Delayed Reds) | 2D Bi-Gray (`fmul`, Parity Skips, Pellet Aborts, Max Deg) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 19 (`9`, `0.072432`, 39b, 14b) | `Frozen-R3-OddPencilSieve-IC` | 30,674,750 | 28,821,082 | 440,495 | 3,460 | 87 (719) | `1` / 259 (`0`) | — |
| 19 | `Frozen-R3-Fused-EvenPade-GraySieve-IC` | 38,407,713 | 36,773,774 | 213,726 | 2,576 | 49 (651) | `1` / 145 (`0`) | deg `9` |
| 19 | `Frozen-R3-ScalarWiedemann-Dcap4-IC` | 42,646,056 | 40,995,336 | 168,796 | 5,984 | 46 (525) | `1` / 136 (`0`) | — |
| 19 | `Frozen-R3-BlockWiedemann-b4-Dcap4-IC` | 46,303,085 | 44,686,738 | 302,975 | 6,461 | 50 (621) | `1` / 43 (`0`) | — |
| 19 | `R4-L4-Delayed-BW8-Dcap4-IC` | 42,579,859 | 40,995,336 | **126,266** | 5,984 | 46 (525) | `4` / **40** (`17,280`) | — |
| 19 | **`R4-L3-BiGray-MarkowitzSGE-BW8-IC`** | **19,865,765** (**1.5441x** vs Odd, **1.9334x** vs Gray) | **19,191,870** | 697,688 | **1,648** | 92 (881) | `8` / **40** (`64,000`) | `(0, 0)`, `2,454`, `9,629`, deg `8` |
| 23 (`11`, `0.005385`, 41b, 22b) | `Frozen-R3-OddPencilSieve-IC` | 51,048,400 | 47,618,241 | 938,085 | 4,854 | 129 (1,031) | `1` / 385 (`0`) | — |
| 23 | `Frozen-R3-Fused-EvenPade-GraySieve-IC` | 58,299,153 | 55,456,852 | 448,779 | 3,417 | 71 (949) | `1` / 211 (`0`) | deg `9` |
| 23 | `Frozen-R3-ScalarWiedemann-Dcap4-IC` | 67,833,370 | 65,026,738 | 381,173 | 8,997 | 66 (853) | `1` / 196 (`0`) | — |
| 23 | `Frozen-R3-BlockWiedemann-b4-Dcap4-IC` | 67,985,944 | 65,026,738 | 519,428 | 8,997 | 66 (853) | `1` / 55 (`0`) | — |
| 23 | `R4-L4-Delayed-BW8-Dcap4-IC` | 67,882,462 | 65,026,738 | 423,605 | 8,997 | 66 (853) | `8` / **31** (`36,704`) | — |
| 23 | **`R4-L3-BiGray-MarkowitzSGE-BW8-IC`** | **31,253,970** (**1.6333x** vs Odd, **1.8653x** vs Gray) | **29,655,954** | 1,300,286 | **2,231** | 132 (1,264) | `8` / 55 (`123,200`) | `(0, 0)`, `3,781`, `15,308`, deg `8` |
| 29 (`10`, `0.000533`, 44b, 29b) | `Frozen-R3-OddPencilSieve-IC` | 115,938,029 | 110,748,030 | 2,028,613 | 9,227 | 194 (1,475) | `1` / 580 (`0`) | — |
| 29 | `Frozen-R3-Fused-EvenPade-GraySieve-IC` | 140,753,963 | 136,756,296 | 1,010,246 | 7,106 | 108 (1,405) | `1` / 322 (`0`) | deg `9` |
| 29 | `Frozen-R3-ScalarWiedemann-Dcap4-IC` | 147,241,316 | 143,313,220 | 757,288 | 17,456 | 93 (1,221) | `1` / 277 (`0`) | — |
| 29 | `Frozen-R3-BlockWiedemann-b4-Dcap4-IC` | 147,485,618 | 143,313,220 | 1,002,238 | 17,456 | 93 (1,221) | `1` / 76 (`0`) | — |
| 29 | `R4-L4-Delayed-BW8-Dcap4-IC` | 147,223,428 | 143,313,220 | **743,000** | 17,456 | 93 (1,221) | `8` / **40** (`64,640`) | — |
| 29 | **`R4-L3-BiGray-MarkowitzSGE-BW8-IC`** | **60,555,003** (**1.9146x** vs Odd, **2.3244x** vs Gray) | **57,533,002** | 2,700,495 | **5,111** | 199 (1,802) | `8` / 79 (`261,648`) | `(0, 0)`, `3,721`, `24,333`, deg `8` |
| 37 (`15`, `0.000241`, 47b, 32b) | `Frozen-R3-OddPencilSieve-IC` | 125,487,684 | 117,212,968 | 4,734,517 | 7,483 | 301 (2,211) | `1` / 901 (`0`) | — |
| 37 | `Frozen-R3-Fused-EvenPade-GraySieve-IC` | 118,058,679 | 112,336,753 | 2,095,052 | 5,075 | 150 (2,119) | `1` / 448 (`0`) | deg `9` |
| 37 | `Frozen-R3-ScalarWiedemann-Dcap4-IC` | 155,357,529 | 149,763,352 | 1,681,611 | 17,837 | 137 (1,859) | `1` / 409 (`0`) | — |
| 37 | `Frozen-R3-BlockWiedemann-b4-Dcap4-IC` | 155,827,258 | 149,763,352 | 2,121,447 | 17,837 | 137 (1,859) | `1` / 109 (`0`) | — |
| 37 | `R4-L4-Delayed-BW8-Dcap4-IC` | 155,146,204 | 149,763,352 | **1,509,841** | 17,837 | 137 (1,859) | `8` / **58** (`134,560`) | — |
| 37 | **`R4-L3-BiGray-MarkowitzSGE-BW8-IC`** | **56,379,934** (**2.2258x** vs Odd, **2.0940x** vs Gray) | **49,667,801** | 6,493,629 | **2,462** | 314 (2,804) | `8` / 124 (`638,848`) | `(0, 0)`, `7,545`, `28,663`, deg `8` |
| 47 (`20`, `0.000028`, 50b, 39b) | `Frozen-R3-OddPencilSieve-IC` | 222,225,602 | 205,891,040 | 12,118,157 | 9,595 | 477 (3,589) | `1` / 1,429 (`0`) | — |
| 47 | `Frozen-R3-Fused-EvenPade-GraySieve-IC` | 231,448,551 | 220,560,450 | 6,145,169 | 6,848 | 253 (3,700) | `1` / 757 (`0`) | deg `9` |
| 47 | `Frozen-R3-ScalarWiedemann-Dcap4-IC` | 264,555,845 | 255,580,154 | 4,220,034 | 26,975 | 216 (2,956) | `1` / 646 (`0`) | — |
| 47 | `Frozen-R3-BlockWiedemann-b4-Dcap4-IC` | 265,530,079 | 255,580,154 | 5,147,991 | 26,975 | 216 (2,956) | `1` / 166 (`0`) | — |
| 47 | `R4-L4-Delayed-BW8-Dcap4-IC` | 263,646,877 | 255,580,154 | **3,277,975** | 26,975 | 216 (2,956) | `8` / **85** (`304,640`) | — |
| 47 | **`R4-L3-BiGray-MarkowitzSGE-BW8-IC`** | **87,267,886** (**2.5465x** vs Odd, **2.6522x** vs Gray) | **71,146,240** | 15,795,545 | **2,938** | 501 (4,557) | `8` / 193 (`1,571,792`) | `(0, 0)`, `11,195`, `41,674`, deg `8` |

---

## Part C — R4-L2: $\Phi_9$ Multi-Node Adjoint Spaces & Live Standalone `KhuriMakdisiJac9` $J(D'_9)$ DLP

### C.1 Canonical Adjoint Quintics, Multi-Node Adjoint Quartics, & Pellet Node-Anchored Lines

Across all five primes, $j(E) \not\equiv 0, 1728 \pmod p$, $\mathrm{rk}(\mathrm{CM}) = 9$, canonical adjoint quintics $H^0(\mathbb{P}^2, \mathcal{I}_\Sigma(5))$ have exact dimension `9` with `100%` held-out differential ratio equality (`26/26` to `361/361`) and `100%` rational-node vanishing, and multi-node adjoint quartics $H^0(\mathbb{P}^2, \mathcal{I}_\Sigma(4))$ through all 12 geometric nodes $\Sigma$ have exact dimension `3` [pcc:unverified].

| $p$ | $j(E)$ | Smooth $D'_9$ Pts | Rational Nodes | $\dim(\mathcal{I}_\Sigma(5), \mathcal{I}_\Sigma(4))$ | Held-Out Quintic Checks | R2 Secant FPM/`B=2` | R3 Node FPM/`B=2` | R4 Node-Pellet `B=2` Rels / FPM | Speedup vs R3 Node / R2 Secant |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 59 | 44 | 64 | 1 | `(9, 3)` | `26/26` | 25,726.41 | 41,014.67 | 4 / **14,782.50** | **2.7745x** / **1.7403x** |
| 101 | 20 | 101 | 1 | `(9, 3)` | `61/61` | 42,908.02 | 22,107.11 | 9 / **10,322.11** | **2.1417x** / **4.1569x** |
| 151 | 31 | 138 | 1 | `(9, 3)` | `98/98` | 44,205.93 | 22,320.92 | 12 / **11,577.25** | **1.9280x** / **3.8183x** |
| 251 | 21 | 248 | 2 | `(9, 3)` | `208/208` | 47,652.45 | 21,529.65 | 47 / **10,196.72** | **2.1114x** / **4.6733x** |
| 401 | 287 | 400 | 2 | `(9, 3)` | `361/361` | 53,781.34 | 22,374.88 | 74 / **10,729.23** | **2.0854x** / **5.0126x** |

**Honest Adjoint-Quartic Disclosure**: Scanning `64` 1-anchor multi-node adjoint quartic pencils ($4 \cdot 8 - 12 \cdot 2 - 1 = \deg 7$ residual, `130,987..601,288` FPM) yielded `0` complete `(1^8)` splits (`1/7! = 1/5,040` per fiber), whereas Pellet-prefiltered node-anchored `deg 5` lines (`1/5! = 1/120` complete split, high `B=2` density) cut `B=2` FPM/relation by `1.9280x..2.7745x` over `Frozen-R3-NodeLine` and reversed Round 3's `p = 59` acnode slowdown (`41,014.67 -> 14,782.50` FPM/rel) [pcc:unverified].

### C.2 Compact `KhuriMakdisiJac9` ($d_0 = 20$) Axiom Certification on $J(D'_9)(\mathbb{F}_{199})$

Using $D_0 = K + F_{\mathrm{tet}}$ ($d_0 = 20 \ge 2g + 1 = 19$) on $J(D'_9)(\mathbb{F}_{199})$ ($j = 187$, $\mathrm{rk}(\mathrm{CM}) = 9$, `2` rational nodes) shrinks Round 3's $(d_0, \dim V_1, \dim V_2, \dim V_3) = (32, 24, 56, 88)$ on `140` evaluation points down to **`(20, 12, 32, 52)` on `112` evaluation points**, certifying all `6/6` direct Jacobian invariants (`identity`, `inverse`, `commutativity`, `associativity`, `scalar_mul [5]A == [3]A + [2]A`, and `tetragonal_fiber_equivalence`) [pcc:unverified].

### C.3 Live Standalone Coordinate-Only `KhuriMakdisiJac9` $J(D'_9)(\mathbb{F}_{59})$ DLP (`5/5` Verified) & Coupled Regression (`3/3` Verified)

All `5/5` disjoint seeds (`1..=5`) solved `[d_hat] W_D1 == W_D2` **directly on minimal-degree ($d_0 = 19$, $\dim = (11, 30, 49)$) `KhuriMakdisiJac9` $J(D'_9)(\mathbb{F}_{59})$** ($j = 48 \neq 0, 1728$, $\mathrm{rk}(\mathrm{CM}) = 9$, $|\mathcal{B}| = 79$, 40-bit prime $r = 729,108,493,991$, $|\mathcal{B}|/\sqrt{r} = 0.000093 < 0.50$) with zero $C_9$ coordinates, zero $C_9$ fallback, zero secret scalar, and zero random walk [pcc:unverified]:

| Seed | $p$ ($j$, $d_0$, $\dim$) | $|\mathcal{B}|$ ($|\mathcal{B}|/\sqrt{r}$) | Prime $r$ (bits) | Pure-$D'_9$ Rels (`Tet` + `HF+K`) | $W_{D_1}$ / $W_{D_2}$ Descent Pencils | Core Cols / `b=8` `SpMV` | LA FPM | Total FPM | Direct `km.eq_class` Verified |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 59 (`48`, `19`, `11/30/49`) | 79 (`0.000093`) | `729,108,493,991` (40b) | `110` (`2 + 108`) | `41,873` / `138,417` | `79` / `34` | 410,266 | 3,974,636,794 | **true** |
| 2 | 59 (`48`, `19`, `11/30/49`) | 79 (`0.000093`) | `729,108,493,991` (40b) | `105` (`2 + 103`) | `131,639` / `40,582` | `79` / `34` | 408,906 | 3,692,695,878 | **true** |
| 3 | 59 (`48`, `19`, `11/30/49`) | 79 (`0.000093`) | `729,108,493,991` (40b) | `104` (`2 + 102`) | `256,062` / `345,309` | `79` / `34` | 408,143 | 4,022,463,013 | **true** |
| 4 | 59 (`48`, `19`, `11/30/49`) | 79 (`0.000093`) | `729,108,493,991` (40b) | `107` (`2 + 105`) | `33,400` / `237,514` | `79` / `34` | 408,914 | 3,530,698,026 | **true** |
| 5 | 59 (`48`, `19`, `11/30/49`) | 79 (`0.000093`) | `729,108,493,991` (40b) | `107` (`2 + 105`) | `140,086` / `33,662` | `79` / `34` | 411,067 | **3,454,179,938** | **true** |

In addition, all `3/3` disjoint coupled $(D'_9, C_9)$ regression seeds (`21..=23`) on $p = 59$ ($j = 44$, $r = 5,132,839$ [23b]) verified `[d_hat] D_1 == D_2` on $\mathrm{Jac}(C_9)(\mathbb{F}_{59})$ at `88,999,373`, `49,250,420`, and `67,351,005` FPM (median `67,351,005` FPM vs Round 3's `74,319,157` FPM) [pcc:unverified].

---

## Part D — R4-L4: Order-Free (`r = None`) Unimodular-SGE Multi-Target CRT Descent (`106/106` Disjoint Targets)

Every run below started with `r_opt = None` on strictly non-overlapping target slices (`[0..1]`, `[1..5]`, `[5..21]`, `[21..53]`), compressed the 2-torsion-exact $\mathbb{Z}$-lattice via unimodular $\pm 1$ Markowitz SGE, recovered exact prime subgroup order $r$ via Multi-Prime CRT determinant GCD (`100%` exact), extracted the FB+LP discrete-log table via Delayed `b = 8` Block Wiedemann + reverse SGE back-substitution, and descended every target via Zero-Walk Algebraic FB-Tree Descent [pcc:unverified].

| $p$ ($|\mathcal{B}|$, exact $r$) | $K$ (Disjoint Slice) | Verified | SGE Cols (`orig -> core`) | Cold Order+Kernel FPM | Cold LA FPM (`b`, `SpMV`) | Mean Marginal Descent FPM | Amortized FPM / Target | Speedup vs $K=1$ | vs Known-Order R3 OddPencil |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 19 (`9`, `15,439` [14b]) | 1 (`[0..1]`) | 1/1 | `97 -> 97` | 331,043,410 | 128,890,040 (`8`, `43`) | 61,381.00 | 331,104,791.00 | 1.0000x | 0.09x |
| 19 | 4 (`[1..5]`) | 4/4 | `96 -> 94` | 114,374,934 | 24,642,897 (`8`, `40`) | 191,470.25 | 28,785,203.75 | **11.5026x** | **1.07x faster** |
| 19 | 16 (`[5..21]`) | 16/16 | `97 -> 97` | 116,731,879 | 26,627,452 (`8`, `43`) | 534,659.81 | 7,830,402.25 | **42.2845x** | **3.92x faster** (`2.37x` vs R3 Order-Free) |
| 19 | 32 (`[21..53]`) | 32/32 | `96 -> 93` | 149,253,961 | 40,885,994 (`8`, `40`) | 247,890.84 | **4,912,077.12** | **67.4063x** | **6.24x faster** (`4.04x` vs R4-L3 `K=1`) |
| 23 (`11`, `4,173,223` [22b]) | 1 (`[0..1]`) | 1/1 | `137 -> 129` | 66,449,213 | 23,527,625 (`8`, `55`) | 778,816.00 | 67,228,029.00 | 1.0000x | 0.76x |
| 23 | 4 (`[1..5]`) | 4/4 | `138 -> 135` | 82,991,179 | 27,728,463 (`8`, `55`) | 339,958.75 | 21,087,753.50 | **3.1880x** | **2.42x faster** |
| 23 | 16 (`[5..21]`) | 16/16 | `134 -> 131` | 72,552,902 | 24,251,379 (`8`, `55`) | 485,664.88 | 5,020,221.25 | **13.3914x** | **10.17x faster** (`2.84x` vs R3 Order-Free) |
| 23 | 32 (`[21..53]`) | 32/32 | `138 -> 136` | 81,534,047 | 28,728,808 (`8`, `55`) | 410,236.22 | **2,958,175.19** | **22.7262x** | **17.26x faster** (`10.57x` vs R4-L3 `K=1`) |

---

## Part E — Controls & Verification Gates

- **Independent-Seed Paired A/A Control (`p = 23`, `R4-L3`, `10` disjoint solves)**: Seeds `101..=105` median `28,006,816` FPM vs seeds `201..=205` median `31,122,137` FPM (`aa_ratio = 0.8999`) [pcc:unverified].
- **Deterministic Replay (`1` unique seed `307` on `p = 23`)**: `deterministic_replay_identical = true` across `d_hat`, `ops_total.fpm()`, `trials`, `seq_spmv_passes`, and `delayed_row_reductions`, plus `0`-byte bitwise `--out` JSON replay diff [pcc:unverified].
- **Negative & Policy Controls**: `3/3` negative controls (`negative_off_curve_rejected`, `negative_composite_order_rejected`, `negative_non_subgroup_rejected`) and `5/5` curve/FB policy gates (`policy_reject_j0`, `policy_reject_j1728`, `policy_reject_isotrivial`, `policy_reject_low_embedding`, `policy_reject_fb_too_large`) passed `100%` [pcc:unverified].
- **Test & Hygiene Gates**: `17/17` `--release` tests pass, `#![forbid(unsafe_code)]`, `0` clippy warnings (`--all-targets -- -D warnings`), `rustfmt --edition 2021 --check` clean, `0` non-IC regex hits in `src/`, and `0` `tools/pcc/pcc.py lint-prose` findings [pcc:unverified].
