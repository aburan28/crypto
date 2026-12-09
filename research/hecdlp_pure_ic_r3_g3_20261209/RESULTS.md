# Results: Round-3 Pure Index Calculus Frontier at Genus 3 (`g = 3`)

All metrics below are transcribed directly from [receipts/r3_genus3_campaign.json](receipts/r3_genus3_campaign.json) (deterministic timestamp-free JSON, `100%` cold-stage op-counted in pure Rust including honest auxiliary-prime NTT `fmul` accounting, strictly general ordinary non-special curves, zero non-IC comparators). **Completion-mode scope**: the receipt records two distinct verification regimes — the hyperelliptic arms (§1, §2, §4) solve coordinate-only HECDLP instances and check $[\hat d] D_1 = D_2$ directly on $\operatorname{Jac}(C_3)(\mathbb{F}_p)$, whereas the plane-quartic arms (§3) check exact curve membership and 4-point collinearity of harvested line sections and solve a sparse linear system on the resulting sparsity pattern against a planted random assignment mod $1{,}000{,}000{,}007$ without $\operatorname{Jac}(Q_4)$ group-law arithmetic or target descent [pcc:unverified].

## 1. Primary Hyperelliptic Pure-IC Ladder (`p in {127, 257, 521, 1031, 2053}`, 4 seeds/rung)

Every primary arm solved `20/20` paired general ordinary instances (`Aut = {+-1}`, Cartier–Manin $p$-rank 3) with verified `[d_hat] D_1 == D_2` and $|\mathcal{B}|/\sqrt{r} \in [0.0058, 0.1000]$ [pcc:unverified].

| Pure-IC Arm | `p = 127` | `p = 257` | `p = 521` | `p = 1031` | `p = 2053` | $\beta_{\mathrm{tot}}$ ($R^2$) | $\beta_{\mathrm{LA}}$ ($R^2$) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Frozen-R2-ZeroCZ-BatchWalk` | 746,407 | 826,520 | 1,256,074 | 1,694,996 | 2,809,673 | 0.4840 (0.961) | 1.1247 (0.998) |
| `Frozen-R2-SplitEvenPade-D3` | 140,319 | 230,731 | 366,216 | 555,298 | 994,052 | 0.6892 (0.997) | 1.1056 (0.998) |
| `Frozen-R2-OddGrayCodeSieve-D3` | **49,706** | 81,249 | 149,170 | 294,053 | 697,174 | 0.9437 (0.988) | 1.3098 (0.998) |
| `Frozen-R2-OddGrayCodeSieve-GTTD` | 51,536 | **80,598** | **139,497** | **271,959** | **616,143** | 0.8876 (0.985) | 1.2182 (0.997) |
| `R3-L1-NTT-RemTree-M64-D3` | 1,336,324 | 1,660,961 | 3,004,696 | 6,876,621 | 18,870,770 | 0.9641 (0.946) | 1.1722 (0.998) |
| `R3-L2a-SplitEvenGraySieve-D3` | 108,693 | 158,855 | 288,159 | 575,895 | 1,298,722 | 0.8977 (0.981) | 1.1657 (0.997) |
| `R3-L2a-SplitEvenGraySieve-GTTD` | 95,847 | 131,141 | 233,205 | 427,504 | 907,418 | 0.8156 (0.979) | 1.1269 (0.998) |
| `R3-L2b-SplitEvenGrayPadeDeg3-D3` | 164,601 | 311,543 | 622,344 | 1,258,732 | 2,745,007 | 1.0097 (0.998) | 1.1652 (0.999) |
| `R3-L4a-BlockWiedemann-b4-D3` | 134,080 | 274,669 | 540,835 | 1,190,016 | 2,907,170 | 1.0950 (0.996) | 1.1856 (0.998) |
| `R3-L4a-BlockWiedemann-b4-GTTD` | 100,496 | 175,439 | 320,435 | 645,714 | 1,453,774 | 0.9551 (0.993) | **1.0766** (0.997) |

**Analysis of Lead R3-L2 (Fused Split-Even Gray-Code Padé Sieve)** [pcc:unverified]:
- `R3-L2a-SplitEvenGraySieve-GTTD` beats `Frozen-R2-SplitEvenPade-D3` across all 5 primes (`1.46x` at `p=127`, `1.76x` at `p=257`, `1.57x` at `p=521`, `1.30x` at `p=1031`, `1.10x` at `p=2053`), cutting split-stage FPM by **`2.55x..3.04x`** at `p = 127..521` (`24,370` vs `66,606`; `35,259` vs `107,346`; `64,990` vs `165,753`) by eliminating the `2*|FB|` family saturation bottleneck of 1-anchor linear sieving.
- `R3-L2b-SplitEvenGrayPadeDeg3-D3` (`2,745,007` FPM at `p=2053`) improves over Round 2's `R2-L1-PadeDeg3Norm` (`2,988,365`, `1.09x`) and beats `Frozen-R2-ZeroCZ-BatchWalk` (`2,809,673`) with zero Jacobian walk steps.
- Against `Frozen-R2-OddGrayCodeSieve-GTTD` (`616,143` FPM at `p=2053`), `R3-L2a-SplitEvenGraySieve-GTTD` (`907,418` FPM) narrows the Split-Even gap from `1.61x` (Round 2) to `1.47x` (`1.09x` in LA FPM: `543,829` vs `497,452`); the remaining split-stage gap (`261,260` vs `60,058`) is structurally explained by each split-even Gray-code sign state requiring a fresh Montgomery `batch_inv` of $w_c - r^{(1)}(X_c)$ (whereas odd-model $u(x_c)^{-1}$ is invariant across all 4 sign states!).

## 2. Lead R3-L1: Multi-Prime NTT + Newton-Reciprocal Remainder-Tree Crossover Sweep

Every single `(p, |FB|, M)` cell achieved **`100%` bit-for-bit classification parity** (`3,408 / 3,408` candidates) between `R3-L1-NTT-RemainderTree` and `Frozen-R2-Karatsuba-RemTree` [pcc:unverified].

| `(p, \|FB\|)` | `M` | Parity | NTT Setup FPM | R2 Setup FPM | NTT `FPM/cand` | R2 `FPM/cand` | `Zero-CZ` `FPM/cand` | NTT vs R2 Ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `(1031, 128)` | 16 | 16/16 | 6,091 | 6,091 | 1,051.6 | 1,062.6 | **39.8** | **1.010x** |
| `(1031, 128)` | 64 | 64/64 | 6,091 | 6,091 | 909.8 | 920.8 | **28.6** | **1.012x** |
| `(1031, 128)` | 256 | 256/256 | 6,091 | 6,091 | 1,198.0 | 1,155.5 | **33.1** | 0.965x |
| `(1031, 128)` | 512 | 512/512 | 6,091 | 6,091 | 1,354.8 | 1,363.0 | **30.5** | **1.006x** |
| `(2053, 256)` | 64 | 64/64 | 18,856 | 18,856 | 1,573.8 | 1,584.8 | **27.6** | **1.007x** |
| `(2053, 256)` | 512 | 512/512 | 18,856 | 18,856 | 2,017.2 | 2,025.8 | **28.0** | **1.004x** |
| `(4099, 512)` | 64 | 64/64 | 74,961 | 57,975 | 3,824.6 | 2,999.1 | **23.0** | 0.784x |
| `(4099, 512)` | 512 | 512/512 | 74,961 | 57,975 | 3,154.4 | 2,974.1 | **23.8** | 0.943x |
| `(16381, 1024)` | 16 | 16/16 | 229,304 | 177,216 | **17,387.7** | 18,148.9 | **42.4** | **1.044x** |
| `(16381, 1024)` | 64 | 64/64 | 229,304 | 177,216 | 6,996.3 | 6,566.0 | **33.0** | 0.939x |
| `(16381, 1024)` | 256 | 256/256 | 229,304 | 177,216 | 4,785.0 | 4,165.9 | **24.2** | 0.871x |
| `(16381, 1024)` | 512 | 512/512 | 229,304 | 177,216 | 4,942.0 | 4,373.9 | **27.4** | 0.885x |

**Exact Crossover Diagnosis** [pcc:unverified]:
- On standalone polynomial multiplication (`test_11`), our 2-prime NTT with precomputed stage twiddles crosses below single-prime Karatsuba by degree `1024` (and exceeds $10\times$ over naive $O(N^2)$ schoolbook).
- Inside a balanced binary remainder tree at `g = 3` (`|FB| <= 1024`), `R3-L1-NTT-RemTree` achieves `1.044x` over Round 2's Karatsuba tree at `(|FB|=1024, M=16)` (and `18.87M` vs `19.02M` E2E at `p=2053`), while staying within `0.87x..1.01x` at `M = 64..512` because internal subtrees of degree `<= 384` sit right at the 2-prime NTT vs single-prime Karatsuba boundary.
- Against `Frozen-R2-ZeroCZ` (`13.2..42.4 FPM/cand` across all 16 `(p, |FB|, M)` cells at $\deg u = 3$), remainder trees remain `~170x` more expensive per candidate even at `p = 16381, |FB| = 1024` — confirming that for low-genus ($g = 3$) index calculus, algebraic sieves and unrolled Zero-CZ dominate batch remainder trees until $|\mathcal{B}| \gtrsim 2^{14}$.

## 3. Lead R3-L3: Plane-Quartic Pointed-Line (`deg 4 -> deg 3`) Line-Section & Planted-LA Benchmark

Matching merged Round 2 (`PR #7417`), at each of the five primes the benchmark ran four smooth asymmetric plane-quartic fixtures (`60/60` executions across `Frozen-R2-PlaneQuartic-Diem2LP`, `R3-L3a-PointedLine-PencilSieve`, and `R3-L3b-PointedLine-FiniteDiffDeg3`). Every execution verified exact curve membership and 4-point collinearity for all harvested line sections, and then tested `SpanningTreeGttd` Wiedemann linear algebra on the harvested sparsity pattern using right-hand sides generated from a planted random assignment modulo `1,000,000,007` (`finalize_plane_quartic_la`, [src/plane_quartic_pencil.rs](src/plane_quartic_pencil.rs#L132-L261)) — with zero $\operatorname{Jac}(Q_4)$ group-law arithmetic, zero target descent, and no $[\hat d] D_1 = D_2$ divisor equality check. All `60/60` runs passed both collinearity and planted-LA checks [pcc:unverified].

| Prime `p` | `|FB|` | `R2-Diem` Rel / Total Benchmark FPM | `R3-L3a` Pencil Rel / Total Benchmark FPM | `R3-L3b` FD-Deg3 Total Benchmark FPM | `R3-L3a` Rel Speedup vs `R2-Diem` | `R3-L3a` Total Speedup vs `R2-Diem` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `127` | 30 | 48,492 / 73,202 | **17,206** / **44,108** | 163,005 | **2.818x** | **1.660x** |
| `257` | 42 | 75,613 / 109,093 | **25,316** / **67,448** | 355,085 | **2.987x** | **1.617x** |
| `521` | 60 | 136,001 / 201,010 | **42,200** / **125,782** | 801,865 | **3.223x** | **1.598x** |
| `1031` | 84 | 243,094 / 353,622 | **69,549** / **206,794** | 1,606,061 | **3.495x** | **1.710x** |
| `2053` | 118 | 428,787 / 612,633 | **120,967** / **366,388** | 3,307,278 | **3.545x** | **1.672x** |
| **OLS $\beta$ ($R^2$)** | — | `0.7798` (0.996) | **`0.7058` rel / `0.7698` tot** (0.997) | `1.0828` (0.999) | — | — |

**Apples-to-Apples Plane-Model Speedup & Open Hyperelliptic Comparison** [pcc:unverified]:
- Strictly apples-to-apples against `Frozen-R2-PlaneQuartic-Diem2LP` under the identical collinearity + planted-LA completion harness, shifting $Q(x_0 + u, y_0 + v, 1) = F_4 + F_3 + F_2 + F_1$ once per anchor $P_i \in \mathcal{B}$ and bucketing slopes $t_j = (y_j - y_i)/(x_j - x_i)$ via one Montgomery `batch_inv` reduces relation-harvest FPM by **`2.82x..3.55x`** (`120,967` vs `428,787` FPM at `p = 2053`) and total benchmark FPM by **`1.60x..1.71x`** (`366,388` vs `612,633` FPM at `p = 2053`), lowering the relation scaling slope to $\beta_{\mathrm{rel}} = 0.7058$ ($R^2 = 0.9957$) and total benchmark slope to $\beta_{\mathrm{tot}} = 0.7698$ ($R^2 = 0.9972$). Meanwhile, `R3-L3b` (`0 fmul` forward finite-difference sweep over all $p$ slopes per anchor) scales as $\beta = 1.0828$ because sweeping all $O(p^{3/2})$ pointed lines visits unhit slopes that `R3-L3a` skips via slope bucketing.
- **Unresolved Comparison vs Hyperelliptic DLP**: At `p = 2053`, the plane-quartic `R3-L3a` benchmark averaged `366,388` FPM, whereas the fastest hyperelliptic arm (`Frozen-R2-OddGrayCodeSieve-GTTD`) averaged `616,143` FPM while performing full coordinate-only $[\hat d] D_1 = D_2$ target descent on $\operatorname{Jac}(C_3)(\mathbb{F}_p)$. Because the two benchmarks have different completion conditions (planted-LA vs full coordinate-only target descent and Jacobian group verification), relative end-to-end DLP costs between plane-quartic and hyperelliptic models remain unresolved until genuine $\operatorname{Jac}(Q_4)$ arithmetic (e.g., Khuri–Makdisi representation on $K = \mathcal{O}(1)$ / $2K = \mathcal{O}(2)$) and coordinate-only target descent are implemented.

## 4. Lead R3-L4: `b = 4` Block Wiedemann & Order-Free Multi-Target (`K in {1, 4, 16}`) Descent

All `189/189` multi-target instances (`9/9` order recoveries with `r_or_none = None`, `p in {127, 257, 521}`, `K in {1, 4, 16}`, 3 seeds/rung) recovered exact $r = \operatorname{ord}(D_1)$ and verified `[d_k] D_1 == Q_k` [pcc:unverified].

| Prime `p` | Targets `K` | Verified | CRT Primes | BW Seq Passes vs Scalar | Rel + CRT FPM | Kernel BW FPM | Descent FPM | Total FPM | `FPM / target` | Amortization vs `K=1` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `127` | 1 | 3/3 | 6.0 | 29 vs 46 (`1.59x`) | 83,554 | 65,177 | 450 | 162,391 | 162,391 | 1.000x |
| `127` | 4 | 12/12 | 6.0 | 29 vs 46 (`1.59x`) | 83,554 | 65,177 | 2,003 | 182,664 | 45,666 | **3.556x** |
| `127` | 16 | 48/48 | 6.0 | 29 vs 46 (`1.59x`) | 83,554 | 65,177 | 8,563 | 265,053 | **16,566** | **9.803x** |
| `257` | 1 | 3/3 | 6.0 | 38 vs 70 (`1.84x`) | 165,564 | 119,546 | 567 | 320,182 | 320,182 | 1.000x |
| `257` | 4 | 12/12 | 6.0 | 38 vs 70 (`1.84x`) | 165,564 | 119,546 | 2,461 | 339,459 | 84,865 | **3.773x** |
| `257` | 16 | 48/48 | 6.0 | 38 vs 70 (`1.84x`) | 165,564 | 119,546 | 9,514 | 421,450 | **26,341** | **12.155x** |
| `521` | 1 | 3/3 | 8.0 | 50 vs 108 (`2.16x`) | 750,987 | 217,036 | 1,003 | 988,329 | 988,329 | 1.000x |
| `521` | 4 | 12/12 | 8.0 | 50 vs 108 (`2.16x`) | 750,987 | 217,036 | 2,997 | 1,019,753 | 254,938 | **3.877x** |
| `521` | 16 | 48/48 | 8.0 | 50 vs 108 (`2.16x`) | 750,987 | 217,036 | 12,759 | 1,141,273 | **71,330** | **13.856x** |

**Key Finding** [pcc:unverified]:
- On single-target (`K = 1`) sequential FPM, `b = 4` Block Wiedemann incurs `2.68x` LA FPM overhead vs scalar coordinate Wiedemann on `GTTD` at `p = 2053` (`1,335,083` vs `497,452`) while cutting sequential `SpMV` latency depth by `1.59x..2.16x` at `p = 127..521` (approaching `~3.2x` as $n \to \infty$) AND recovering the **entire** FB discrete-log vector $\ell \in (\mathbb{Z}/r\mathbb{Z})^{|\mathcal{B}|}$ (with flatter LA scaling slope $\beta_{\mathrm{LA}} = 1.0766$ vs `1.2182` for scalar!).
- In **Order-Free Multi-Target HECDLP (`r = None`)**, sharing one cold relation harvest + one 60-bit CRT order recovery + one `b = 4` Block Wiedemann full-kernel solve across $K = 16$ targets amortizes cost by **`9.80x..13.86x`**, bringing per-target FPM at `p = 521` down to **`71,330` FPM** (`1.96x` below known-order single-target `Frozen-R2-OddGrayCodeSieve-GTTD`'s `139,497` FPM, with only **`797` FPM/target** of algebraic descent!).

## 5. Controls & Verification Gates

- **Curve-eligibility rejections**: `11/11` excluded families rejected (`j = 0`, `j = 1728`, singular/anomalous/supersingular/low-$k$ elliptic; isotrivial $x^7+a$, $x^7+ax$, involution-symmetric, singular septic; Fermat plane quartic) [pcc:unverified].
- **Independent-seed paired A/A control**: across all `4` paired `p = 257` instances on randomized walk + Wiedemann (`Frozen-R2-ZeroCZ-BatchWalk`, distinct seed groups A vs B), mean ratio = `1.002707` (relative diff `0.27%`) [pcc:unverified].
- **Negative controls**: `4/4` cleanly rejected [pcc:unverified].
- **Identical-seed bitwise deterministic replay**: exact match on both `solve(...)` and `--out` campaign JSON replay (`37,102` bytes, `0` bytes diff) [pcc:unverified].
- **KB & Lab Citations**: `source:2d3669196affd19d5c651097061df1a6`, `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, Round-1 PR `#6925` (`crypto#7208..#7314`), Round-2 PR `#7417` (`crypto#7436..#7443`, `workspace#481`).
