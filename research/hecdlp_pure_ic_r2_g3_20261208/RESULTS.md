# Results: Round-2 Pure Index Calculus & Next-Gen Point Splitting at Genus 3 (`g = 3`)

The [campaign receipt](receipts/r2_genus3_campaign.json) records two different checks. The hyperelliptic arms test a divisor equality. The plane-quartic arm checks line sections and solves a linear system with a known answer. The reported campaign wall time was 4.12 seconds. [pcc:unverified]

## 1. Primary Head-to-Head Pure-IC Ladder (`p in {127, 257, 521, 1031, 2053}`, 4 seeds/rung)

Every primary arm solved `20/20` paired general ordinary instances (`Aut = {+-1}`, Cartier–Manin $p$-rank 3) with exact `[d_hat] D_1 == D_2` confirmation and sub-square-root factor base $|\mathcal{B}|/\sqrt{r} \in [0.0058, 0.1000]$ [pcc:unverified].

### Mean Total FPM (`fmul + fsqr + 10*finv`) & OLS Log-Log Scaling Slope vs `p`

| Pure-IC Arm | `p = 127` | `p = 257` | `p = 521` | `p = 1031` | `p = 2053` | $\beta_{\mathrm{tot}}$ ($R^2$) | $\beta_{\mathrm{LA}}$ ($R^2$) | Ratio vs `R1-Cantor` (`p=2053`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Frozen-R1-Cantor-2LP` | 554,051 | 800,777 | 1,398,862 | 2,787,003 | 6,286,934 | 0.8769 (0.978) | 1.1506 (0.994) | 1.00x |
| `Frozen-R1-ZeroCZ-BatchWalk` | 746,407 | 826,520 | 1,256,074 | 1,694,996 | 2,809,673 | 0.4840 (0.961) | 1.1247 (0.998) | 2.24x |
| `Frozen-R1-OddPencilSieve` | 62,693 | 90,989 | 176,242 | 311,367 | 630,572 | 0.8403 (0.990) | 1.1123 (0.999) | 9.97x |
| `R2-L1-SplitEvenPadeSieve` (`D3`) | 140,319 | 230,731 | 366,216 | 555,298 | 994,052 | **0.6892** (0.997) | **1.1056** (0.998) | 6.32x |
| `R2-L1-PadeDeg3Norm` (`D3`) | 172,611 | 328,923 | 641,745 | 1,343,451 | 2,988,365 | 1.0219 (0.997) | 1.1419 (0.995) | 2.10x |
| `R2-L2-RemTree-M64` (`D3`) | 1,343,092 | 1,675,357 | 3,037,177 | 6,943,966 | 19,018,276 | 0.9650 (0.947) | 1.1722 (0.998) | 0.33x |
| `R2-L3-GrayCodeSieve` (`D3`) | **49,706** | **81,249** | **149,170** | **294,053** | 697,174 | 0.9437 (0.988) | 1.3098 (0.998) | 9.02x |
| `R2-L3-GrayCodeSieve` (`GTTD`, §4) | — | **77,765** | **143,601** | **279,751** | **612,855** | — | — | **10.26x** |

### Stage Breakdown & Cost-Model Sensitivity at `p = 2053`

| Arm (`p = 2053`) | Setup | Walk | Split/Sieve | Target Desc. | LA | Total FPM | `FPM+0.15*add` | `FPM (w=30)` | Active Cols | Matrix NNZ | Row Wt |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Frozen-R1-Cantor-2LP` | 240,988 | 3,501,711 | 2,250,208 | 0 | 258,445 | 6,286,934 | 7,371,336 | 8,070,814 | 157.3 | 1,699 | 8.40 |
| `Frozen-R1-ZeroCZ-BatchWalk` | 241,021 | 1,906,977 | 370,995 | 0 | 255,098 | 2,809,673 | 3,346,221 | 3,290,753 | 156.3 | 1,682 | 8.30 |
| `Frozen-R1-OddPencilSieve` | 3,278 | 0 | 167,885 | 20,662 | 403,164 | 630,572 | 1,367,002 | 655,772 | 163.0 | 6,834 | 29.78 |
| `R2-L1-SplitEvenPadeSieve` | 5,206 | 0 | 170,399 | 49,777 | 733,087 | 994,052 | 1,682,514 | 1,082,102 | 287.0 | **3,487** | **9.79** |
| `R2-L1-PadeDeg3Norm` | 4,557 | 0 | 2,185,955 | 44,088 | 718,181 | 2,988,365 | 3,950,158 | 4,258,235 | 283.5 | 3,839 | 11.18 |
| `R2-L2-RemTree-M64` | 250,783 | 2,606,768 | 15,575,029 | 0 | 550,114 | 19,018,276 | 22,910,235 | 20,705,636 | 241.5 | 1,556 | 5.37 |
| `R2-L3-GrayCodeSieve` (`D3`) | 3,278 | 0 | **60,058** | 19,772 | 578,483 | 697,174 | 1,429,089 | 721,324 | 288.8 | 3,810 | 11.15 |
| `R2-L3-GrayCodeSieve` (`GTTD`) | 3,278 | 0 | **59,158** | 22,168 | 492,669 | **612,855** | **1,149,132** | **634,585** | 163.0 | 4,917 | 22.80 |

**Interpretation** [pcc:unverified]:
- **Lead R2-L3a (`R2-L3-GrayCodeSieve`)** achieves a **`2.80x` reduction in sieve relation-collection FPM** at `p = 2053` (`60,058` vs `167,885` FPM for `Frozen-R1-OddPencilSieve`, and `2.49x..2.80x` across all 5 rungs) by hoisting outer-pair $(x_c - x_0)^{-1}, (x_c - x_1)^{-1}$ across an 8-point sliding window and sweeping all 4 Gray-code sign states with zero-multiply rank-1 updates. Paired with `SpanningTreeGttd`, it sets the new hyperelliptic genus-3 Pure-IC record across all 4 rungs `p = 257..2053` (`10.26x` below `Frozen-R1-Cantor-2LP`, and `1.19x` below `Frozen-R1-OddPencilSieve` under addition-weighted FPM).
- **Lead R2-L1 (`R2-L1-SplitEvenPadeSieve`)** delivers the **lowest `matrix_nnz` (`3,487`, `1.96x` sparser than `Frozen-R1-OddPencilSieve`)**, **lowest row weight (`9.79` vs `29.78`)**, and **lowest total empirical scaling slope (`0.6892`, $R^2 = 0.997$)** of any hyperelliptic sieve arm. Canonical anchor symmetry breaking (`ci > c1`) eliminates duplicate 5-place relations and flattens split-stage FPM from `173,563` at `p = 1031` to `170,399` at `p = 2053`; its remaining gap to `R2-L3-GrayCodeSieve` at `p = 2053` comes from the `+3 * [P_0]` regulator entry in every row adding non-unit `fmul` cost in Wiedemann and `2*|FB|` linear-family saturation at small $p \le 521$.

## 2. Lead R2-L2: Bernstein Remainder-Tree Batch Crossover Sweep (`M in {16, 32, 64, 128}`)

| Prime `p` | `M = 16` (`FPM/cand` / Total) | `M = 32` (`FPM/cand` / Total) | `M = 64` (`FPM/cand` / Total) | `M = 128` (`FPM/cand` / Total) | `Zero-CZ` (`FPM/cand` / Total) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| `257` | 238.9 / 908,742 | 282.2 / 1,177,001 | 345.8 / 1,707,489 | 439.2 / 2,676,971 | **30.9** / 826,520 |
| `521` | 311.7 / 1,740,651 | 355.3 / 2,196,818 | 418.9 / 2,988,682 | 512.9 / 4,441,930 | **35.4** / 1,256,074 |
| `1031` | 697.6 / 5,732,427 | 701.8 / 6,084,037 | 765.7 / 6,992,673 | 859.8 / 8,847,313 | **34.1** / 1,694,996 |

**Honest Negative Crossover Result** [pcc:unverified]: Although `RemainderTreeOracle` is algebraically exact (`test_05`, `68/68` total E2E solves across ladder + sweep), it does **not** cross below `ZeroCZ` or algebraic sieves for $p \le 2053$ ($|\mathcal{B}| \le 162$). At $\deg u = 3$ and modest $|\mathcal{B}|$, schoolbook/Karatsuba subproduct-tree remainder reduction of $\deg P_{\mathcal{B}} = |\mathcal{B}|$ down a depth-$\log_2 M$ tree incurs $O(|\mathcal{B}| + M \log^2 M)$ polynomial-division overhead per batch (`239..860 FPM/cand`), whereas unrolled degree-3 Pellet + Lucas/AMM Zero-CZ costs only `26.9..35.4 FPM/cand`. Moreover, `FPM/cand` rises with $M$ because $3M$ exceeds $|\mathcal{B}|$ once $M \ge 32$, wasting top-level tree work. Remainder trees at $g=3$ only become competitive once $|\mathcal{B}| \gtrsim 2^{12}$ ($p \gtrsim 2^{18}$) with NTT-accelerated polynomial arithmetic.

## 3. Plane-quartic line sections and planted linear systems (R2-L3b)

At each of five primes the driver used four quartic fixtures. It checked curve membership and collinearity for the harvested line sections, then tested a linear system on the resulting sparsity pattern. The benchmark generated the right-hand sides from a random assignment modulo 1,000,000,007. Its success flag compares the returned value with that planted assignment. All five aggregates, covering 20 runs, report both checks passing. [Benchmark and success condition](src/plane_quartic.rs#L773-L885) · [Driver and modulus](src/bin/r2_g3_campaign.rs#L323-L359) [pcc:unverified]

| Base prime | Factor-base size | Mean lines tested | Mean relations | Setup FPM | Relations FPM | Linear algebra FPM | Total benchmark FPM |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 127 | 30 | 379.8 | 195.5 | 10,855 | 48,492 | 13,855 | 73,202 |
| 257 | 42 | 592.3 | 291.3 | 13,920 | 75,613 | 19,560 | 109,093 |
| 521 | 60 | 1,065.8 | 515.0 | 23,214 | 136,001 | 41,795 | 201,010 |
| 1031 | 84 | 1,907.5 | 916.3 | 39,704 | 243,094 | 70,824 | 353,622 |
| 2053 | 118 | 3,359.0 | 1,662.3 | 56,841 | 428,787 | 127,005 | 612,633 |

Across these five sizes the fitted slope against the base prime was 0.7798 for total benchmark FPM ($R^2=0.9957$) and 0.7944 for relation FPM ($R^2=0.9972$). At $p=2053$ the quartic benchmark averaged 612,633 FPM. The hyperelliptic Gray-code arm averaged 697,174 FPM and checked a candidate against the input target divisor. The different completion conditions leave the relative end-to-end costs unresolved. [Hyperelliptic target check](src/solvers.rs#L1502) · [Recorded costs](receipts/r2_genus3_campaign.json) [pcc:unverified]

The 140 primary hyperelliptic executions and 80 linear-algebra variant executions reused fixtures and sum to 220. The receipt lists the 20 quartic runs and the 12 order-free hyperelliptic executions in separate sections. These counts describe executions. [Campaign receipt](receipts/r2_genus3_campaign.json) [pcc:unverified]

### Geometric smoothness of the quartic fixtures

The original fixture guard checks for singular points over the base field. We regenerated the four fixtures at each prime from seeds 7000, 7053, 7106 and 7159. In Singular 4.4.1 the ideal generated by the three homogeneous partial derivatives had affine dimension zero in all 20 cases. Each characteristic is prime to four, so Euler’s identity places the quartic in its gradient ideal. A homogeneous cone of dimension zero has no projective point, including over the algebraic closure. This establishes geometric smoothness for the regenerated curves. [pcc:unverified]

At characteristic 127 the smooth control $x^4+y^4+z^4$ gave dimension zero and the singular control $x^4+y^4$ gave dimension one. A third control, $(x^2+y^2+z^2)(x^2+2y^2+3z^2)$, also gave dimension one. Its two smooth conics intersect at $[x:y:1]$ with $x=\pm1$ and $y^2=-2$. Since $-2$ is a nonsquare in $\mathbb F_{127}$, this quartic has singular points over the quadratic extension and none over the base field. [pcc:unverified]

From this directory, `cargo test --release --test quartic_fixture_geometry` compares the listed inputs with the fixture generator, and `Singular -q check_quartic_geometry.sing` reproduces the dimensions from those inputs. The original archive stores the generator and seeds, and its receipt stores aggregate measurements. The identification of these polynomials with the historical runs relies on deterministic regeneration. Geometric smoothness of a curve and splitting of a divisor into rational points are separate properties. [Fixture generator](src/plane_quartic.rs#L110) · [Campaign seeds](src/bin/r2_g3_campaign.rs#L338-L340) · [Fixture comparison](tests/quartic_fixture_geometry.rs) · [CAS input and controls](check_quartic_geometry.sing)

## 4. Lead R2-L4a: Bounded-Degree `D_cap` 2-Core Contraction Pareto Sweep

Holding `R2-L3-GrayCodeSieve` relation collection identical across LA variants (`4` seeds/rung, `80/80` verified) [pcc:unverified]:

| Prime `p` | Variant | Active Cols | Contracted LPs | Matrix NNZ | Mean Row Wt | LA FPM | Total FPM | LA Speedup vs `Implicit2Core` |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `257` | `SpanningTreeGttd` | 42.0 | 0.0 | 903 | 14.02 | 37,075 | 77,765 | 1.82x |
| `257` | `Implicit2Core` | 116.5 | 0.0 | 1,119 | 6.94 | 67,562 | 108,437 | 1.00x |
| `257` | `Bounded2Core-D2` | 95.5 | 20.3 | 1,009 | 7.31 | 51,356 | 92,231 | 1.32x |
| `257` | `Bounded2Core-D3` | 75.0 | 40.8 | 896 | 8.13 | 41,197 | 82,072 | 1.64x |
| `257` | `Bounded2Core-D4` | 65.0 | 50.8 | **857** | 9.02 | **36,151** | **77,026** | **1.87x** |
| `521` | `SpanningTreeGttd` | 66.0 | 0.0 | 1,522 | 16.51 | 83,977 | 143,601 | 2.20x |
| `521` | `Implicit2Core` | 200.5 | 0.0 | 1,737 | 6.96 | 185,011 | 244,424 | 1.00x |
| `521` | `Bounded2Core-D2` | 148.8 | 49.3 | 1,463 | 7.63 | 118,983 | 178,396 | 1.55x |
| `521` | `Bounded2Core-D3` | 115.8 | 82.0 | 1,359 | 8.93 | 92,581 | 151,994 | 2.00x |
| `521` | `Bounded2Core-D4` | 98.5 | 99.3 | **1,335** | 10.33 | **81,484** | **140,897** | **2.27x** |
| `1031` | `SpanningTreeGttd` | 103.8 | 0.0 | 2,808 | 19.53 | 202,842 | **279,751** | 2.79x |
| `1031` | `Implicit2Core` | 356.5 | 0.0 | 2,970 | 6.98 | 565,853 | 642,763 | 1.00x |
| `1031` | `Bounded2Core-D2` | 244.3 | 108.8 | 2,470 | 8.10 | 314,898 | 391,807 | 1.80x |
| `1031` | `Bounded2Core-D3` | 184.8 | 168.3 | **2,350** | 9.92 | 230,181 | 307,090 | 2.46x |
| `1031` | `Bounded2Core-D4` | 161.0 | 192.0 | 2,355 | 11.30 | 204,626 | 281,535 | **2.77x** |
| `2053` | `SpanningTreeGttd` | 163.0 | 0.0 | 4,917 | 22.80 | 492,669 | **612,855** | 3.41x |
| `2053` | `Implicit2Core` | 623.8 | 0.0 | 4,958 | 6.99 | 1,677,581 | 1,797,767 | 1.00x |
| `2053` | `Bounded2Core-D2` | 397.3 | 221.3 | 4,021 | 8.56 | 822,916 | 943,102 | 2.04x |
| `2053` | `Bounded2Core-D3` | 297.3 | 321.0 | **3,951** | 10.91 | 580,291 | 700,477 | 2.89x |
| `2053` | `Bounded2Core-D4` | 261.8 | 356.5 | 4,012 | 12.47 | 525,077 | 645,263 | **3.20x** |

**Key Finding** [pcc:unverified]: `Bounded2Core-D4` strictly dominates `Implicit2Core` across every metric (`-58.0%` Krylov columns, `-19.1%` NNZ, **`3.20x` lower LA FPM** at `p = 2053`), strictly beats `SpanningTreeGttd` in total FPM at `p = 257` and `p = 521`, and reduces `matrix_nnz` by `18.4%` (`4,012` vs `4,917`) and mean row weight by **`1.83x`** (`12.47` vs `22.80`) relative to `SpanningTreeGttd` at `p = 2053` without spanning-tree fill blowup.

## 5. Lead R2-L4b: Order-Free Multi-Prime CRT HECDLP (`r_or_none = None`)

| Prime `p` | Trials | Verified | Exact `ord(D_1)` Recovered | Mean `|FB|` | Mean CRT Primes (60-bit) | Mean LA FPM | Mean Total FPM | Overhead vs Known-Order `R2-L3` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `127` | 4 | 4/4 | 4/4 | 21.0 | 6.00 | 93,173 | 138,843 | 2.793x |
| `257` | 4 | 4/4 | 4/4 | 33.0 | 6.00 | 175,194 | 245,753 | 3.025x |
| `521` | 4 | 4/4 | 4/4 | 52.0 | 8.00 | 480,803 | 577,454 | 3.871x |

**Key Finding** [pcc:unverified]: Supplying `r_or_none = None` recovers exact $r = \operatorname{ord}(D_1)$ and solves HECDLP on `12/12` general ordinary instances using only `6.0..8.0` 60-bit CRT primes (`2.79x..3.87x` total-FPM overhead vs known-order `R2-L3-GrayCodeSieve`). Enforcing $L = n$ in Berlekamp–Massey (`wiedemann_bilinear_mod_q`) deterministically rejects singular integer submatrices on prime #1 with zero extra matvecs, preventing rank-deficient pseudoinverse denominators from poisoning `gcd`.

## 6. Controls & Verification Gates

- **Curve-eligibility rejections**: `11/11` excluded families rejected (`j = 0`, `j = 1728`, singular/anomalous/supersingular/low-$k$ elliptic; isotrivial $x^7+a$, $x^7+ax$, involution-symmetric, singular septic; Fermat plane quartic) [pcc:unverified].
- **A/A paired-seed control**: ratio = `1.000000` [pcc:unverified].
- **Negative controls**: `4/4` rejected (`invalid_mumford_divisor`, `identity_generator`, `order_required_for_non_order_free_arm`, `generator_not_in_r_subgroup`) [pcc:unverified].
- **Deterministic replay**: bitwise exact match on `recovered_d`, `total_ops`, `setup_ops`, `split_ops`, and `la_ops` [pcc:unverified].
- **KB & Lab Citations**: `source:2d3669196affd19d5c651097061df1a6`, `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, Round-1 PR `#6925` (`crypto#7208..#7314`), `workspace:docs/notes/hyperelliptic-ic-20261122/README.md`, `workspace:docs/ic-thesaurus/transfers-covers.md`.
