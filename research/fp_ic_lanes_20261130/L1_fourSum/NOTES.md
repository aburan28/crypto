# L1: the four-sum query R ∈ S2 + S2 (lane L1, 2026-11-30)

Lane L1 of the four-lane push (`research/fp_ic_lanes_20261130/`, tracking PR #5859).
Every number in this file is **[pcc:unverified]**: development checks on a shared
4 vCPU container. They are not admitted runs, leaderboard rows or `benchmarks/` rows.
No EKS run, no S3, no bench record. No novelty claim is made. The research-kb MCP server
was not available in this runtime, and the sibling crypto-autoresearcher checkout (lead
atlas) is not on disk. Prior work was checked by direct reads of
`research/fp_ic_p25_20261129/{LEDGER.md, report/REPORT.md, leads/d_engine/RESULTS.md}`
and `research/m61_p25_ic_20261129/REPORT.md` §2–§6 (M1–M17).

## 0. Answer

{{ANSWER}}

## 1. The sub-problem and the cost model

Factor base of B = r^β x-coordinate points. S2 is the signed pair spectrum, D = 2B(B−1)
entries. Today each residual R probes all D entries (θ = 1, `mitm_four_fast.rs`). LEDGER
K5: with per-residual cost D^θ and θ independent of β, e = 2/(5 − 2θ).

Batched form, which is what index calculus actually needs: about B relations from any
residuals with known logs. One baseline residual yields y ≈ 16·C(B,4)/r ≈ D²/(6r)
relations. A batched method is charged its total adds per relation c_rel. Its
**amortised θ** is defined by c_rel·y = D^θ: the cost per *baseline-equivalent residual*.
The baseline gives D exactly.

**Generic floor (derived, standard birthday argument, not formalised).** In the generic
group model, an algorithm learns a relation only from an equality between two computed
elements. T group operations produce O(T²/r) equalities in expectation, so B relations
need T = Ω(√(rB)). Then c_rel ≥ √(r/B) and, at r = B^(1/β),

  θ_generic(β) = 7/4 − 1/(4β):  β = 1/3 → 1;  β = 1/4 → 3/4;  β = 1/5 → 1/2.

The full probe (θ = 1) is generically optimal only at β = 1/3, which is its own optimum
(2/3). At β = 1/5 the generic floor is θ = 1/2, i.e. relation phase r^(3/5). Route A
(θ = 0, e = 2/5) needs a further factor B = r^(1/5) **below the generic floor**: a
relation rate per operation above the birthday rate T²/r. Only a non-generic membership
test can supply that.

## 2. Candidate mechanisms with cost ledgers

β is the base exponent and costs are counted adds (group operations) unless stated.
"Setup" includes every materialised table. "Misses" means work on residuals or
collisions that yield nothing.

| # | Mechanism | Setup | Per residual / per relation (misses incl.) | Memory | Resulting exponent | Prior failure it matches | Verdict |
|---|---|---|---|---|---|---|---|
| N1 | **Secant incidence.** R ∈ S2+S2 ⟺ R lies on a secant of −S2 ⊂ A²(F_p). Fix R: the slope map a ↦ (y_a+y_R)/(x_a−x_R) has a collision. Fix the pair (a,b): λ_R(a)=λ_R(b) is *linear* in (x_R,y_R), so this is Hopcroft's point–line incidence with D²/2 implicit lines | D (slopes need R, so nothing useful) | D: element distinctness on D slopes, refusals included. Offline Hopcroft (Q^(2/3)L^(2/3)) needs cuttings, i.e. an order, and F_p has none. Fourier incidence counting over F_p² costs p² | D | θ = 1, e = 2/3 | M12 (projection from R, pencil multiplicities), planar 2+2 form | analysed failure |
| N2 | **Fiat–Naor / Hellman 3SUM-indexing** on f(i,j) = x(s_i+s_j), domain N_f = D²/2 ≈ 2B⁴ | ≥ N_f = 2B⁴ (r^(4/5) at β=1/5, ≥ r at β ≥ 1/4) | Hellman TM² ≈ N_f²: with M ≤ D, T ≈ D² per residual; Fiat–Naor S³T ≈ N⁶ (N = D): at S = D, T = D³ | ≤ D | setup alone exceeds the r^(2/5) budget; online worse than θ = 1 | table class of LEDGER §4 (S·T² ≳ r), M2 | analysed failure: the hidden setup restores more than θ = 1 |
| N3 | **Summation-polynomial / resultant filters.** P_X2(v) = ∏_{w∈X2}(v−w). R decomposes ⟺ ∏_{a∈S2} P_X2(x(R−a)) = 0 (multipoint evaluation). Batched form: H(z) vanishing on X4 = x(S2+S2) | D log²D (P_X2); for H: degree ≈ D²/2, which means listing S4: B⁴ adds | single: D log²D (θ = 1+o(1)); batched: one evaluation of H per residual after a B⁴ build | D, or B⁴ for H | θ ≥ 1; batched setup and memory ≈ r at β = 1/4 | M4 (eliminant Φ₂ of degree 2B²), d_engine P1 (Lucas resultant, BM complexity d/2) | analysed failure |
| N4 | **Known-log residual pairs, explicit MITM.** Residuals U_k + U_l from a table of K known-log points; collide the lists {U_k + a} and {−U_l − b}, both of size K·D | K scalar mults | relations (KD)²/r, so KD = √(rB) in total: c_rel ≈ √(r/B) | √(rB) = r^(3/5) at β=1/5 | relation phase r^((1+β)/2), but memory r^(3/5) breaks the r^(2/5) budget | d_engine P2 "one-sided join" (3/5 at β=1/5) | exponent already recorded; violates the memory budget |
| N5 | **Parallel collision search (van Oorschot–Wiener) over {U_t + a}**, U_t = V_{t1}+W_{t2} with known logs, a ∈ S2, domain ≈ 4r. Every true x-collision U+a = ±(U'+b) is a weight-≤4 relation with a known right-hand side. No per-residual refusal is needed | S2 table D/2 adds + 2(K1+K2) scalar mults, K1K2 ≈ 4r/D, so r^((1−2β)/2)·log r | 2 adds per step; c_rel ≈ c·√(r/B) with fakes, duplicates and the locate walks included | D + K1 + K2 + O(B) distinguished points | relation phase r^((1+β)/2). θ_amortised = 7/4 − 1/(4β) attains the generic floor. e(β) = max((1+β)/2, 2β) ≥ 1/2, and → 1/2 only as β → 0, where the method *is* rho | not in M1–M17; exponent equals d_engine P2 at β = 1/5. This implements it in O(D) memory and measures it | **implemented, measured** (§3). Generic and dominated by rho at every β |
| N6 | **Approximately additive coordinate bucketing.** A polylog map φ: E → Z/m with φ(P+Q) ≈ φ(P)+φ(Q). Bucket S2 by φ and probe only the bucket φ(R)−φ(a) | D | D/m per residual, θ = 1 − log m / log D | D | would reach θ → 0 at m ≈ D | d_engine toy (|z| ≤ 2.41, null); for prime r such a φ is a partial-dlog (hardcore-bit) oracle | reduces to ECDLP hardness; no candidate exists |

Batched k-SUM via FFT or characters needs the isomorphism E(F_p) ≅ Z/r, i.e. the
logarithm (M11). The vOW/MITM pair N4 and N5 is the generic batch-k-SUM route, and §1
shows it cannot pass θ_generic(β).

## 3. Prototype and measurements (N5 against the full probe)

Code: `native/` (Rust, no dependencies, one thread), binary `l1foursum`; `run_grid.sh`
(frozen grid); `analyze.py` (fits, bootstrap, figure). Raw data: `raw/grid.jsonl` (one
JSON line per run) and `raw/summary.json`.

- Curve y² = x³ − 3x + 40 over the first prime p > 2^k with p ≡ 3 (mod 4) and prime
  group order r. Primes: {{PRIMES}}.
- Base: points with the smallest x ≥ 2, so logs are unknown. Target T = dG with d planted
  from seed stream 1.
- **Baseline arm (`base`)**: materialised signed S2 with an x-index. Each residual
  R = uG + vT probes all D entries (counted as D adds, batch-inverted) plus its scalar
  mults.
- **Candidate arm (`vow`)**: N5 with domain ≈ 4r, mean trail length √(r/B)/4.
- **Correctness control (both arms)**: every relation is re-checked as a group identity
  Σ c_i P_i = (RHS point) by independent, uncounted point arithmetic. Collection then
  continues until a mod-r elimination determines d, which must equal the planted d. The
  exception is base at 40 bits, which is capped at 32 relations and gives only a
  per-relation cost.
- Seed panel 1..5 per cell, frozen in `run_grid.sh` before any run. Seed streams:
  1 = d, 2 = baseline residuals, 3 = vOW tables, salt and start points. Three β values
  (1/5, 1/4, 1/3) × 5 or 6 sizes × 2 arms × 5 seeds.
- Metric: counted adds. Hash probes and DP-table operations are recorded separately.
  Wall time is not a metric because the host is shared.

{{RESULTS}}

![per-residual cost vs D and relation phase vs r](fig_theta.png)

(SVG: `fig_theta.svg`.)

## 4. Adversarial review of N5 (hidden costs)

{{ADVERSARIAL}}

## 5. Verdict

{{VERDICT}}

## 6. Open threads

{{OPEN}}

## Reproduce

```
cd research/fp_ic_lanes_20261130/L1_fourSum/native
CARGO_TARGET_DIR=/tmp/L1/target cargo build --release
cd .. && ./run_grid.sh && python3 analyze.py   # analyze.py uses matplotlib (pip --target /tmp/L1/pylib)
```
