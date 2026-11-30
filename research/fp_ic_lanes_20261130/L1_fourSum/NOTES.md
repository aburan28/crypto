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

**No non-generic sublinear query was found.** All six candidates (§2) reduce to a
recorded failure (M4, M11, M12, the table bound, the d_engine round) or to the generic
batched floor. The one mechanism that measurably lowers θ is generic. It is parallel
collision search over known-log shifts of S2 (N5).

- **Measured amortised θ** at β = 1/5: **0.469 [0.449, 0.487]** (95% bootstrap interval,
  6 sizes, D = 480 to 130,560, 5 seeds each) [pcc:unverified].
- The full-probe baseline measures 0.982 [0.961, 1.004].
- The derived generic floor is θ_generic(β) = 7/4 − 1/(4β), which is 1/2 at β = 1/5.
- At β = 1/4, N5 measures 0.707 [0.676, 0.730] against a predicted 0.75.
- At β = 1/3 (control), N5 measures 0.985 [0.976, 0.993] against a predicted 1, i.e. no
  gain at the baseline's own optimum.
- The direct per-relation law c_rel = c·√(r/B) holds with c = 3.7 to 4.6, flat over every
  size and β.

It is not a route to 2/5 or below rho. Because θ depends on β, the formula
e = 2/(5 − 2θ) does not apply. The relation phase is r^((1+β)/2) (measured slope 0.563
[0.558, 0.569] at β = 1/5, theory 0.6), so e(β) = max((1+β)/2, 2β) ≥ 1/2. It reaches 1/2
only as β → 0, where the method *is* rho. That limit is a relabelling, not an
improvement.

Measured against the nominal rho count 1.25√r, N5 costs 22× to 50× (β = 1/5, 20 to 40
bits), and the ratio grows as √B. The full probe costs 161× to 10,509× (counting B
relations). The binding requirement is now sharper: a 2/5 engine must beat the
*generic* floor θ = 1/2 by a further factor B = r^(1/5) at β = 1/5.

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
  group order r. Primes: 18 bits p=263519 r=263369; 20 bits p=1048867 r=1047551; 21 bits p=2102531 r=2102753; 24 bits p=16777291 r=16773299; 27 bits p=134218967 r=134226479; 28 bits p=268436759 r=268440979; 30 bits p=1073743243 r=1073752517; 32 bits p=4294967687 r=4294939709; 36 bits p=68719484831 r=68719634611; 40 bits p=1099511628359 r=1099510541267.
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

**Correctness [pcc:unverified].**
- 160 runs and 37,396 relations, all verified as group identities (0 failures).
- 155 of 155 runs that collected to completion recovered the planted d. The 5 capped runs
  are base at 40 bits.
- No run errored.
- File hashes: `raw/grid.jsonl` sha256 `64b167e0…2527`, `run_grid.sh` `894cd2cd…728a`,
  `native/src/main.rs` `6b434648…ed4e`.

**Fits (`raw/summary.json`; OLS on all seed points; 95% interval from 4000 bootstraps of
seeds within each size, rng seed 20261130).**

| β | arm | sizes | θ (adds per baseline-equivalent residual vs D) | θ predicted | relation-phase slope in r (setup + collection, solved runs) | predicted |
|---|---|---|---|---|---|---|
| 1/5 | base | 20–40 bits (B 16–256) | 0.982 [0.961, 1.004] | 1 | 0.801 [0.791, 0.810] (20–36 bits) | 1 − β = 0.8 |
| 1/5 | vow | 20–40 bits | **0.469 [0.449, 0.487]** | 0.5 | 0.563 [0.558, 0.569] | (1+β)/2 = 0.6 |
| 1/4 | base | 20–36 bits (B 32–512) | 0.996 [0.978, 1.015] | 1 | 0.755 [0.748, 0.764] | 0.75 |
| 1/4 | vow | 20–36 bits | 0.707 [0.676, 0.730] | 0.75 | 0.595 [0.581, 0.605] | 0.625 |
| 1/3 | base | 18–30 bits (B 64–1024) | 0.998 [0.984, 1.010] | 1 | 0.668 [0.668, 0.668] | 2/3 |
| 1/3 | vow | 18–30 bits | 0.985 [0.976, 0.993] | 1 | 0.662 [0.658, 0.667] | 2/3 |

**Means per cell at β = 1/5.** c_rel is adds per relation and y_b is baseline relations
per residual.

| bits | B | D | y_b | base c_rel | vow c_rel | vow c_rel/√(r/B) | vow total / (1.25√r) | base (B relations) / (1.25√r) |
|---|---|---|---|---|---|---|---|---|
| 20 | 16 | 480 | 0.0417 | 1.29e4 | 1.03e3 | 4.02 | 21.7 | 161 |
| 24 | 28 | 1512 | 0.0303 | 5.25e4 | 3.08e3 | 3.98 | 23.0 | 287 |
| 28 | 49 | 4704 | 0.0139 | 3.45e5 | 1.07e4 | 4.56 | 29.4 | 825 |
| 32 | 84 | 13944 | 0.00746 | 1.88e6 | 2.86e4 | 3.99 | 31.4 | 1930 |
| 36 | 147 | 42924 | 0.00449 | 9.58e6 | 9.33e4 | 4.31 | 42.8 | 4298 |
| 40 | 256 | 130560 | 0.00243 | 5.38e7 | 2.59e5 | 3.95 | 50.4 | 10509 (32-relation cap, extrapolated linearly) |

**Reading.**
- vOW's own per-relation cost follows √(r/B) with a flat constant of about 4. That constant
  covers 2 adds per step, fakes at a 4r domain, duplicate collisions and the locate walks.
- The fitted θ sits slightly below 1/2. The cause is the normaliser y_b, not vOW: at small
  B the baseline yield carries extra repeated-index (weight-3) relations. y_b is 1.5× the
  16·C(B,4)/r model at B = 16 and 0.95× at B = 256, which flattens c_rel·y_b.
- The relation-phase slopes sit below theory for the same finite-size reason, plus setup
  (39% of the vOW total at 20 bits, 2% at 40 bits).
- The rho column is a nominal reference (1.25√r), not a matched measured rho arm. No
  matched-rho claim is made.

![per-residual cost vs D and relation phase vs r](fig_theta.png)

(SVG: `fig_theta.svg`.)

## 4. Adversarial review of N5 (hidden costs)

Each hidden cost was checked against the requirement that it must not restore θ.

1. **Setup.** The S2 table costs B(B−1) adds (the same as the baseline). The known-log
   tables cost (K1+K2) pairs of scalar mults with K1K2 ≈ 4r/D, i.e. r^((1−2β)/2)·log r,
   which is r^0.3·log r at β = 1/5. That is below the √(rB) = r^0.6 collection. Setup is
   counted in every total and falls from 39% to 2% of the total over 20 to 40 bits.
2. **Memory.** D + K1 + K2 + #DP. Measured DP storage is 66 to 4,546 entries, i.e.
   O(B), set by the √(r/B)/4 trail length. Peak memory is D, the same as the baseline, so
   the r^(2/5) budget holds. The explicit-memory variant N4 fails this budget (√(rB)).
3. **Misses and failure certification.** N5 never refutes a residual. It harvests
   collisions. That is legitimate for index calculus, which needs B relations rather than
   decisions on given residuals. **But it does not solve the single-fresh-residual
   decision problem as posed**: for one given R it offers nothing below D. Its θ is an
   amortised θ.
4. **Relation quality.** Rows have weight ≤ 4, with the right-hand side U' ± U involving
   d. Rank sufficed with about B rows, the same row count as the baseline, and d was
   correct in 155 of 155 runs.
5. **Fake and duplicate collisions** are counted inside c_rel: fakes are 0 to 167 per run,
   duplicates are up to 45% of relations (max over runs) and fakes up to 26% of collisions.
6. **Not charged here**, identically in both arms: linear algebra (dense B³ at these
   sizes, sparse mB² asymptotically; recorded as `la_field_mults`) and the hash and DP
   operations (recorded as `probes`).
7. **Relabelling check.** At fixed β > 0, N5 costs c·√(rB) and rho costs about 1.25√r, so
   N5 loses by √B·c/1.25 at every β. The measured ratio rises from 22× to 50× over 20 to
   40 bits. Its exponent advantage over the full probe exists only for β < 1/3, i.e. away
   from the baseline's own optimum. The best index-calculus exponent it reaches, 1/2 as
   β → 0, is rho itself. **Negative result for the goal: N5 lowers the relation-phase
   exponent at fixed β (4/5 → 3/5 at β = 1/5) but improves on neither the current
   index-calculus optimum (2/3 at β = 1/3, where θ_generic = 1 already) nor rho.**

## 5. Verdict

- **Best θ measured**: 0.469 [0.449, 0.487] amortised, generic (N5, β = 1/5)
  [pcc:unverified]. It equals the derived generic floor of 1/2 within finite-size bias. It
  does not apply to a single fresh residual.
- **Theory confirmed by measurement**: the full probe has θ = 1 at every β. The generic
  floor θ_generic(β) = 7/4 − 1/(4β) is attainable in O(D) memory. The full probe is
  generically optimal exactly at β = 1/3, the baseline's own optimum.
- **Consequence for the target**: at β = 1/5, Route A (θ = 0) needs a factor
  B = r^(1/5) below the generic floor. Equivalently, it needs relations at a rate above
  T²/r per operation, that is, a coordinate-based membership test for S2 + S2. None of N1,
  N2, N3 or N6 supplies one: each reduces to M4, M11, M12, the table bound S·T² ≳ r, or a
  partial-discrete-log oracle.
- **The index-calculus baseline exponent (2/3) is unchanged.** Distance to rho is 1/6 and
  distance to the 2/5 target is 4/15, as before.

## 6. Open threads

- N5 constants: c ≈ 4 adds per √(r/B). Possible cuts: a 1-add step by precomputing
  V_{t1}+S2 blocks, and negation-map walks. These are constants only, and none can reach
  rho (√B factor).
- The m = 5 analogue (Route B): vOW over {U + a + P_k} or {U + a} versus {b + P_k}. The
  generic floor is again √(rB) total, which is r^(3/5) at β = 1/5 with 4B residuals. It
  is unlikely to help, but the ledger should state it.
- Is there any non-generic predicate whose false-positive rate on S2 + S2 is below 1 at
  polylog cost? That would be the first sub-generic signal. The d_engine additive-hash
  falsifier F3 was never run.
- Promotion of any of this needs the isolab-eks route, a bench record and a matched rho
  arm. That is not done here.

## Reproduce

```
cd research/fp_ic_lanes_20261130/L1_fourSum/native
CARGO_TARGET_DIR=/tmp/L1/target cargo build --release
cd .. && ./run_grid.sh && python3 analyze.py   # analyze.py uses matplotlib (pip --target /tmp/L1/pylib)
```
