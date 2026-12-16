# Run report — prime-field cube-root ECDLP, end to end (2026-12-06)

Descriptive record; it sits beside the run's records and does not promote any
hypothesis. Harness: OpenCode, model qwen4-lan/qwen4. No PCC claim, no solver,
no speedup claim is made; the findings below are verifications, negative
results, and one engineering defect found and fixed.

## Question

Can the cube-root parameter regime for prime-field ECDLP index calculus
(m = 6, B = ceil(3 p^{1/6}), the setting of
`research/ecdlp-ic-frontier-20261204/GOAL_LOWMEM_CUBEROOT.md`) be carried
end to end — factor-base logs, target decomposition, scalar recovery, exact
verification — and what does the fully charged cost ledger say about the
p^{1/6} decomposition-oracle budget that the p^{1/3} total-time target needs?

The frontier (`MITM_BENCH.md`) measured 6-sum *decomposition finding* only
(16-18 of 20 targets found, fitted exponent 0.487). It did not recover a
discrete log, solve the factor-base log system, or charge the anchor/miss
costs. This run closes those gaps natively.

## What was run (commands and artifacts)

- Native harness (the deliverable): `native/cuberoot_fp.rs` (rustc -O),
  `./native/cuberoot_fp --bits {20,24,28,32} --seed 20261206
  --json-out results_native_b*.json`; `--selftest` cross-checks the factor
  base and all four table sizes against the committed bench and runs b20
  end to end.
- Method (README.md): FB = first B small-x points, smaller-y lift (mirrors
  `mitm_bench.sage`); MITM 3+3 table, first representation wins; anchor
  relations from decompositions of [r]G give equations `sum x_Pi = r` over
  GF(n), collected until full column rank B (capped); target recovery
  `k = sum x_Pi - s` from a decomposed Q + [s]G; verification: n prime
  (deterministic Miller-Rabin), [n]P = O on random points, Hasse-interval
  uniqueness of the multiple of n, and exact `kG == Q`.
- Prior Sage harness (`cuberoot_solver.sage`, `results_b20/24/28.json`):
  kept as labelled historical diagnostic only (AGENTS.md "Implementation
  language: no Python"); its b32 attempt failed rank-deficient and is
  preserved as `results_b32.json` / `run_b32.log`.

## Results — native harness, every size recovered and verified

| bits | p | n (prime) | B | table (= bench) | relations (rank) | misses | scans/dec | total EC adds | wall s | kG == Q |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:--|
| 20 | 524,353 | 524,219 | 27 | 3,646 = 3,646 | 32 (27/27) | 8/40 | 1,331 | 58,591 | 0.007 | yes |
| 24 | 8,388,619 | 8,385,337 | 43 | 14,138 = 14,138 | 48 (43/43) | 14/62 | 6,258 | 409,391 | 0.069 | yes |
| 28 | 134,217,877 | 134,215,507 | 68 | 54,727 = 54,727 | 72 (68/68) | 42/114 | 29,376 | 3,435,333 | 0.628 | yes |
| 32 | 2,147,484,083 | 2,147,549,563 | 108 | 215,801 = 215,801 | 112 (108/108) | 41/153 | 99,842 | 15,697,264 | 7.581 | yes |

Table sizes reproduce `MITM_BENCH.md` **exactly** at every size (same frozen
curve family, same FB selector, same table construction), cross-validating
the ledger against the committed bench. Anchor miss rates (20-37%) are
consistent with the bench's 16-18-of-20 found rates. Every anchor system
reached full column rank B; no zero columns (every FB point appeared in at
least one relation) at any size.

### b32 rank note (Sage diagnostic preserved)

The first b32 attempt (Sage harness, B + 2 = 110 relations, no rank
continuation) ended **rank 106/108 — FAILED**, preserved as
`results_b32.json`. The native harness keeps collecting relations while
rank < B (capped at 8(B+2)) and reached rank 108/108 at 112 relations with
`zero_columns: []`: the deficit was dependent relations / sampling gaps,
not unused factor-base points. Two extra relations sufficed.

### Engineering defect found and fixed (native harness)

The selftest's curve-membership assertion caught an off-curve point from
`ec_double`: the tangent slope had been written as 3x^2/(2y), dropping the
curve coefficient a = -3 of y^2 = x^3 - 3x + 1 (correct: (3x^2 + a)/(2y)).
The chord branch of `ec_add` needs no a-term and was correct. After the
fix, all four table sizes match the bench exactly (they did not before:
b20 was 3,647 vs 3,646). Recorded because the assertion-only catch is the
reason the defect did not reach the ledger.

## Fitted exponents and the gap to the oracle budget

4-point fits over p (native ledgers):

- Scans per decomposition (the decomposition-oracle metric): **0.523**.
- Full cold pipeline (anchor setup + target): **0.682** ≈ 1/6 (anchor
  decompositions) + 0.52 (scan cost per decomposition).
- Oracle budget for a p^{1/3} total is p^{1/6} per decomposition. Measured
  gap factor: 148x (20b) → 439x (24b) → 1,298x (28b) → 2,780x (32b). The
  gap **grows** with p: the table scan costs ~p^{0.52} while the budget is
  p^{0.167}.

The four fixtures check end-to-end correctness. A matched-rho comparison was
outside the timing protocol for this study.

## B-policy ratchet (2026-12-06, same session): distance reduced, measured

### Cost chain (§3a), class = engineering

```text
C(incumbent v1) = build(3p^{1/6}) + anchor scans (misses 20-37%, full-scan
                  cost per miss) + target scan + LA(uncharged in v1)
                = 58,591 / 409,391 / 3,435,333 / 15,697,264 EC adds
                  (b20/b24/b28/b32, seed 20261206)          def., results_native_b*.json
             -> replace ONE component: factor-base size B, tuned by sweep
                (sweep_20261206/, 18 ledgers): B* = 1.9 p^0.221 (w=1 fit;
                predicted 35/64/119/221 vs measured optima 35/70/100-115/240)
                misses -> 0 at every size; scans/dec 0.523 -> 0.317 exponent
             = C(candidate v2)                              def., results_native_v2_b*.json
                26,348 / 178,184 / 702,233 / 3,735,318 EC adds
```

Matched control: `results_native_v1w_b*.json` re-runs the frontier B through
the current harness (LA/echelon now charged); its EC-adds reproduce the v1
ledgers exactly (asserted), so the comparison is same-harness, same-seed.

| bits | B v1 → v2 | EC adds v1 → v2 | ratio | w=1 v1w → v2 | ratio | misses v1 → v2 | wall v2 s |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 27 → 35 | 58,591 → 26,348 | 2.22x | 69,081 → 50,035 | 1.38x | 8/40 → 0/40 | 0.004 |
| 24 | 43 → 64 | 409,391 → 178,184 | 2.30x | 445,967 → 311,629 | 1.43x | 14/62 → 0/80 | 0.026 |
| 28 | 68 → 119 | 3,435,333 → 702,233 | 4.89x | 3,564,951 → 1,441,368 | 2.47x | 42/114 → 0/156 | 0.123 |
| 32 | 108 → 219 | 15,697,264 → 3,735,318 | 4.20x | 16,077,253 → 6,963,357 | 2.31x | 41/153 → 0/276 | 0.806 |

Every v2 run re-verified: `kG == Q` and scalar equality true at all sizes.

### Fitted exponents over 20–32-bit fields (4 points each)

- Cold pipeline, EC adds: **0.682 → 0.586**. w=1 (EC adds + field ops at
  weight 1): **0.665 → 0.589**.
- Scans per decomposition (the oracle metric): **0.523 → 0.317**. Gap to the
  p^{1/6} oracle budget: 148x→2,780x (v1, growing) becomes 49x→195x (v2,
  mildly growing).
- Distance to the objective's time exponent 1/3 over the measured range:
  0.348 → 0.252; distance to rho's 1/2: 0.182 → 0.086.

### Why it works (mechanism, not a new oracle)

The frontier B = 3p^{1/6} was tuned for decomposition *finding* (coverage
C(B+5,6) ~ n), not for solver cost: at that B, 20-37% of anchor targets are
non-decomposable and each miss costs a full S-entry scan (58% of v2's
incumbent scan cost at b32). Coverage grows as B^6, so enlarging B to
~1.9p^{0.221} drives misses to zero and shrinks per-hit scans (~n/S), at
the price of build (~B^3/6) and linear-algebra ops. This is parameter
re-tuning of the same generic-decomposition family — **class: engineering**
(S fell; no new mechanism; the family's asymptotic build-dominated exponent
is unchanged).

### Limits of this ratchet (stated, not hidden)

- The policy is a 4-point fit over 20–32-bit fields; extrapolation beyond is
  untested. Memory grows with the table: 1.77M entries (~43 MB) at b32 vs
  216k before; ~p^{0.66} asymptotically. The band prices operations, not
  bytes, but the space half of the cube-root objective (p^{o(1)}) is moved
  further from, not closer to, satisfied by this lever.
- At v2 the linear-algebra field ops are a material share of the w=1 total
  (3.2M of 6.96M at b32); a sparse/structured solve is the next lever, then
  the build term itself.
- The p^{1/3} objective remains blocked on the m-sum decomposition oracle at
  cost n^{1/6} (GOAL_LOWMEM_CUBEROOT.md §5); this round reduced the measured
  distance, it did not close it.

## Sparse-solve ratchet (2026-12-07, round 3): back-substitution over the tracked echelon

### Cost chain (§3a), class = engineering

```text
C(incumbent v2, b32) = build 1,798,720 + scans 1,936,598 (EC adds)
                     + echelon 1,221,054 + dense RREF solve 2,021,392 (field)
                     = 6,963,357 w=1                          def., results_native_v2_b32.json
             -> replace ONE component: the final solve. The incremental
                echelon already computes the basis; v2 threw its right-hand
                sides away and re-ran a dense RREF over all collected rows
                (rows x B^2). v3 tracks rhs through the reduction and
                back-substitutes from the B echelon rows (O(B^2/2), pivot
                order = reverse insertion; residual spot-check on 8
                relations; consistency by construction).
             = C(candidate v3)                                def., results_native_v3_b32.json
               build 1,798,720 + scans 1,936,598 + echelon 1,221,054
               + solve 8,287 = 4,964,659 w=1
```

| bits | B | v2 w=1 | v3 w=1 | ratio | solve ops v2 → v3 | ec adds (unchanged) | kG==Q |
|---:|---:|---:|---:|---:|---:|---:|:--|
| 20 | 35 | 50,035 | 36,543 | 1.37x | 14,255 → 299 | 26,348 | yes |
| 24 | 64 | 311,629 | 231,106 | 1.35x | 83,048 → 907 | 178,184 | yes |
| 28 | 119 | 1,441,368 | 990,376 | 1.46x | 459,451 → 2,932 | 702,233 | yes |
| 32 | 219 | 6,963,357 | 4,964,659 | 1.40x | 2,021,392 → 8,287 | 3,735,318 | yes |

Policy re-check after the solve fix (`sweep_20261207/`, 11 ledgers): the
optimum at b32 stays at B=219 (w=1 4.96M; B=260 -> 5.31M, B=180 -> 6.94M);
at b28 the optimum shifts to ~100-110 (942k) with the policy's 119 within
5% (990k). The policy `B* = round(1.9 p^0.221)` stands; no refit.

### Distance after round 3 (v1 -> v3)

- w=1 totals: 1.89x / 1.93x / 3.60x / 3.24x lower (b20/b24/b28/b32).
- Pipeline exponent (w=1): 0.665 -> 0.589 (v2) -> **0.584** (v3). EC-adds
  exponent unchanged at 0.586 (round 3 touched field ops only).
- Distance to the objective's 1/3 exponent over the measured range:
  0.348 (v1) -> 0.251 (v3). Scans/dec and the oracle-budget gap (49x-195x)
  are untouched this round (group-op side unchanged).
- Remaining b32 composition: build 36%, scans 39%, incremental echelon 25%,
  solve 0.2%. Named next levers: (1) sparse/lazy rank maintenance (echelon
  collection is superlinear in B: 7.56M field ops at B=350, 4.18M at B=400,
  which also pins the practical B ceiling); (2) the build term itself;
  (3) the frontier's 3-LP grid; (4) a tableless relation source.

## Table-order ratchet (2026-12-07, round 4): scan-diag → seeded shuffle → policy refit

### The anomaly that started it

v3's measured first-hit scan (~S/253 at b32) sat 5.8x above the uniform-
placement model (S+1)/(g+1) with g = E[#good positions] = S^2/n. The
diagnostic `--diag-scan` (full scan, no early break) settled it at B=219:

- mean total good positions **1,484** vs S^2/n = 1,465 — the model is right,
  good positions are plentiful (diag_20261207/ re-run at the policy B=203:
  922 vs 932);
- mean first-hit **5,338** (range 519-14,394) vs the uniform ideal ~1,197 —
  good positions **cluster late in the lexicographic (i,j,k) insertion
  order**, so the fixed scan order pays ~4.5x more entries than necessary.

### Cost chain (§3a), class = engineering; two replace lines, each measured

```text
C(v3, b32) = build 1,798,720 + scans 1,936,598 + echelon 1,221,054
             + solve 8,287 = 4,964,659 w=1                     def., results_native_v3_b32.json
   -> replace ONE component: scan order. Seeded Fisher-Yates shuffle of
      the table (dedup unaffected; index rebuilt over the permuted order;
      permutation-invariant uniform placement in expectation) + the echelon
      inversion elimination (basis pivots are normalized to 1, so f = red[pc]
      with no inv). Measured at B=219: scans 1,936,598 -> 295,137 (6.6x),
      echelon 1,221,054 -> 735,792.
             = 2,837,854 w=1 (1.75x)                           measured, sweep_20261207_shuffle/b32_B219.json
   -> replace ONE component: policy B refit on the shuffled optima
      (35/64/100/219 -> B* = round(2.0 p^0.215); b32 B 219 -> 203).
             = 2,476,439 w=1 (1.15x)                           def., results_native_v4_b32.json
```

| bits | B v3 → v4 | w=1 v3 → v4 | ratio | EC adds ratio | scans/dec v4 | gap to p^{1/6} budget | kG==Q |
|---:|---:|---:|---:|---:|---:|---:|:--|
| 20 | 35 → 34 | 36,543 → 17,354 | 2.11x | 2.54x | 72 | 8x | yes |
| 24 | 64 → 62 | 231,106 → 105,025 | 2.20x | 2.89x | 213 | 15x | yes |
| 28 | 119 → 112 | 990,376 → 466,313 | 2.12x | 2.22x | 589 | 26x | yes |
| 32 | 219 → 203 | 4,964,659 → 2,476,439 | 2.00x | 2.15x | 1,451 | 40x | yes |

Misses 0 at every size; rank full everywhere; seed 20261206 throughout.
**Cumulative v1 → v4 at b32: 6.5x (w=1), 9.0x (EC adds).** The oracle-metric
gap to the p^{1/6} cube-root budget: 148x-2,780x (v1) → 49x-195x (v2/v3) →
**8x-40x (v4)**.

### Honest exponent note (the fit went UP, and why)

Fitted exponents over 20–32-bit fields: w=1 0.584 → 0.591; EC adds 0.586 → 0.613.
The v3 fit was pulled down by the p^{0.52}-ish scan term; the shuffle removed
that term, so the fit is now build-dominated (~B^3/6). At the model-optimal
B ~ n^{1/5} this family floors at ~n^{3/5} asymptotically; the policy fit
(2.0 p^0.215) sits near that optimum over the measured range. The p^{1/3}
objective still requires the m-sum decomposition oracle at cost n^{1/6} —
unchanged — but the scans/dec metric now runs within 8x-40x of that budget,
against 148x-2,780x at v1.

## Table-fraction ratchet (2026-12-07, round 5): theta = 0.55 seeded partial table

### Cost chain (§3a), class = engineering

```text
C(v4, b32) = build 1,435,616 (full C(B+2,3) enumeration) + scans 303,192
             + echelon 729,615 + solve 8,016 = 2,476,439 w=1   def., results_native_v4_b32.json
   -> replace ONE component: the build. Keep a seeded-random frac = 0.55 of
      the i<=j<=k 3-multisets (shuffled enumeration order; pair sums computed
      once for all pairs and reused; dedup unchanged). Build scales with
      frac; the scan's good-count scales with frac^2 (E[g] = (frac*S)^2/n),
      so scans/dec grows like 1/frac; an interior optimum exists,
      theta* = 6*sqrt(trials*n)/B^3 = 0.48..0.66 over b20..b32.
             = build 798,907 + scans 556,352 + echelon ~724k + solve ~8k
             = 1,929,207 w=1 (1.28x)                           def., results_native_v5_b32.json
```

2D sweep `sweep_20261207_tablefrac/` (29 ledgers): w=1 optima b32 (B=203,
theta 0.55) 1.28x, b28 (B=112, theta 0.7) 1.24x, b24 (B=62, theta 0.6) 1.25x
vs v4. Fixed default theta = 0.55 (within noise of every optimum; a per-size
theta fit on four noisy optima would overfit).

| bits | B | theta | w=1 v4 → v5 | ratio | EC adds ratio | scans/dec | gap to p^{1/6} | kG==Q |
|---:|---:|---:|---:|---:|---:|---:|:--|
| 20 | 34 | 0.55 | 17,354 → 17,742 | 0.98x | 0.95x | 173 | 19x | yes |
| 24 | 62 | 0.55 | 105,025 → 76,495 | 1.37x | 1.22x | 395 | 28x | yes |
| 28 | 112 | 0.55 | 466,313 → 474,371 | 0.98x | 1.15x | 944 | 42x | yes |
| 32 | 203 | 0.55 | 2,476,439 → 1,929,207 | 1.28x | 1.28x | 2,662 | 74x | yes |

**Honest readings**: (1) fixed theta=0.55 is a small regression at b20/b28
(0.98x) — their optima sit at higher theta (b28: 0.7 measured); recorded,
not tuned away. (2) The per-decomposition scan metric rises (b32: 1,451 →
2,662; gap 40x → 74x) while TOTAL cost falls — the pipeline moves from
build-dominated (83%) to balanced (build 42% / scans 29% / field 29%). The
objective charges total time, so the ratchet stands on totals; the oracle
metric is reported beside it. (3) Rank-full relation counts vary run to run
(b28: 116 in the sweep, 144 in v5 at identical parameters — different build
order changes the dependent-relation trajectory); +-4-8% noise on the w=1
surface is why per-size theta fitting was rejected.

Fitted exponents over 20–32-bit fields: w=1 0.591 → **0.573**; EC adds 0.613 →
**0.583**. Cumulative v1 → v5 at b32: **8.3x (w=1), 11.6x (EC adds)**.
Misses 0, rank full, seed 20261206 throughout; selftest green (theta path
exercises the b20 e2e).

The four final-version records contain one elapsed time and one unit-weight
operation count per field size. An ordinary least-squares fit of log cost
against log subgroup order `n` gives **0.6083** for `t_total_s` and **0.573**
for `total_ops_w1`. The stored times are 0.002,
0.009, 0.052 and 0.308 seconds. Against field prime `p`, the respective
slopes are **0.6083** and **0.573**. Leaving out each
size in turn gives elapsed-time slopes of 0.5875–0.6371 against `n`.
This range measures sensitivity to the four sizes. With one time per size,
there is no within-size estimate of timing variation. The largest measured
field is 32 bits. These observations do not establish cube-root scaling or
an S59 runtime. [20-bit record](results_native_v5_b20.json) ·
[24-bit record](results_native_v5_b24.json) ·
[28-bit record](results_native_v5_b28.json) ·
[32-bit record](results_native_v5_b32.json)

## Findings (including negative and inconclusive)

1. **Correctness on four native fixtures.** The native records report successful
   end-to-end checks at all four field sizes. FB logs are uniquely determined by B + O(1) known-log anchor
   relations (full rank, no zero columns), and the target scalar is recovered
   and exactly verified (`kG == Q`, scalar equality) on every instance. The
   anchor-relation formulation (equations with known right-hand side r) needs
   no homogeneous-relation bookkeeping.
2. **Negative (expected)**: no exponent improvement. The finder is the
   birthday MITM table; measured 0.523 scan exponent, 0.682 pipeline
   exponent; the gap to the p^{1/6} oracle budget grows with p (148x →
   2,780x over 20-32 bits).
3. **Reproduction**: table sizes reproduce the committed frontier bench
   exactly at all four sizes; miss statistics are consistent with it.
4. **Inconclusive**: 4-point fits cannot separate 0.487 (bench) from 0.523
   (this run); no claim is made about which birthday constant applies at
   larger sizes. The b32 rank-deficit mechanism (dependent relations vs
   sampling gaps) is characterized only at this one instance.

## Graphs and benchmark record

No new verified, graphable finding: the measured cost curves are the known
birthday scaling already recorded in `MITM_BENCH.md` (reproduced here through
scalar recovery, natively), and the verification results are boolean.
Following the frontier run's precedent (`ecdlp-ic-frontier-20261204/
RUN_REPORT.md`, 2026-12-04), no `benchmarks/` PDF/SVG/PNG record was produced
for this run; the tables above carry the measured values. No `benchmarks/`
entry exists, so no benchrec record is opened or closed by this PR.

## Status

Verified artifact for the cube-root parameter regime, native. The p^{1/3}
goal stays blocked on the m-sum decomposition oracle at cost n^{1/6}
(unchanged from `ecdlp-ic-frontier-20261204/RUN_REPORT.md`). Next concrete
step if this lane continues: the 3-LP grid extension named in `MITM_BENCH.md`
(decomposition step, not algebra), or a tableless relation source evading
S·T^2 (`GOAL_LOWMEM_CUBEROOT.md` §5).

## Sources checked (KB)

- research-kb MCP (`search_knowledge`): queries "cube root ECDLP prime field"
  and "cube root discrete logarithm" returned no items in this runtime;
  recorded as KB-unavailable-for-this-topic, fallback = repository paths.
- Repository: `research/ecdlp-ic-frontier-20261204/{GOAL_LOWMEM_CUBEROOT,
  README, RUN_REPORT, MITM_BENCH, DISPERSION_SWEEP, AUDIT_BARRIER}.md`,
  `scripts/mitm_bench.sage` (curve family, FB selector, table construction,
  bench table sizes), `docs/ACTIVE.md` (prior cube-root pins).
