# R2: Prime31 graph pipeline (sweep reader note)

Date: 2026-11-29. Reader stage, read-only. Every lab number below is
`[pcc:unverified]`: no evidence directory in this study carries a pcc claim id,
a `VALIDATION.json`, a leaderboard row or a `benchmarks/README.md` row
(checked: `ls evidence/*/VALIDATION.json` empty; no reference to
`prime31_graph_ecdlp` or `mitm_four_fast` in `docs/ic/leaderboard.json`,
`benchmarks/README.md` or `tools/pcc`). Labels: **measured** (a receipt in the
evidence tree), **claimed** (stated in a note, no receipt checked here),
**derived** (arithmetic from stated numbers, by this reader or the note),
**open**.

Sources checked: research-kb MCP not reachable in this runtime (ToolSearch
"research-kb" returned no tool); swept by direct reading and grep. Paths below
are relative to `crypto:research/prime31_graph_ecdlp_20261123/` unless given in
full.

## 0. Bottom line

1. The "current best end-to-end prime-field IC solve at p = 2^31 - 1" in this
   pipeline is **not an algebraic index calculus**. It is a generic signed
   four-sum meet-in-the-middle (pair table of all 915,304 signed pairs of a
   fixed 677-point public support, probed with `R - L` per public query
   `R = aG + bQ`), followed by a one/two-large-prime graph elimination and a
   dense mod-n rank that yields a target-only row. `PROTOCOL.md:407-418`,
   `native/mitm_four.rs:1-2`, `native/mitm_four_fast.rs:1-41`.
2. It runs on the **B677 curve** `y^2 = x^3 + 847514846x + 2087444724`,
   n = 2147446831, target `Q = (976979610, 1228979761)`, recovered
   d = 987654321 — not the study's registered curve `y^2 = x^3 - 3x + 21`
   (`PROTOCOL.md:5-12`, `PROTOCOL.md:256-266`). On the registered curve only
   planted RR5 B4/B7 correctness controls and a 16-query all-Empty panel exist
   (`PROTOCOL.md:182-237`).
3. Best measured e2e (newest source, sha256 `736a77fa…` = current
   `native/mitm_four_fast.rs`): 4 threads, median process wall 27 ms, cold wall
   20 ms, user+sys 62 ms; 1 thread 52 ms / 46 ms / 46 ms
   (`evidence/collection-st-20261129/README.md:39-46`, `timing-e2e.jsonl`, 15
   rounds). [measured, pcc:unverified]
4. It **does not beat matched rho**. Against a 64-jump negation-map
   distinguished-point rho diagnostic on the same target, the 8-lane
   predecessor IC (`098c6d3c…`) lost 7/8 seed pairs, median paired wall ratio
   IC/rho 2.573, CPU 4.370 (`evidence/beat-rho-seed-panel-20261128/RESULT.md:9-17`).
   Charged group additions: IC 10,987,751 per solve vs rho 45,177 (fixed seed,
   `beat-rho-diagnostic-20261128/README.md:41`) → ~243x [derived]; vs untuned
   unfolded Brent rho 99,970 → 109.9x (`PROTOCOL.md:457-471`).
5. Exponent: the generic pair-table family is provably stuck at
   `Omega(n^((1+alpha)/2))` for a base `B = n^alpha` under a fixed-table,
   uniform-query model (`PROTOCOL.md:93-121`); the optimistic cost surrogate is
   `Theta(B^2 + n/B)`, minimised at `Theta(n^(2/3))`
   (`crypto:research/chained_s3_prime31_20261122/README.md:34-36`). **p^(2/5)
   is unreachable by this relation source**; it needs a non-generic
   (algebraic) decomposition source, which in this study is still
   resource-limited with zero extracted rows (§3).

## 1. Native sources

| File | What it does | Cite |
| --- | --- | --- |
| `native/Cargo.toml` | Five binaries: rr5-control (`main.rs`), mitm-control (`mitm_four.rs`), mitm-fast (`mitm_four_fast.rs`), rho-control (`rho_control.rs`), split-22-gate (`split_gate.rs`); depends on the prime31_four_summand native crates and an isolated F4 source closure | `native/Cargo.toml:9-32` |
| `native/main.rs` | RR5 algebraic four-summand extractor controls on the **registered** curve (`a=-3,b=21`): planted B4+1LP and B7+1LP positives, smoke on public Q, `wide9` (B8+1LP) cap probes, a 16-query SplitMix public panel, and a bounded B677 hybrid extraction under F4 resource caps | `native/main.rs:9-15`, `:47-99`, `:109`, `:175-222` |
| `native/split_gate.rs` | Bounded 2-Dickson/2-Y7 algebraic branch gate on B677; args case, matrix cap (2M..64M), pair batch, monomial cap (8,192..65,536) | `native/split_gate.rs:1-40` |
| `native/mitm_four.rs` | Baseline generic signed four-sum source + LP graph consumer + rank; the frozen accounting reference | `native/mitm_four.rs:1-329` |
| `native/mitm_four_fast.rs` | Same source/output with 8 exactness-preserving levers, threads, AVX2/AVX-512 kernels, stage ledger | `native/mitm_four_fast.rs:1-41`, `:2498-2886` |
| `native/rho_control.rs` | Independent 16-jump **unfolded, untuned** Brent rho on the B677 target, 3 fixed seeds, 2M step cap | `native/rho_control.rs:1-14`, `:54-122` |
| `native/bench_e2e.sh` | Interleaved cold-process timing harness; records process wall, user/sys, normalised output hash, in-process clocks, `stage_us`, `vm_hwm_kb` | `native/bench_e2e.sh:1-31` |

### 1.1 The m = 4 MITM algorithm (baseline `mitm_four.rs`)

- Support: 677 public points from the frozen `Hybrid677` fixture; a point is a
  factor-base (FB) column iff `dickson1024(x) == terminal` (509 FB), else a
  large-prime (LP) column (168 LP). `native/mitm_four.rs:137-155`, `:184-196`.
- Table: for all `i<j` and both signs, `sum = ±P_i ± P_j`, stored as `Pair`
  in a `Vec` plus `HashMap<Point, Vec<usize>>` — 4·C(677,2) = 915,304 entries,
  915,116 distinct sums. `native/mitm_four.rs:162-183`;
  `evidence/mitm-b677-control-01/forty-cap-full-cost.json` (`pair_entries`,
  `distinct_pair_sums`).
- Query loop: SplitMix seed `0x7033315f6d340101`; `a,b` uniform mod n,
  `R = aG + bQ`; for **every** table entry L compute `R - L` (one group
  addition, counted as a probe) and look it up; accept index-disjoint matches
  as sorted signed 4-tuples in a `HashSet`. `native/mitm_four.rs:202-240`.
- Replay + rows: each tuple is re-added and asserted equal to R; the row puts
  ±1 in each point's column, `-b` in the TARGET column and `a` in RHS; only
  tuples with ≥2 FB leaves enter the rank. `native/mitm_four.rs:244-269`.
- Graph/LA (`GraphRank`): LP columns are eliminated first by modular pivoting
  (each LP pivot row is stored); a row free of LP columns is "projected" and
  eliminated against FB pivots, with TARGET treated as an extra column; a
  pivot on the TARGET column alone gives `d` = RHS. Stop when found, then
  assert `dG = Q`. `native/mitm_four.rs:48-127`, `:293-297`.
- Counted: `probe_additions`, fixture work, `charged_group_work`
  (group additions, fp mults, fp inversions), `total_group_additions`,
  `table_ms`, per-query `source_ms` and `graph_and_replay_ms`, `cold_wall_ms`.
  `native/mitm_four.rs:299-327`.

### 1.2 `mitm_four_fast.rs` levers and structures

- Levers 1–8 (`native/mitm_four_fast.rs:9-34`): batch inversion per query;
  Mersenne reduction; FxHash-style hasher; batched table build; streamlined
  probe loop; lazy Mersenne; chained pair index; lever 8 "couple" path.
- Lever 8 data structures: `CoupleTable` stores one `(x,y)` per couple
  (`S`, `-S` share x), two additions per pair (`:1045-1078`); `XIndex` is a
  compressed-bucket x-keyed index, top 16 hash bits, 1 MB blocked Bloom filter
  (`:1192-1231`); x-only probes `x(R ± L)` share one inverse of
  `x_L - x_R`, y computed only on a hit; each probe still charged one group
  addition (`:1505-1512`, `:2722`, `:2740`). AVX2 8-lane and AVX-512 16-lane
  kernels with runtime detection (`:1595`, `:1670`, `:1868`, `:1933`,
  `:2083`).
- Rank: `LazyRank` with u32 pivots, up to 4 eliminations between reductions,
  compile-time bound (`:187-202`); pseudo-Mersenne fold for n = 2^31 - 36817
  (`evidence/graph-stage-20261128/README.md:5`).
- Pipelining: with ≥2 threads, query k's sort/replay/rank overlaps query k+1's
  collection; k+1 is speculative and discarded if k recovers
  (`native/mitm_four_fast.rs:2594-2599`).
- Output exactness: every arm in every evidence directory reports one
  normalised hash `a3f1e8a9…`, d = 987654321, 915,116 distinct sums,
  10,068,344 probe additions (e.g. `evidence/collection-st-20261129/README.md:22-24`).

## 2. Evidence directories

| Directory | Measured | Key numbers | Matched rho | Beat rho? |
| --- | --- | --- | --- | --- |
| `mitm-b677-control-01` | First full-cost generic MITM solve, baseline source | 11 queries, 707 equations, classes by FB leaves `[3,35,154,294,221]`, LP rank 162, 507 projected rows, FB+target rank 506; 10,068,344 probes; 10,987,751 total group additions; 703,155,831 fp mults; cold 3,367 ms (table 336 ms, source 3,006 ms, graph+replay 13 ms) | unfolded 16-jump Brent: 98,366 steps, 99,970 adds, 25.411 ms (repeat 24.187 ms) | No: 109.9x adds, 132.9x wall (`PROTOCOL.md:420-471`) |
| ″ (`all-base-control.json`) | All 677 points as FB, no LP graph | 10 queries: rank 645, no target row; 11 queries: 707 rows, rank 672, target row d | — | LP graph **not necessary** (`PROTOCOL.md:536-548`) |
| ″ (`graph-order-comparison.json`) | LP pivot order on same 669 rows | stream 4,276 nnz / 3,996 updates; BFS 3,924/2,734; MST 7,194/14,800; unit min-cost paths 3,919/2,722 | — | n/a (component metric; `PROTOCOL.md:496-524`) |
| ″ (`negation-fruitless.*`) | x-only negation rho attempt | fruitless cycles 33, 5, 33 steps; failed | — | failed control (`PROTOCOL.md:486-494`) |
| `collection-batch-inversion-20261128` | Levers 1–4 | cold 5,101 → 948 ms (median of 7); inversions 10,986,799 → 3,163; fp mults 703.2M → 64.0M; group adds unchanged; peak RSS 130 → 193 MB | unfolded Brent 43–45 ms | No: ~21x (`README.md:48-80`, `:115-122`) |
| `collection-loop-streamline-20261128` | Levers 5–7 | cold 965 → 781 ms; 238 instr/probe; RSS 117 MB; e2e baseline 5,424 ms → 785 ms (6.9x) | unfolded Brent 43–45 ms | No: ~18x (`README.md:39-53`, `:81`) |
| `graph-15x-e2e-20261128` | Lever 8 (couples, x-only AVX2, Bloom, threads, overlap) | 4T median process wall 41 ms vs #5319 ref 801 ms (paired 20.4x, range 12.7–24.1); 1T 88 ms; RSS 16–17 MB; stage µs 1T: fixture 1,338, couple table 6,954, x-index 11,731, collection 50,086 + graph 7,554 | none in this dir | n/a (`README.md:85-106`) |
| `probe-8lane-20261128` | 8-lane AVX2 probe kernel | 1T 92 → 75 ms; 4T 40 → 35 ms; kernel 45.3 → 29.3 instr/couple | none | n/a (`README.md:53-84`) |
| `xindex-build-20261128` | Two-pass radix x-index build | c2 12.7 → 5.9 ms (1T), 5.6 → 2.9 ms (4T); process 87 → 78 ms (1T) | none | n/a (`README.md:49-66`) |
| `graph-stage-20261128` | Rank fold + bookkeeping, record building | graph stage 7.84 → 7.20 ms (1T); process 78 → 70 ms; 29,868 FB eliminations, 5.6M span elements per run | none | n/a (`README.md:25-49`) |
| `collection-st-20261129` | Deferred prefetched lookups, two chains, one inversion per chunk, AVX-512 | 1T process 62 → 52 ms, collection 35.1 → 25.2 ms; 4T process 28 → 27 ms, cold 23 → 20 ms; vs #5319 13.84x (1T), 29.9x (4T) | none | n/a (`README.md:39-68`) |
| `beat-rho-diagnostic-20261128` | IC vs rho, 7 alternating cold rounds, one target | frozen IC (4T): median 35.058 ms; current 8-lane IC (4T): 27.033 ms | 64-jump negation DP rho (v5-inspired scratch): 17.014 / 17.583 ms; 44,428 steps, 45,177 adds, 355 walks | No: paired IC/rho median 2.076 (frozen), 1.267–1.768 (current); all pairs favour rho (`README.md:43-67`) |
| `beat-rho-seed-panel-20261128` | 8 fresh rho seeds + A/A, same target, 8-lane IC 4T | IC median 25.465 ms, CPU 44.815 ms; 10,068,344 probes each | same rho with seed arg: median 10.222 ms, CPU 10.094 ms; steps 14,130–75,214 | No: median wall ratio 2.573 (7/8 favour rho), CPU 4.370 (`RESULT.md:9-17`) |
| `rr5-control-01` | RR5 extractor on registered curve | B4+1LP positive Complete 9 ms; smoke Empty 1 ms; B7+1LP positive 166 ms, second 204 ms; 16-query public panel all Empty, 2,013 ms total, 119 ms median; B8+1LP `wide9` ResourceLimit at 2/4/8M matrix caps | — | no solve (`PROTOCOL.md:182-254`) |
| `rr5-b677-prerequisite-01` | B677 partition + selector admission + 2+2 split gate | witness expectations per query 4FB 20.59, 3+1 27.35, 2+2 13.51; structured extraction ResourceLimit at 2M/8M/32M; split 2+2 ResourceLimit at every arm (8,192 → 65,536 monomials; up to 13,986 ms), zero rows | public-Q split arm 241 ms before stop vs 25.411 ms unfolded rho | no row (`PROTOCOL.md:256-405`) |

Charge pricing (§5a GAE band at 0/0.1/1 per unpriced native op): not done in
any of these directories. [open] Derived: IC's priced group additions alone
(10.99M) exceed rho's (45,177) by ~243x, so the rho-favoured order holds at
every GAE in [0,1] since adding non-negative unpriced work to IC cannot reverse
it and rho's unpriced work (≈355 DP stores, jump table) is small. [derived]

## 3. Algebraic (non-generic) relation source status

- Registered curve, RR5 one-LP: correctness only. Uniform-query witness
  expectation for B7,S1 is 560/n = 2.6077e-7 per draw; reaching E = 9 partials
  needs ≈34.5M draws, ≈594x unfolded rho steps [derived in note]
  (`PROTOCOL.md:226-237`).
- B677 RR5 structured: high potential witness population (64.64 signed 4-tuples
  per query over all 677 points, `PROTOCOL.md:550-554`) but every extraction
  attempt is `ResourceLimit` before root extraction
  (`PROTOCOL.md:288-306`, `:356-372`; `evidence/rr5-b677-prerequisite-01/split22-admission-summary.json`).
- Conditional budget: to break even with 25.411 ms rho over 11 queries an
  algebraic call must cost ≤ 2.310 ms with zero setup/graph/LA; the split arm
  already spent 241 ms with no row (`PROTOCOL.md:395-405`). [derived in note]
- Degree screens (`SUMMATION_DEGREE_GATE.md`): fourth-abscissa degree 8 for
  ordinary x (`:9-24`); y-map degree 27 (`:41-57`); quadratic-offset map
  degree 64 (`:395-415`); linear-offset map degree 27 (`:417-456`); isogeny
  pullback gives no lower-degree polynomial (`:179-198`); finite-selector
  ideal equivalence means any equivalent equation on the same four abscissae
  generates the same ideal (`:59-96`). Boolean-offset secant presentations:
  canonical degree `2k+3`, ten-bit families support ≥677 abscissae with
  >99.97% probability, but monomial envelopes are 10^12-scale and no
  completed affine solve exists (`:353-393`, `:583-597`, `:718-744`).
- Target-centred degree-four route keeps the `(1,...,1,4)` gauge kernel
  (`SUMMATION_DEGREE_GATE.md:599-608`).

## 4. Current best e2e solve at p = 2^31 - 1, phase costs

Arm `new_t1` / `new_t4` in `evidence/collection-st-20261129/timing-e2e.jsonl`
(median of 15 cold processes; Xeon 2.1 GHz 4-vCPU Firecracker host with
AVX-512, rustc 1.97.0, `BUILD_SHA256SUMS:1-9`). Medians computed by this
reader from `stage_us`. [measured, pcc:unverified]

| Phase | 1 thread | 4 threads |
| --- | ---: | ---: |
| Setup: fixture (Hybrid677 build + validation) | 1.164 ms | 1.219 ms |
| Setup: signed base | 0.038 ms | 0.038 ms |
| Setup: couple table (c1, 2 adds/pair, one batch inversion) | 6.554 ms | 3.011 ms |
| Setup: x-index + Bloom (c2) | 5.305 ms | 2.542 ms |
| Per-query scalar setup (`aG+bQ`, 11 queries) | 0.365 ms | 0.401 ms |
| Collection (10,068,344 probes) | 25.182 ms | 12.797 ms (with graph, overlapped) |
| Graph / LP elimination / FB rank / replay | 6.684 ms | (overlapped) |
| Recovery check (`dG = Q`) | 0.017 ms | 0.015 ms |
| In-process cold wall | 46 ms | 20 ms |
| External process wall | 52 ms | 27 ms |
| user + sys CPU | 46 ms | 62 ms |
| Peak RSS (`vm_hwm_kb`) | 15.4 MB | 16.3 MB |

Charged work (1 thread, new): group additions 10,987,529 solver +222 fixture;
fp inversions 4,428; fp multiplications 37,697,734
(`evidence/collection-st-20261129/README.md:26-31`).

Matched-rho gap ("distance remaining"): the newest source has **no paired
rho panel**. Nearest pairing: 8-lane predecessor IC 25.465 ms vs negation rho
10.222 ms (2.57x wall, 4.37x CPU, ≈243x group additions), different host
(AMD EPYC 9V74, 5 vCPU) (`beat-rho-seed-panel-20261128/RESULT.md:7-17`).
Derived expectations: negation rho `sqrt(pi*n/4)` ≈ 41,068 steps; panel mean
29,452, median 25,192 steps. [derived]

Asymptotic accounting at B = 677: pair setup 915,304 ≈ 2·B^2 and probe
work `#queries · 4·C(B,2)`; queries ≈ (B+1)/E[rows/query] with E[witnesses]
= 16·C(B,4)/n = 64.64 → ≈11 queries (matches the receipt). Total ≈ 12·915,304
= 10,983,648 group-addition-scale ops vs rho ≈ sqrt(n) scale
(`PROTOCOL.md:526-534`). [derived]

## 5. Open items

1. Repository-native tuned rho (`RhoV3::v5(true)` or v6) on the B677 target;
   all rho comparators so far are untuned Brent or a v5-inspired scratch
   (`beat-rho-diagnostic-20261128/README.md:25`, `:67`;
   `beat-rho-seed-panel-20261128/RESULT.md:19`).
2. Paired cold panel of the **newest** IC source (`736a77fa…`) against that
   rho, on one host, with held-out targets (all evidence is one fixed target
   and one IC seed).
3. Validation gate: replay certificate, validator report, matched-rho band,
   `VALIDATION.json`, bench.record, `benchmarks/` row — none exist for any of
   these directories (each README's caveats; e.g.
   `collection-st-20261129/README.md:76`).
4. Main-tree build: the full native package fails F4 source-hash pins
   (`glv_invariant_base.rs`, `prime_fast.rs`); all timings use the `577d6c2c`
   export (`collection-batch-inversion-20261128/README.md:28-38`).
5. Algebraic source: complete one source-exact B677 RR5 extraction (structured
   or 2+2 split) on an unplanted public query under a frozen budget; current
   status zero rows (`PROTOCOL.md:386-393`).
6. Registered-curve gap: no full solve on `y^2 = x^3 - 3x + 21`; B8+1LP
   already ResourceLimit (`PROTOCOL.md:239-254`).
7. LP graph necessity: generic stream recovers d without LP graph
   (`PROTOCOL.md:536-548`); graph value must be shown on a stream where it
   changes rank or cost.
8. §5a GAE band pricing of unpriced native work (hash/Bloom lookups, rank
   field ops) for both arms.
9. Chained S3 x-root oracle: Rust test receipt, B=32..256 timing, integration
   into a cold solver (`crypto:research/chained_s3_prime31_20261122/README.md:40-46`, `:63`).
10. Pair-spectrum query problem: no exact `O~(D^theta + h)`, theta < 1, target
    query algorithm; theta < 1/2 is the conditional pipeline target
    (`crypto:problems/prime31-exact-pair-spectrum-query.md:25-29`).
11. Exponent: for p^(2/5), relation production must leave the generic
    fixed-table model; the counting floor `W >= 2 sqrt(c_s c_p eta r n)`
    (`PROTOCOL.md:107-121`) and the `Theta(n^(2/3))` surrogate show the
    current source cannot get there by constant-factor work.

## 6. Second-reader spot checks (2026-11-29)

Re-checked against files: `evidence/collection-st-20261129/README.md:36-46` (arm
table matches §0.3/§4); `evidence/beat-rho-seed-panel-20261128/RESULT.md:7-17`
(25.465 vs 10.222 ms, ratios, 7/8 match §0.4); `PROTOCOL.md:405-418` (generic
control description matches §0.1);
`crypto:research/chained_s3_prime31_20261122/README.md:34-36` (Theta(B^2+n/B),
n^(2/3)) and `crypto:problems/prime31-exact-pair-spectrum-query.md:25-27`
(theta<1/2 target) match; `ls evidence/*/VALIDATION.json` still empty. Small
note: the seed-panel RESULT builds with a different rustc string than the
collection-st build record, and a different host (EPYC vs Xeon), so the two
timing families are not directly comparable. research-kb MCP still unreachable.
