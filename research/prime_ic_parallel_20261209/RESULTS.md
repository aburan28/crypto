# What the 31-bit cold timing comparison establishes

On configuration A, the four-worker `pw4` arm had a median cold-to-rho wall-time ratio of **0.841435**. It finished ahead of the reference on 14 of 20 fixed targets. The 20 ratios ranged from **0.570368 to 1.394360**. On configuration B, the reported `sh4pw4` arm had median **4.080461**, with zero of 20 below one. These are timings from a single host. [Archived observations](raw_parallel_ab.json.gz) · [Published summary](summary_parallel_ab.json) [pcc:unverified]

## Which targets and timings are paired?

A and B use the same curve $y^2=x^3-3x+21$ on $p=2^{31}-1$, with generator $(1,327109005)$. An independent PARI point count gave $n=2147487637$. Both $p$ and $n$ are prime. A and B use disjoint sets of 20 points. The four arms within each seed use the same point. All 40 points occur in the earlier study, which generated them deterministically from the frozen seeds. Thus the experiment measures one group size on a reused target panel. [Iteration-1 targets A](../prime_ic_online_20261209/raw_online_A.jsonl) · [Iteration-1 targets B](../prime_ic_online_20261209/raw_online_B.jsonl) · [Frozen protocol](PROTOCOL.md) [pcc:unverified]

For each target and arm, the denominator is the median of the five verified rho wall times recorded in that same invocation. The summary takes the median of the 20 per-target ratios. The archive contains 160 candidate outputs and 800 reference outputs. Each target's five reference trajectories have identical iteration counts when repeated across the four arms. Those repetitions measure the same target again. The candidate's cold clock starts after curve, generator and public target construction and includes setup and final verification. Its four-worker time is compared with a serial rho clock, so the ratio describes elapsed time on the tested hardware. [Driver](run_parallel_ab.py) · [Clock boundaries](runner.rs#L1821) [pcc:unverified]

## Replay

Run `python3 verify_parallel_ab.py` in this directory. The verifier checks the frozen seed and arm coverage, the five reference repeats, all candidate outputs by forward multiplication, and the equality of every reference scalar to its coordinate-verified candidate. It recomputes all nine published statistics for each of the eight arm/configuration combinations. The input check hashes the sorted iteration-1 records `[instance,seed,p,n,a,b,gx,gy,qx,qy]` as compact JSON and compares that digest with the iteration-2 records. Raw clocks come from the original host. [Verifier](verify_parallel_ab.py) [pcc:unverified]

The protocol also calls for three additional A/A runs and a negative control. The archived 960-row file contains the paired timing panel. It includes no separately labelled outcomes for those controls. There is no S59 timing or size-scaling estimate in this panel. [Iteration-2 archive](https://github.com/isogeny-labs/crypto/tree/cf029c02b3c7d56b465484a7a4008b87aec14608/research/prime_ic_parallel_20261209)

## Iteration 25 addendum — batched inversion in the sharded builder (paired gain)

**Change.** The sharded builder (`build_pair_graph_sharded`, the `build >= 2`
path) did a Fermat inversion per pair (61 Montgomery muls; ~99% of the
build's compute). It now ports the serial builder's flush structure: per row
i, the double-case denominator (2y_i) and all pair denominators (x_j − x_i,
j > i) are collected and inverted in one batch (`Fp::batch_inv`, already used
by the serial builder and the collector's probe blocks — zero-safe: a zero
denominator keeps inverse 0, the same `inv(0)` garbage-key behaviour the
frozen protocol records). Inverses are unique, so the keys are bit-identical
to the per-pair inversion they replace; insertion order is unchanged. The
frozen mirror chain (`build_pair_graph`, anchor64) is untouched.

**Invariance (all pass).**

- 31-bit frozen check (seed 731001, 48x32, workers=1, build=2): d=1604390425,
  verified, fixture_match, trials=92160, hits=101 — identical to the old
  binary and to the PROTOCOL.md frozen values; entries=1160632,
  collapsed=19784 identical.
- 20-seed paired panel (seeds 731001..731020, 48x32, workers=4): d matches
  on 20/20 (`batch_inv_panel_31bit.json`).
- 34-bit (seed 742001, p=17179869143, 48x32, workers=4): d=5973275337,
  rank=49, verified, fixture_match — identical old/new.
- workers=4 trial/hit counts differ between binaries as documented
  (timing-dependent walk scheduling; the w=1 arm is the deterministic
  control and matches exactly).

**Paired gain (same host, paired runs).**

| config | build (graph_ms) | cold (cold_ms) |
|---|---:|---:|
| 31-bit w=1 | 66.5 -> 16.1 (4.1x) | 73.0 -> 21.3 (3.4x) |
| 31-bit w=4 | 69.3 -> 15.2 (4.6x) | 71.6 -> 17.3 (4.1x) |
| 20-seed panel | median cold speedup 3.78x (3.10-4.12) | ratio median 6.78 -> 1.89 |
| 34-bit w=4 | 70.6 -> 16.6 (4.25x) | 80.4 -> 25.9 (3.1x) |

**Ratio projection.** This host's rho is ~4x faster relative to the build
than the A/B host (old-binary ratio here 6.78 vs the published 0.84 at A).
The build is 82% of the published A-configuration cold (37.3 of 45.2 ms);
scaling by the measured cold gain (3.8x on the build-dominated part) projects
the A/B-host single-target cold ratio from 0.84 to ~0.22-0.32 — a decisive
single-target cold win at A, to be confirmed by re-running the frozen A/B
panel on that host. On this host the new ratio is 1.89 (0/20 below rho, vs
0/20 before but 3.6x closer).

**Downstream (iteration 26 candidates).** (1) Re-run the frozen A/B panel on
the A/B host to confirm the projected ~0.22-0.32 ratio. (2) Re-run the
amortized sweep: setup drops ~4x (37 -> ~10 ms at 48x32/34-bit), projecting
the amortized cold ratio from ~0.48-0.55 toward ~0.2. (3) Re-test the
refuted larger-base lane: N=3072/4096 builds drop from 169/318 ms to
~40-75 ms — the N^2-vs-online tradeoff that refuted the lane may shift its
optimum.

All numbers [pcc:unverified]; single host; paired same-host runs; no pcc ids;
no benchrec record.

## Iteration 26 addendum — confirmation runs (frozen panel, growing-n, projection)

- **Frozen A-panel (20 targets, seeds 730001..730020, 48x32, w=4, 31-bit,
  paired old/new, this host):** cold gain median **3.90x** (3.54-4.30);
  ratio median 7.16 -> 1.84; d matches 20/20; all verified
  (`frozen_panel_batchinv_31bit.json`).
- **A/B-host single-target projection (build-gain basis):** the build is
  82.5% of the published A cold (37.3 of 45.2 ms); applying the measured
  build gain (4.3x at w=4) gives cold ~16.6 ms vs rho ~53.8 ms — ratio
  **~0.31** (the earlier ~0.22 figure over-transferred the gain: this host's
  cold is 96.8% build, the A/B host's 82.5%). Confirmation requires the A/B
  host.
- **Growing-n single-target (this host, new builder):** 96x32 ratio 5.6-11.7,
  128x32 13-26 (build 75-100 / 183-193 ms; `scaling_batchinv_31bit.json`).
  A/B-host projection: 96x32 ~1.1 (parity), 128x32 ~1.8 (loss) — the win
  holds at A and near-parity at 2x size; the N^2 build wall bounds the
  single-target win; a sub-quadratic build is the next lever.

All numbers [pcc:unverified]; single host; paired same-host runs; no pcc ids;
no benchrec record.

## Iteration 27 addendum — host blocker, the N^2 wall analysis, and the T3 candidate doc

**Host blocker (recorded, requirement left open).** The A/B-host re-run of
the frozen panel (confirming the projected ~0.31 single-target win at A) is
blocked in this session: no ephemeral CLI (`taskq/deploy/ephemeral/cli` not
built), no AWS identity (`aws sts get-caller-identity` empty), no kubectl.
Unblock: any reachable host (ephemeral runner build + AWS creds, or EKS, or
the original A/B host) runs `run_parallel_ab.py` / the frozen seeds
730001..730020 with the committed runner.

**The N^2 build wall is structural at current yield (analysis).** Two oracle
families for the relation step:

- Pair-sum table (current): O(N^2/2) pair-sums + hash inserts, O(1) probe
  per walk point.
- On-demand oracle: per walk point, N point additions + N bitmap lookups
  (the PairBitmap exists), hit at index i gives the relation.

Break-even: N^2/2 pair-sums (~40 cycles each, batched inversion included)
vs W·N point additions (~15 cycles each) gives W* ~ N (about 2000 walk
points at N=1536). The measured yield is ~0.11% (101 hits / 92160 trials at
48x32/31-bit), so the walk count to 49 relations is W ~ 45000 >> W* — the
table wins by ~30-60x at current yield. On-demand becomes competitive only
at a yield ~2.4% (about 22x the measured yield): a larger/denser factor
base or better walks. So the N^2 wall is structural for this pipeline family
at current yield; the levers are yield (22x) or a different oracle family
(the k-SUM round's D-table route, priced 24-44 bits with in-batch cold-add
ratios 6.98-21.87x, is the registered alternative; integrating it into the
single-target pipeline is a bigger project). The amortized track is
unaffected (setup amortized over k targets; ratchet 0.375 stands).

**T3 candidate doc.** `T3-SUBEXPONENTIAL.md` (this directory): the
Kaarelson-engine route as a T3 (subexponential) candidate per
`docs/ic/SUCCESS_CRITERIA.md` §3 — family/parametrisation (partial, flagged),
the two-tier complexity statement (Tier A: Lean-stated 2^o(L) decomposition
oracle; Tier B: full-algorithm heuristic analysis, reported as heuristic),
named heuristics H1-H3 with the tests already run (H3: the mirror's 2^{o(L)}
network growth at 8 sizes, iterations 14-15; H2: the pair-sum yield anchor),
preregistered falsification conditions F1-F3, and the five remaining
obligations (computable engine extraction; >= 8 sizes of full-algorithm cost
with o(1) treatment + held-out + exponential-competitor fit; the yield
criterion for the engine route's call structure; the Lean conditional
theorem; T2-style review). The pair-sum pipeline's own relation collection
is O(N^2) — polynomial, not N^{o(1)} — so the pipeline alone is not a T3
candidate; the engine route replaces it.

All numbers [pcc:unverified]; single host; no pcc ids; no benchrec record.

## Iteration 28 addendum — the single-target base-size cost model: the win is at a SMALLER base

The published A standing (48x32) was not the single-target optimum. The cost
model (iteration 27): cold ~ N^2/2 · c_build + (need·n/N^2) · c_trial — the
build shrinks as N^2 while the trial cost grows as 1/N^2 (yield ~ N^2/n), so
the optimum N* ~ (2·need·n·c_p/c_b)^{1/4} ~ n^{1/4}. Measured with the
batched-inversion builder (workers=4, build=2, this host, 3 seeds per cell,
`base_size_cost_model.json` / `base_size_cost_model_34bit.json`):

| size | base | N | cold ms | ratio | yield | build ms |
|---|---|---:|---:|---:|---:|---:|
| 31-bit | 24x32 | 768 | 7.1 | **0.65** | 0.025% | 3.8 |
| 31-bit | 32x32 | 1024 | 8.8 | 0.67 | 0.048% | 7.1 |
| 31-bit | 40x32 | 1280 | 12.1 | 0.93 | 0.078% | 9.8 |
| 31-bit | 48x32 | 1536 | 18.5 | 1.51 | 0.110% | 16.4 |
| 34-bit | 24x32 | 768 | 18.5 | **0.55** | 0.003% | 3.8 |
| 34-bit | 32x32 | 1024 | 18.4 | **0.55** | 0.006% | 7.5 |
| 34-bit | 48x32 | 1536 | 25.2 | 0.75 | 0.015% | 17.2 |

- **The model holds:** yield scales as N^2 (0.025% -> 0.110% for 2x N);
  build is p-independent (3.8 ms at N=768 in both sizes); the optimum is
  flat near N* (34-bit: 24x32 and 32x32 tie at 0.55, consistent with
  N* ~ 1024-1290 at 34-bit vs the n^{1/4} prediction ~1.68x the 31-bit N*).
- **Single-target cold win at growing n (this host):** the ratio is below 1
  at both measured sizes at the optimum base (0.65 at 31-bit, 0.55 at
  34-bit); rho grows 2.55x for 8x n while optimum cold grows 2.6x — the
  ratio is ~constant across the measured range. Beyond 34-bit: model
  extrapolation (ratio ~constant), labelled as such.
- **Host dependence:** on this host (rho ~13 ms, fast relative to build)
  the small base wins decisively (0.65 vs 1.51 at 48x32). On the A/B host
  (rho ~53.8 ms, build ~2.27x slower) both 24x32 and 48x32 project to
  ~0.31-0.32 — the optimum base is host-dependent; the cost model predicts
  it for any host.
- The published standing (0.84 at 48x32, A/B host, old builder) stands as
  published; the new statement is base-specific: **at the optimum base the
  single-target cold ratio is 0.55-0.65 on this host, below rho.**

All numbers [pcc:unverified]; single host; 3 seeds per cell; no pcc ids; no
benchrec record.

## Iteration 29 addendum — growing-n scaling at 37/40 bit: the win holds through 37 bit, crosses 1 by 40 bit

Measured with the batched-inversion builder (workers=4, build=2, this host,
2 seeds per cell; primes p = 137438953447 (37-bit, n = 137438525131 prime
order) and p = 1099511627689 (40-bit); `growing_n_37_40bit.json`):

| size | base | N | cold ms | ratio | yield | build ms | rho ms |
|---|---|---:|---:|---:|---:|---:|---:|
| 37-bit | 48x32 | 1536 | 68.3 | **0.38** | 0.0020% | 17.1 | 180.6 |
| 37-bit | 56x32 | 1792 | 83.5 | 0.47 | 0.0026% | 22.0 | 180.6 |
| 37-bit | 64x32 | 2048 | 84.7 | 0.47 | 0.0034% | 31.7 | 180.6 |
| 40-bit | 96x32 | 3072 | 511.8 | 1.77 | 0.0008% | 79.3 | 289.9 |
| 40-bit | 112x32 | 3584 | 627.0 | 2.17 | 0.0011% | 108.7 | 289.9 |

- **Optimum-base scaling ~n^{1/3} holds** (with need = A+1 ~ N/B the cost
  model gives N* = (n·c_t/(B·c_b))^{1/3}): N* ~ 1780 at 37-bit (measured
  best 1536-1792) and ~3570 at 40-bit (measured bracket 3072-3584; the
  112x32 cell at N* is worse than 96x32 — the curve is flat there).
- **The single-target win holds at 31-37 bit** (ratios at the optimum base:
  0.65 / 0.55 / 0.38-0.47) and **crosses 1 by 40 bit** (1.77-2.17). The
  crossing is real, not a base-choice artifact: both 40-bit cells bracket
  N*.
- **Why it crosses:** cold is trial-dominated at 40-bit (~460 of 512 ms;
  ~12M trials at yield 0.0008%), and the per-trial cost roughly doubles
  37->40 bit (restart overhead as the yield halves, or host effect), so
  cold grows ~7.5x while rho grows only 1.6x (rho 180.6 -> 289.9 ms, less
  than the sqrt-n factor 2.83 — host-dependent rho). The ratio grows with n
  (cold ~ n^{2/3}-ish vs rho ~ n^{1/2}) and crosses 1 between 37 and 40
  bit on this host.
- **Honest scope of the single-target branch:** the win is real and
  measured at 31, 34, 37 bit (ratio 0.38-0.65, below rho) at the
  optimum-base scaling ~n^{1/3}; it does NOT extend past ~37-40 bit on this
  host. A/B-host confirmation of the 48x32 projection (~0.31) remains
  blocked on host access; the optimum-base ratios here are this-host
  numbers.

All numbers [pcc:unverified]; single host; 2 seeds per cell; no pcc ids; no
benchrec record.

## Iteration 30 addendum — the 37->40-bit crossing mechanism: the cap, and a refuted cache hypothesis

**The 48x32/40-bit failure was the trial cap, not a bug.** The JSON's
`relation_trials: 0, hits: 0, rank: 0` was misleading: main discards the
stats when the collector returns None (`if let Some((basis, stats))`), so
rank < need reads as zeros. Instrumented funnel exit:
`rank=47 total_trials=50000896 hits=96 indep=47 dep=49 need=49` — the
parallel run hit the 50M total-trial cap two rows short of rank 49 (the
serial arm barely made it: 48.6M trials -> rank 49). At 40-bit with N=1536
the yield is ~2e-6, so ~50M+ trials are needed: the cap is binding below
the cost-model optimum for this size. The committed runner keeps the 50M cap
(panel comparability); the sweep used a raised-cap debug binary (400M,
`/tmp/runner_cap.rs`, experiment-only).

**The cache hypothesis is refuted.** With the raised cap, the 40-bit sweep
(completes at all bases; `cache_aware_sweep_40bit_cap400.json`):

| base | N | cold ms | ratio | trials | per-trial | table MB/shard |
|---|---:|---:|---:|---:|---:|---:|
| 48x32 | 1536 | 562.2 | 2.12 | 55.0M | 9.9 ns | 9.4 |
| 64x32 | 2048 | 630.7 | 2.36 | 55.7M | 10.7 ns | 16.8 |
| 80x32 | 2560 | 534.4 | 2.01 | 36.1M | 13.5 ns | 26.2 |
| 96x32 | 3072 | 507.2 | 1.74 | 37.0M | 11.6 ns | 37.7 |

Per-trial cost is ~10-13 ns FLAT across table sizes 9.4-37.7 MB/shard — the
host's 128 MiB L3 (Threadripper PRO 9975WX, 4 instances) holds the working
set (<= 75 MB for two shards); there is no DRAM cliff. The earlier
"per-trial 107 ns at 96x32" was an artifact of the discarded-stats bug
(the trial estimate was ~12M; the real count was 50M at the cap).

**The crossing is trial-driven, with rho noise.** At 40-bit the ratios are
> 1 at every tested base (1.74-2.36): cold is trial-dominated
(trials ~ n/N^2, per-trial ~10 ns), and rho grew only 1.6x (181 -> 291 ms)
against the sqrt-n prediction 2.83x in this host session — the 37-bit rho
(181 ms, ~1.5M iterations) ran above its sqrt-n expectation (~985k
iterations), so the 37->40 ratio jump (0.38 -> 1.74) is inflated by rho
measurement noise at these sizes. The asymptotic model (ratio ~ n^{1/6} at
the cost optimum N* ~ n^{1/3}) predicts a slow eventual crossing; at 37-40
bit the rho variance dominates.

**Honest scope after iteration 30:** the single-target win is solid at
31-37 bit (ratio 0.38-0.65 at the n^{1/3}-scaled optimum base); at 40 bit
it is a loss on this host (1.74-2.36) with the cap caveat (small bases need
the raised cap to complete); the crossing mechanism is trial count
(proportional to n/N^2) against rho (~sqrt n), with host rho noise
significant at 37-40 bit. A/B-host confirmation remains blocked on host
access.

All numbers [pcc:unverified]; single host; 2 seeds per cell; no pcc ids; no
benchrec record.

## Iteration 31 addendum — the stride lever is dead (negative result)

Hypothesis: the collector stride is coupled to the rank target
(need_cols = N/stride + 1 anchors + walk + alpha columns), so a larger stride
shrinks the rank target and the hits/trials needed — predicting stride 64 at
40-bit gives ~23M trials (ratio ~0.85) and stride 128 ~12M (~0.47), extending
the single-target win past 40 bit.

Test (stride override added to the generator as arg 10; `need` was already
overridable as arg 8; d extracted at `solved[need-1]`, == `solved[A]` when
need == A+1): at 40-bit, N=1536, seed 742001 —

- stride 32 (control, need 49): d=231684994585 verified, trials 46.9M,
  hits 104, rank 49, ratio 1.34 (rho 363 ms this session).
- stride 64 (need 25): **d=680164064093 WRONG (verified=false)**, rank 25
  (full), trials 42.2M, hits 77. The true d does not come out of the solve
  at the walk-column position.
- stride 128 (need 13): not reached (stride 64 already wrong).

Two independent failures: (1) **correctness** — the stride-64 relation system
does not recover d at the walk-column position (either the position rule is
stride-dependent or the coarser anchor system under-determines d); (2) **gain**
— trials fell only 46.9M -> 42.2M (1.11x), not the predicted 2x: coarser
anchors degrade hit independence (rank/hits 49/104 = 0.47 -> 25/77 = 0.32),
offsetting the smaller rank target. Even with a correct d, stride 64 gives
cold ~437 ms / rho 363 ms ~ ratio 1.2 > 1 — the win does not extend.

**Conclusion: the stride lever is dead.** The anchor compression at stride B
is not a free knob: shrinking it breaks d-recovery and the independence loss
eats the rank-target saving. The win-extension levers that remain: the
D-table family (the k-SUM round's registered alternative oracle) or build /
per-trial cost reduction; both are bigger projects (iteration 32+). The
generator's stride-override patches were reverted (the committed runner is
unchanged); the negative result is recorded here.

All numbers [pcc:unverified]; single host; no pcc ids; no benchrec record.
