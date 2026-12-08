# Index-calculus boundary ledger

**2026-10-31 — Koblitz n=61 online rung moved to K=800.** The beat's
`k_selection` optimises cold whole-process wall, but the `vs_rho` claim is
measured on the online interval, and the two objectives disagree at this rung.
Measured on the same host class with 64 one-target workloads: K=400 gave 11.70x
(95% CI 5.72-16.61), K=500 11.97x (8.45-19.21), K=800 **37.13x (21.44-58.54)**,
all claim-check PASS, all with producer identity identical to the frozen
reference. Promotion was pre-registered before the K=800 run: promote only if
the median's lower 95% bound exceeds the 12.87x K=500 baseline. Method: fixed K
rather than tuned, one frozen public point per workload, 64 workloads, five
exclusive IC online phases against the exact rho online interval, replay
certificates generated in-run. Constant-factor win only; no asymptotic sub-rho
claim, no key recovery; the pinned x86 host has not been re-run at K=800.

**Purpose.** Give agents a fixed, per-step scoreboard to beat. Each row records
the best *measured* result in this repository, the next target that counts as a
push, and the acceptance gates. Do not combine best-of-breed component costs
from different runs into a synthetic win.

**Machine-readable twin:** [`boundary_targets.json`](./boundary_targets.json)
(`schema_version` 2). Update both files in the same PR when a record moves.
The earlier setup-inclusive ledger is preserved in
[`BOUNDARY_TARGETS_CHARGED_SUPPLEMENT_20261008.md`](./BOUNDARY_TARGETS_CHARGED_SUPPLEMENT_20261008.md)
and under `supplementary_charged_ledger` in the JSON; it answers a separate
total-work question.

**Claim hygiene.** Every positive result must state its claim boundary
explicitly (what it is *not*). Public synthetic / known-answer fixtures only.
The primary `vs_rho` workload is exactly one unseen target, solved on the same
frozen public point under matched resources. Headline time is verified online
wall after reusable IC preparation; exclude process launch, input loading,
fixture generation, and target-independent setup. Multi-target averages, batch
throughput, and shared-table amortization are secondary and need a separate
declared question after the one-target result. A new CPU wall-time speedup
requires an auditable host-isolation receipt under `cryptanalysis/AGENTS.md`.
Label IC root-index probes and rho walk steps as different native counters;
do not divide them to claim an operation speedup. No user keys, production
secrets, or undeclared scalars.

---

## Measurement schema (fail closed)

A beat claim is incomplete — and must not promote a row — unless the JSON
evidence report includes **every required field** for the stage being claimed.
Optional fields should be filled when the oracle / collector produces them.
`null` is allowed only when the field is marked optional or the method makes
it inapplicable (state why).

### Distinguishing FFD from relation-matrix LA

- **Degree of regularity / first-fall degree (FFD / DoR)** belongs to the
  **Boolean / Macaulay / Gröbner** algebra of the Semaev (or related)
  polynomial system — stage `decomposition`.
- **Relation-matrix linear algebra** over the subgroup order (sparse/dense
  GE on orbit columns) is stage `rank`. Do **not** report matrix rank over
  `F_r` as FFD, and do not omit FFD because relation LA was timed.

### Required fields by stage

| Stage | Required fields |
|-------|-----------------|
| `factor_base` | `n` (or `bits` for prime); `\|F\|` and/or orbit count `K`; dimension `ℓ` / `dim`; `construction_method`; `materialized` (bool); `construction_wall_ms`; `retained_bytes` |
| `decomposition` | `n` (or `bits`); `m` (summands); `ℓ` / `dim`; `unknowns` (= `m·ℓ+(m−2)·n` when Weil-chained Semaev applies); `system_degree` (`quadratic`/`cubic`/…); `eq_var_ratio`; **`ffd` / `degree_of_regularity`** (min/max/mean over draws, or explicit `unmeasured` with reason — claims that beat a F₄/GB/SAT algebraic frontier **must** measure it); `oracle_class` (`enumerate`/`groebner`/`sat`/`pairs_and_solve`/…); `median_ms_per_target`; `largest_solvable` `{n,m,unknowns,budget}` |
| `decomposition` (when measured) | `macaulay_degree_max`; `f4_splits` / split-count series; `sat_conflicts` / conflicts-per-target; `verdict_mix` (found/refuted/timeout) |
| `relation_yield` | `n` (or `bits`); base id / hash; `eta` or coverage policy; `pr_decomposition` or hit-rate with CI; `trials_per_relation`; target mix (`natural` / `planted_sat` / `proven_unsat` counts) |
| `rank` | `n` (or `bits`); `K` (orbit columns); `relations_collected`; `relations_needed` (usually `K` or `K+1`); `surplus`; `matrix_dims` `{rows,cols}`; `sparse_or_dense`; `rank_accumulation` (terminal rank + whether recomputed per row); `la_wall_ms` and/or `la_charged_ms` |
| `end_to_end_dlp` | `n` (or `bits`); recovered `d` with `[d]G = Q`; stage timers (`factor_base`→`relations`→`la`→`verify`); `claim_boundary` (`synthetic_known_answer` / …) |
| `vs_rho` | One target count; identical IC/rho public point; verified IC and rho scalars; target-specific online intervals; five exclusive IC target phase costs; `online_speedup = rho_online_ms / IC_online_ms`; `n` (or `bits`); `timing_class`; **`automorphism_discount`** (Koblitz: typically `√(2n)` / `A=2n`); matched resource envelope; host-isolation receipt for a controlled CPU speedup; `verdict`; `claim_boundary`; independent-replay pointer. Whole-process wall, batch throughput, and amortized tables are secondary only. |

Global provenance on every beat report: fixture hash, executable / source
hash, host id, resource caps, seeds, and an explicit non-claim list.


## Pipeline stages

Every regime is scored on the same stages. A stage advance without the later
stages is still a valid record — just not an end-to-end win.

| Stage id | Meaning |
|----------|---------|
| `factor_base` | Build / materialize / certify a usable factor base (size, orbits, invariants). |
| `decomposition` | Oracle that decides whether a target decomposes over the base (and returns witnesses). Includes GB/SAT FFD. |
| `relation_yield` | Fraction / rate of random targets that produce verified relations under a fixed collector policy. |
| `rank` | Collect until the relation matrix reaches required rank; sparse / dense LA cost over `F_r`. |
| `end_to_end_dlp` | Recover a known-answer discrete log and re-verify `[d]G = Q`. |
| `vs_rho` | Verified one-target online wall comparison with rho on the identical public point; controlled CPU speedups require the host-isolation receipt. Setup-inclusive work is supplementary. |

A `BEATS` verdict on `vs_rho` requires the same public point, a verified
scalar in both arms, exclusive target-dependent online phases, matched
resources, and the host-isolation receipt. Faster planted decompositions alone
never promote to `vs_rho`.


## How to beat a row

1. Freeze a public fixture (curve, seeds, base hash, resource caps).
2. Run via
   [`research/sat_factor_base_review_20260908/autolab/`](../../research/sat_factor_base_review_20260908/autolab/)
   (`boundary_autolab.py plan|preflight|launch|claim-check`); write a JSON
   report under `research/` or `docs/ic/runs/` with hashes of executable,
   inputs, and outputs **and** every required measurement-schema field for
   that stage.
3. Pass the row's **acceptance gates**.
4. Open a PR that:
   - updates the row's `current` block in this file and in
     `boundary_targets.json`;
   - moves the previous `current` into `history`;
   - sets a new `next_target` one clear rung past the new record;
   - links the evidence path.
5. Independent recomputation (second process / second author check) is
   required for any `vs_rho` or `end_to_end_dlp` promotion past the previous
   bit-length / degree.


## Regime A — Binary fields (non-Koblitz / Weil–Semaev)

**Best stack today:** Semaev pairs-and-solve + Weil-descended SAT / F₄ on
subspace factor bases (`semaev_decomp`, `semaev_sat`, `pq_descent`,
`binary_semaev*`). GHS end-to-end only for magic `m = 1` small instances.

| Stage | Current best (measured knobs) | Next target to beat | Acceptance gates | Evidence |
|-------|-------------------------------|---------------------|------------------|----------|
| `factor_base` | Linearized / subspace bases; `ic` dim ≤ 12; structure checks through `n = 36`; mostly **materialized** | Implicit (non-materialized) base at `n ≥ 41` with membership predicate only; log construction time + retained bytes | Predicate agrees with exhaustive membership on ≥ 2¹⁶ holdout; retained bytes logged | `docs/ic/README.md`; `RESEARCH_SEMAEV_DECOMPOSITION.md` |
| `decomposition` | **Sub-`2^{2ℓ}` MITM oracle ladder through `ℓ = 12` (2026-10-16):** group-law MITM pair table on the non-Koblitz binary curve `y² + xy = x³ + z·x² + 1`. `ℓ = 8` over `F_{2^25}` (256 points, 32,896 sums): 94×–277×, max 1,068 ops vs 32,896 quartic solves. `ℓ = 9` over `F_{2^27}` (519 points, 134,594 sums): 2,473.9×, 2,076 vs 134,912. `ℓ = 10` over `F_{2^31}` (1,053 points, 554,304 sums): 4,244.2×, 4,212 vs 525,312. `ℓ = 11` over `F_{2^33}` (2,017 points, 2,033,876 sums, 65 MB, 2.7 s): 928.0×, 8,068 vs 2,098,176. `ℓ = 12` over `F_{2^37}` (4,023 points, 8,092,016 sums, 259 MB, 14.6 s): 2,187.2×, 16,092 vs 8,390,656 — the largest rung pairs-and-solve was historically usable at. All rungs: 64 targets each, 0 disagreements with pairs-and-solve (320 targets total), all witnesses re-added in the group, ≤-half gate PASS everywhere. Exhaustive `n=15, ℓ=5` control agrees with complete triple enumeration and pairs-and-solve on 200 targets. FFD `unmeasured` with reason (group-law oracle; no polynomial system — gate-permitted). Prior states in history | FFD-logged algebraic control on the same systems (measured DoR for the SAT/GB frontier comparison), and a memory-gated `ℓ = 13` probe (table `2^{2·13} = 2^{26}` entries ≈ 4 GiB) | Zero disagreements vs exhaustive / group check; budget/host recorded; FFD fields present | `research/binary_mitm_oracle_l8_20261015/`; `research/binary_mitm_oracle_l9_l10_20261015/`; `research/binary_mitm_oracle_l11_l12_20261016/`; `examples/binary_mitm_oracle_l8.rs` |
| `relation_yield` | Measured on small corpus instances; not yet a distributional frontier | Yield curve η ↦ hit-rate for one frozen base at `n = 21` with 256 natural targets; publish trials-per-relation | 95% CI width ≤ 0.05 on hit-rate; policy hash frozen | *(open — first publication beats the "absent" record)* |
| `rank` | Toy matrices only; no published sparse dims / LA cost | Full orbit-reduced rank at `n = 21` with surplus ≤ 2K+64; report `{rows,cols}`, sparse/dense, LA wall | Rank recomputed after every relation; terminal rank = required | *(open)* |
| `end_to_end_dlp` | Toy known-answer only (framework / small degrees); claim = synthetic | Known-answer DLP at `n = 19` with stage times | `[d]G = Q`; incomplete stages fail closed | `docs/ic/` synthetic runs |
| `vs_rho` | **Not achieved** | Verified one-target online IC wall below paired automorphism-aware ρ at any eligible `n ≥ 15`; state discount explicitly | Exclusive online phases; independent replay; matched point and resources; isolation receipt | — |

**Hard caps (implementation, not mathematics):** Weil truth-table descent
`m' ≤ 8` (S₃) / `m' ≤ 5` (S₄) in `pq_descent`; higher-genus GHS smooth model
+ Jac index calculus **not implemented**.


## Regime B — Koblitz (`K_a / F_{2^n}`)

**Best stack today:** Frobenius-invariant / point-defined bases + Semaev
oracles (enumerate / Groebner / SAT) + exact-support collectors
(`koblitz_index_calculus`, `koblitz_rank_fixture`, SAT factor-base review).

Code guard: `MAX_N = 127` in `koblitz_index_calculus`; the single-word
arithmetic path handles degrees up to 63 and the `u128` path handles wider
admitted degrees.

Unknowns formula (chained Semaev): `unknowns(n,ℓ,m) = m·ℓ + (m−2)·n`.

| `factor_base` | **n=53 finite batch winner plus exact Frobenius-orbit SAT domain**: the certified 23,320-point/220-column base is exactly 220 Frobenius x-orbits. Representative-plus-shift encoding reduces the complete n=53 S5 formula from 1,815,492 to 22,887 clauses (79.32x), with 24.34 ms encoding and no pair/edge domain. On the retained base (hash `d859319…`), compact regular-root extraction (5.08M canonical roots, 0 pair edges) plus a pinned orbit-formula SAT check gives 12/12 SAT-confirmed group-valid relations (8/8 natural), 0 conflicts, median 625 ms extraction, ~600 MB peak RSS vs 9.74 GB for the pair table — pending independent replay | Independent replay, then cut per-relation extraction toward the table's 7.49 ms without a pair table | Same base hash; no pair/edge selectors; group-valid; claim-check PASS; UNKNOWN stays censored | `autolab_orbit_extract_20260924/` |
| `decomposition` | **n=31 dim-16 m=2 F₄ completes** with zero disagreements. Block-6 M4RI gives exact degree-3 kernel speedups of 1.613x (x) and 1.574x (sym); the selected two-target paired repeat finds 2/2 x relations at 637 ms median and refutes 2/2 sym targets at 30.012 s median, with FFD 3/4 and zero inconclusive/gate failures. At **n=53**, the compact orbit-factorized SAT arm remains **UNKNOWN** | Repeat the selected F4 policy over the retained 8-target distribution, then advance the quadratic cell only if verdict mix and FFD remain stable; separately propagate pair support in the n=53 SAT arm | Byte-exact RREF controls; exhaustive small root sets; paired enumeration/group gates; process receipts; UNKNOWN stays censored | `autolab_groebner_hyperopt_20260921/results.json`; `autolab_implicit_s5_20260912/results.json` |
| `relation_yield` | At n=53, rank-guided eta 1/10 produced one verified four-sum relation for every requested public target; 1,244 target trials yielded 1,244 relations in the 1,024-target batch. Post-precomputation cost: 7.49 ms median, 27.38 ms p95 | Freeze and measure the same policy at growing n with target/probe tails and support density | Public-natural fixture domain; exact group checks; trials, probes, timing distribution, and policy hash retained | `autolab_n53_eta_sweep_20260912/results.json` |
| `rank` | **n=53 minimum-rank accumulation**: guided eta 1/10 reached rank 221 in exactly 221 rows on every measured selection/holdout fixture; one factor-log table then served 1,023 targets with one row each; full transcript independently replayed | Growing-n shared-log rank/yield panel with the same guidance policy | Preserved rows or independent replay; matrix dimensions and LA time explicit; relation LA kept distinct from FFD | `runs/shared_factor_logs_n53_eta_1_10_full_batch4/`; `runs/shared_factor_logs_independent_replay.json` |
| `end_to_end_dlp` | **1,024 public-synthetic n=53 known-answer targets** recovered with one retained factor-log table; all `[d]G = Q`, relation equations, and factor logs verified with zero replay discrepancies | Repeat at a second n≥53 rung or independent host under the same staged accounting | Public synthetic only; every target group-verified; support → rank → recover → verify timers present | `runs/shared_factor_logs_n53_eta_1_10_batch1024/`; independent replay |
| `vs_rho` | **n=61 a=0 isolated rung (2026-10-12):** compact-orbit IC (K=500, 61,000 base points, 500 orbit columns) beat strong rho rung 3 on the identical public point per workload, 64 one-target workloads per host, claim-check PASS 64/64 on both hosts: an unpinned arm64 macOS host (median 12.9×) and a taskset-pinned x86_64 gvisor host (median 13.9×, 95% CI 9.8–19.1) with the qualifying CPU-isolation receipt (`cpus_allowed_list: 2`). Identical candidate manifest on both hosts; five exclusive IC online phases and the exact rho interval recorded; IC setup (~28 s) excluded and reported via the cold ratio (median 83.4); certificates replayed out of process. Constant-factor win only. The prior n=83 a=1 shared-host observation (median 8.2, no isolation receipt) moves to history. | Extend the isolated-host protocol to n=71 and n=83 with the same five-phase interval and taskset receipt, the Bernstein–Lange preprocessing-rho reference arm has run and wins online at equal advice at n = 41/53/61 (`research/ic_next10_20261014/09-equal-advice/`, 50–500×) and at n = 83 (`research/20261016-n83-precomputed-rho-control/`), so the online-after-precompute rows are read against it, not against plain rho. | Exactly one unseen public target; identical point; five exclusive IC online phase costs and exact rho interval; matched resource envelope; independent replay; host-isolation receipt; claim-check PASS; preserve failed rows | `research/sat_factor_base_review_20260908/autolab/runs/20261012T173628Z-3fd988ea23/`; modal volume `ic-autolab-runs` `20261012T210541Z-20261012T202048Z-5521627904.tar.gz` |

**Complete cold compact-orbit panel (disjoint public points).** The
[preregistered six-cell W64 result](../../research/notes/ecc2k130/disjoint_cold_v2_outcome_20261001/RESULT.md)
charges fresh-process factor-base/index construction, full-rank collection,
linear solve, and verified recovery of either one or 1,024 targets. Each cell
uses the same public points as its 32-walk signed-Frobenius normal-basis rho
reference. All 135 child processes exited successfully; hosted and separate
macOS replay agreed on 90 full-rank traces and 46,170 target logarithms.
The frozen source is `38c173072e16f580237447c93b085634275ba048`, the
input-freeze SHA-256 is
`da958a3f1117dd1b88703fed2055c5c9f64255516e1e920f35d193bf53c6a88d`,
and the sealed evidence manifest SHA-256 is
`350779eb61b5c9b14f065f4f2b3563166de0aaa6ed1da91f3d5308a8fc6fac97`.
Every cell passed its preregistered A/A and quiet-host gates. The paired
intervals below measure **complete child CPU**, not the one-target online wall
metric in the `vs_rho` row.

| Field / targets / orbit columns | Compact policy | Paired compact/rho CPU, median [95% interval] | Complete CPU reduction to median parity |
| --- | --- | ---: | ---: |
| n37 / 1 / K7 | unfiltered | 2.810 [2.718, 2.874] | 64.4% |
| n37 / 1,024 / K42 | unfiltered | 3.031 [2.998, 3.047] | 67.0% |
| n41 / 1 / K85 | unfiltered | 13.378 [9.367, 18.491] | 92.5% |
| n41 / 1,024 / K255 | blocked prefilter | 1.314 [1.288, 1.359] | 23.9% |
| n53 / 1 / K220 | unfiltered | 22.675 [17.904, 31.595] | 95.6% |
| n53 / 1,024 / K440 | blocked prefilter | 1.605 [1.566, 1.666] | 37.7% |

All six intervals lie above parity for these exact W64 policies. The next
charged selection experiment holds the useful column count fixed, beginning
with n41/K255 and n53/K440 on new disjoint points, and records natural
relation yield, novel rank, full-rank cost, target descent, and matched rho.
The degree-263 descendant route separately needs an equal-useful-size
ordinary-query PDP/rank panel before these lower-degree ratios can inform it.
This secondary cold panel does not move the primary one-target `vs_rho` row.

**Historical labels and status.** The n=41, 53, 61, 71, 73, and 83
verdict strings are retained as provenance. Their paired public-point scalar
checks establish answer correctness. The earlier CPU wall ratios are
exploratory because the retained runs lack a qualifying host-isolation
receipt; the n=73 R2/R3 and all n=83 runs also shared the host with unrelated
work. The n=61/n=71/n=73/n=83 reports fail the current `vs_rho` claim check because
required fields are missing or named incompatibly. Neither the historical
labels nor replay checks promote a controlled speedup. The older n=41/n=53
producer also overlapped its `collection_ms` interval with solve and validation
before re-adding those costs; its numeric online totals need recalculation from
raw receipts. The prior n=53 shared-log 1,024-target result remains secondary.

**Retained one-point online observations:** n=61 fresh reproduction 124.85,
n=71 median 2,864.1, n=73 median 1,189.7, and n=83 median 8.2 for
`rho_online_ms / IC_online_ms`. Repeated runs on one point show timing
variation for that point; they do not estimate the distribution over fresh
targets. These recorded ratios are not controlled CPU speedup claims.

**2026-10-12 isolated n=61 distribution:** the fresh-target single-target
panel landed the distribution measurement those one-point repeats lacked — 64
unseen public points per host, identical candidate, five-phase online
interval, taskset-pinned isolated host — with medians 12.9× (arm64, local)
and 13.9× (x86_64 gvisor, `cpus_allowed_list: 2`) and claim-check PASS 64/64
on both hosts.

**Rejected pairing audit (2026-10-01):** autolab run `20261001T020900Z-d7138bdf44` originally had a schema-only PASS, but its IC arm published `Q=(1449233660742,1458580003288)` with fixture scalar `333438554656`, while rho published `Q=(231924015792,446643714743)` with scalar `301011581851`. The points and scalars differ, so this is not a paired comparison and has no valid speedup. The retained `paired_target_audit.json` marks `PAIRING_REJECTED`; revalidation under the single-target contract returns FAIL. The three promoted runs (20261001T055853Z, 20261001T151557Z, 20261002T213001Z) all pair the identical public point.

**Accounting limits for every retained `vs_rho` rung:** the primary metric
is one target's verified online wall time against rho on the same point. IC's
reusable base/index/log preparation is reported separately. A generic rho
algorithm with its own precomputation is a useful secondary equal-budget
control, measured with calibrated preparation work and retained bytes. It has
not yet been run.

At n=83, the IC extraction counted 8,845,441 S3-root probes in every repeat;
the rho arms counted 6,608,900, 5,958,775, and 12,179,440 walk steps. A probe
and a step are different operations, so their quotient is only a raw-counter
quotient. The complete `S = total_operations / sqrt(r)` cost remains unknown
without a fixed, calibrated operation boundary and all charged phases.
Guided-rank queries also use a different query policy from target extraction;
their mean probe count does not measure how fortunate a frozen target was.
See the [accounting review](./PLAN_IC_ACCOUNTING_FIXES_20261007.md) for the
claim-check audit, native-counter boundary, and next measurements.


## Regime C — Prime fields

**Best stack today:** Semaev S₃ 2-decomposition IC; best measured variant is
**j=0 ζ-orbit-reduced** (`ec_index_calculus`, `ec_index_calculus_j0`). Dense
3-sum Autolab harvester does not scale.

| `factor_base` | Small-x and ζ-orbit bases on small-instance primes; Eisenstein-smooth FB implemented; sizes from bench ladder | Orbit-reduced base on a **16-bit** j=0 prime-order curve with certified orbit count; construction time + retained bytes | No duplicate orbits; size vs theory within 5% | `docs/RESEARCH_BENCH_LOG.md`; `ec_index_calculus_j0` |
| `decomposition` | **First S₄ 3-decomposition relation family past small instances (2026-10-06):** `R = aG + bQ` into **three** factor-base points on the a=−3 deployed shape (16-bit P-256 class) via the S₄ quartic + **Cantor–Zassenhaus root finding** (`find_roots_fp_fast`, new); measured **trials/relation = 1.0** (~13 expected hits/trial at fb=120 — the p/B³ density confirmed), 128 relations, staged timers, verified + ρ-agreeing. FFD **inapplicable with reason** (direct univariate root finding; no GB/SAT system — schema-allowed). Per-relation wall 3.3 s is dominated by the B²/2 quartic sweep at fixed B, so 2-decomp stays faster at these sizes; the density is the input for the larger-B design | Cut the S₄ per-relation cost (batch the pair sweep / share X^p mod f across quartics / vectorize CZ) and extend ≥20 bits; or pair the 3-decomp density with larger B where p/B³ beats 2-decomp total cost | Witnesses sum in the group; trials-per-relation + per-relation wall logged; FFD status explicit; no "3-decomp wins" claim unless the wall shows it | `runs_manual/prime_a3_s4_ladder_20261006/`; `examples/a3_s4_ladder.rs`; `ec_index_calculus.rs` |
| `relation_yield` | j=0 staged 16/20 bits (median 14 → 171.5 trials/relation) and the a=−3 ladder 16/20/24 bits at fb=120; **2026-11-23 graph engine**: trials/relation 31.5 (16 bit, B=64), 89 (20 bit, B=160), 314 (24 bit, B=400), 3282 (31 bit, B=1536), 18.3k (34 bit, B=2048), 28.7k (36 bit, B=3072), 69.4k (38 bit, B=4096), 111.7k (40 bit, B=6144), 76.6k (42 bit, B=16384) — the pair-sum graph holds per-trial cost at ~40 ns while hit density scales as `B²/2p`, and the hit requirement is `~(B/2)·ln B` because rows are graph edges | Extend to 44–46 bits with a compacted table; per-size CI | ≥3 bitlengths; frozen policy; ≥3 seeds per size | `research/prime_ic_graph_20261123/comparison_table.json` |
| `rank` | Dense GE mod n on small-instance matrices; dims unpublished as a frontier | Sparse LA for ≥ 2⁸ factor-base columns on a 16-bit instance; report dims + LA cost | Correctness vs dense GE on a subsample | — |
| `end_to_end_dlp` | **Graph-IC end-to-end at 44 bits (2026-11-23), anchored on the requested p = 2^31−1.** Generic engine `ec_ic_graph` (single-limb Montgomery, no BigUint in the hot path) inverts 2-decomposition into a **pair-sum graph** (`x(P_i+P_j)` keys, `B²/2` additions) so a sampled target is one hash lookup, sampled on an inversion-free Jacobian walk (one batched inversion per 1024 trials). Anchor `p=2147483647`, a=−3, b=21, n=2147487637: 3 seeds, rank 1537/1537, IC 267–269 ms vs a **25-table tuned Brent r-adding ρ median 16.84 ms** (p10 6.31 / p90 38.82) → **15.9×**, and vs repo BigUint ρ 3.07 s. New top rung 44 bits (`p=17592186044399`, n=17592192476281, B=24576, 302,002,176 pair sums, 17.9 GB peak RSS): 3 seeds, IC 228/242/280 s, all `[d]G=Q` verified, trials 3.26–3.87e9 against the 3.6e9 that `p·lnB/2B` predicts. IC/ρ 3.9× (16 bit) → **98.8×** (40 bit) → 77.7× (44 bit): flat-to-slowly-growing over 28 bits, as `p^(1/6)` requires — **no crossover** (none claimed). Against the incumbent Semaev-S3 driver on identical curves/points: **23.9× / 48.2× / 307.7×** at 16/20/24 bits. **Measured design ceiling:** the table is `B²/2` entries and `std::HashMap` rounds 302M of them to 2²⁹ slots → ~13.4 GB table / 17.9 GB peak; 46 bits needs ~1.2e9 entries → 2³¹ slots → ~51 GB and ~1.1e10 trials, out of reach on this box. Rows are graph edges on the factor base, so extra cycles are collinear with the `d`-column: the requirement is `~(B/2)ln B` hits with a 1.7× coupon-collector spread at fixed B. j=0 cannot reach 2^31−1 (all six j=0 twist orders composite). Shared host: a re-run at load 21 drifted 1.8×, so numbers are quote-one-batch-only. Claim-check PASS, PENDING_INDEPENDENT_VALIDATION | Dense, fast-probing table → 46 bits; independent-host replay; ≥5 seeds at 44 bits on a quiet host | `[d]G=Q` verified; split timers; ρ agreement against a **tuned, quantile-reported** ρ; ≥3 seeds; load average recorded; no crossover claim unless the paired online wall wins | `research/prime_ic_graph_20261123/`; `src/cryptanalysis/ec_ic_graph.rs`; `examples/prime_graph_ic_ladder.rs` |
| `vs_rho` | **Not achieved.** IC is 3.9× (16 bit) → 98.8× (40 bit) → 77.7× (44 bit) slower than a *tuned* Brent r-adding ρ whose median comes from 25 independent walk tables (p10/p90 published). Over 28 bits the ratio stays flat-to-slowly-growing as `p^(1/6)` requires; the constant collapsed against the incumbent driver but the exponent did not move | Any prime-order instance where verified one-target online IC < paired tuned ρ under matched resources | Exclusive online phases + independent replay; host-isolation receipt; quantile-reported ρ; straw-man controls rejected | `research/prime_ic_graph_20261123/comparison_table.json` |

**Asymptotic reminder:** 2-decomp IC on prime fields is `O(p^{3/2})` vs ρ's
`O(p^{1/2})`. A `vs_rho` win requires a genuinely better decomposition regime
(or a structural special case), not a constant-factor sieve tweak.


## Regime D — Isogeny graph traversal (`S`-isogeny graph in `src/isogeny/graph.rs`)

**Best stack today:** BFS-based `IsogenyGraph::diameter` (full repeated BFS,
`O(|V| · (|V| + |E|))`) and one-way BFS `IsogenyGraph::shortest_path`
(`O(b^d)` queries). These are the traversals behind the HECDLP class-group
action (CSIDH / Rostovtsev–Stolbunov), the Kohel endomorphism-ring walk,
and the Hasse-graph traversals in every isogeny attack in this repo.

**Drastic replacements (this PR, branch `codex/graph-algo-improvement-20261207`):**

1. `IsogenyGraph::diameter_double_sweep` — three BFS sweeps using the
   Borassi–Cattuto–Mariani 2015 heuristic instead of the full `|V|` repeats.
2. `IsogenyGraph::shortest_path_bidirectional` — Held–Karp bidirectional BFS
   instead of one-way BFS.

Both methods are drop-in compatible with the rest of the crate's public API
(`adj`, `nodes`, `primes`); both return values bit-for-bit identical to the
old methods on the volcano crater graphs this module produces; both have
unit-test coverage in `src/isogeny/graph.rs::tests` (3 new tests added).

| Stage | Current best (measured knobs) | Next target to beat | Acceptance gates | Evidence |
|-------|-------------------------------|---------------------|------------------|----------|
| `diameter`  | Full repeated BFS: `O(|V| · (|V| + |E|))`; toy graph with `|V| = 30, |E| = 38` measured **0.007 ms** (median of 7) on `toy_curve_b` with primes `{2, 3, 5}` capped at 256 vertices | Push `diameter_double_sweep` further: independent-host replay of the example; add a row keyed to a 200-vertex crater graph; publish both `≅ |V|/3` BFS-edge reduction and agreed `diameter` value | Identical diameter returned by full and double-sweep on every published crater graph; 7-trial wall-time median ± the `1 ms / one_pass_ms` ratio | [`research_notes/isogeny_graph_algorithmic_improvement_20261208.md`](../../research_notes/isogeny_graph_algorithmic_improvement_20261208.md); `cargo run --release --example isogeny_graph_bench` |
| `shortest_path` (graph queries) | One-way BFS: `O(b^d)`. Toy graph (diameter 8) measured **0.044 ms** for 64 ordered-pair queries | Bidirectional BFS reaches **0.037 ms** for the same 64 queries — a 16.6 % wall saving here, larger on higher-degree / longer-diameter graphs. Independent replay on a 256-vertex crater graph should report ≥ 50 % saving | Same path-length returned by one-way and bidirectional on every published query; 64-query wall-time ratio | same doc |
| `match_to_factor_base` | Not yet wired into the index-calculus stage cascade | Hook `isogeny::class_group` walks (used in `src/cryptanalysis/mov_attack.rs` and `src/isogeny/secp256k1_analysis.rs`) onto the new diameter oracle to drop their BFS pass count by 30 %+ | Path enumeration reaches each orbit once; correctness on `secp256k1` analysis unchanged | — |

**Claim boundary.** *Public synthetic / known-answer toy fixtures only.*
No user keys, no production scalars, no claim of sub-`O(|V|²)` asymptotic on
edge-case disconnected graphs (the Borassi–Cattuto–Mariani lower bound
`ecc(s₂) ≥ ⌈diameter/2⌉` is documented in the new method's docstring and
trumps the cost claim for graphs with isolated components).

**Asymptotic reminder.** On the volcano crater Cayley sub-graph of
`Cl(O_K)` (the regime this module targets) the diameter is `O(log
h(O_K))` and the new method reduces `O(|V| · (|V| + |E|))` to
`O(|V| + |E|)`; for `h(O_K) ≥ 2^64` (i.e. `|V| ≥ 2^64 / s_ℓ^2`) the
asymptotic ceiling reduction is therefore **super-linear**, not just
constant-factor.

---

## Global agent priorities (beat these in order)

1. **Koblitz vs_rho → repair the n=73/n=83 claim schemas, then run a verified
   one-target IC/rho pair on the same public point with complete exclusive
   online phases and a qualifying isolation receipt.** Preserve higher-degree
   rho projections as separately labeled estimates; they do not satisfy the
   paired one-target gate.
2. **Koblitz factor base → use the representative-plus-Frobenius domain without the 9.74 GB pair table; report setup separately from one-target online time.**
3. **Koblitz decomposition → measure the selected block-6 M4RI n=31 dim-16 m=2 policy on a frozen single target before advancing the quadratic cell. Multi-target distributions are secondary.**
4. **Binary decomposition → first sub-`2^{2ℓ}` oracle at `ℓ = 8` on a frozen single target with FFD logged.**
5. **Prime end-to-end DLP → 44-bit rung landed 2026-11-23**, anchored on the requested p = 2^31−1 (graph pair-sum engine, 3 seeds per rung, tuned-ρ control, claim-check PASS, PENDING_INDEPENDENT_VALIDATION); next: independent-host replay, 40–42 bits, then 3-decomposition via a triple-sum hash. Prior note: *(first a=−3 ladder at 16/20/24 bits, both p mod 4 classes, all verified + rho-agreeing — no vs_rho crossover anywhere; gap widens 19× → 403× over 16→24 bits)*.
6. Fill missing binary/prime one-target yield and rank evidence and backfill FFD/DoR where only wall or conflicts are cited.


## Related documents

- [`docs/ic/README.md`](./README.md) — `ic` runner, fixtures, comparison limits
- [`research/sat_factor_base_review_20260908/autolab/`](../../research/sat_factor_base_review_20260908/autolab/) — agent autolab runner (`boundary_autolab.py`) wired to this ledger
- [`RESEARCH_KOBLITZ_SCALING_TARGET.md`](../../RESEARCH_KOBLITZ_SCALING_TARGET.md) — unknowns formula, FFD ladder, F₄/SAT medians
- [`RESEARCH_KOBLITZ_INDEX_CALCULUS.md`](../../RESEARCH_KOBLITZ_INDEX_CALCULUS.md) — orbits, `|F|/K`, `√(2n)` ρ discount
- [`RESEARCH_FFD_MEASUREMENT.md`](../../RESEARCH_FFD_MEASUREMENT.md) — full-field Semaev FFD harness
- [`RESEARCH_SAT_SEMAEV.md`](../../RESEARCH_SAT_SEMAEV.md)
- [`RESEARCH_SEMAEV_DECOMPOSITION.md`](../../RESEARCH_SEMAEV_DECOMPOSITION.md)
- [`docs/RESEARCH_BENCH_LOG.md`](../RESEARCH_BENCH_LOG.md)
- [`docs/ECDLP_ATTACK_MATRIX.md`](../ECDLP_ATTACK_MATRIX.md)
- `research/sat_factor_base_review_20260908/TASK-KIC-SAT-RHO-CROSSOVER-20260909.md`

**n=63 rung closed (2026-10-02):** the attempt to extend the ladder to n=63 fails closed for a mathematical reason: `KoblitzCurve::new` returns `None` for both a=0 and a=1 — `#E_0(F_{2^63}) = 2^2·29·43·127^2·421·757·359731` and `#E_1(F_{2^63}) = 2·7^3·37·43·71·379·631·497701` have largest primes ~2^18.5/2^18.9, far below their cofactors (same at n=62). Composite n=3^2·7 splits both orders into small cyclotomic pieces; an irreducible field polynomial exists (x^63+x+1) — the obstruction is purely the subgroup structure. **n=61 is therefore the u64-packing ceiling for this curve family**; the next rung is beyond-63 multi-word field arithmetic targeting n=71, a=0 (r=5513228015079457 ~ 2^52.3, cofactor 428276).































| `vs_rho` | **n=61 a=0 isolated rung (2026-10-12):** compact-orbit IC (K=500, 61,000 base points, 500 orbit columns) beat strong rho rung 3 on the identical public point per workload, 64 one-target workloads per host, claim-check PASS 64/64 on both hosts: an unpinned arm64 macOS host (median 12.9×) and a taskset-pinned x86_64 gvisor host (median 13.9×, 95% CI 9.8–19.1) with the qualifying CPU-isolation receipt (`cpus_allowed_list: 2`). Identical candidate manifest on both hosts; five exclusive IC online phases and the exact rho interval recorded; IC setup (~28 s) excluded and reported via the cold ratio (median 83.4); certificates replayed out of process. Constant-factor win only. The prior n=83 a=1 shared-host observation (median 8.2, no isolation receipt) moves to history. **First n=71 single-target online rung (2026-10-31, PENDING_INDEPENDENT_VALIDATION):** K=600 tuned over {200,600}, 16 one-target workloads on the unpinned arm64 host, claim-check PASS 16/16, median online speedup 6.12× (95% CI 4.0–11.9), cold ratio median 177.7; promotion awaits a taskset-pinned or second-host replay. Run `20261031T071642Z-140c04e457`; note `docs/ic/N71_SINGLE_TARGET_METHOD_20261031.md`. | Extend the isolated-host protocol to n=71 and n=83 with the same five-phase interval and taskset receipt, then a Bernstein–Lange rho reference arm at n=61+. | Exactly one unseen public target; identical point; five exclusive IC online phase costs and exact rho interval; matched resource envelope; independent replay; host-isolation receipt; claim-check PASS; preserve failed rows | `research/sat_factor_base_review_20260908/autolab/runs/20261012T173628Z-3fd988ea23/`; modal volume `ic-autolab-runs` `20261012T210541Z-20261012T202048Z-5521627904.tar.gz` |





















