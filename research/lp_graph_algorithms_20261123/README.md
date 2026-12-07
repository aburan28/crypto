# Large-prime graph algorithms: integration of the #4917 catalog queue

## M31 retained-stream continuation, 2026-11-24 UTC

The current draft continuation is [PR #5076](https://github.com/isogeny-labs/crypto/pull/5076). Native Rust replay on p=2147483647 checked the existing 645-row B677 capture and admitted 613 rows. At prefixes 256/512/613, forest, pivot and MST each retained useful and augmented ranks 131/355/452 with zero source replay failures. The [frozen receipt](evidence/native-m31-capture-20261124/README.md) and [visual report](reports/run-20261124T0200Z/REPORT.md) bind the exact source and raw outputs. Unsigned registration PCC-20261124-fcc0a3; [pcc:unverified].

This is a generic exhaustive-pair baseline with one fixed public target. The result compares graph projection payload; collection, target recovery, timing and full cold-cost comparisons remain separate. Historical entries below are preserved. No PR merge or paid compute was performed.

Date 2026-11-23. Code: `src/cryptanalysis/large_prime_graph.rs`,
`src/cryptanalysis/large_prime_graph/eval.rs`, `examples/lp_graph_eval.rs`,
`tests/large_prime_graph.rs`; follow-up (2026-11-23): `large_prime_graph/block_wiedemann.rs`,
`examples/block_wiedemann_eval.rs`, `examples/lp_graph_collect.rs`,
`tests/block_wiedemann.rs`. Catalog: PR #4917 ("Graph algorithms and
asymptotic costs for ECDLP index calculus"), section 8.

**Standing: implementation with exact cross-checks on synthetic streams and
on real `ecbench_large_prime` relation streams.
No ECDLP speed claim, no benchmark row, no leaderboard change.** Wall times
below are single local runs (4-core cloud VM, release build) for
orientation only.

## What was integrated

| Catalog §8 item | Status | Where |
| --- | --- | --- |
| 1. Gain-aware DSU and singleton peeling | **new** exact DSU (`GainDsu`, `gain_dsu_rank`); peeling reused from `filter_large_primes` | `large_prime_graph.rs` |
| 2. MST merges vs lightest-row pivot | **reused** both filters, now paired on identical streams with full replay | `eval.rs` |
| 3. BFS vs low-stretch trees | **new** `bfs_forest`, `low_stretch_forest` (AKPW-style heuristic), `fundamental_cycle_length` | `large_prime_graph.rs` |
| 4. Matching, DM and width | **new** `hopcroft_karp`, `dulmage_mendelsohn` (coarse + SCC fine blocks), `minimum_degree` (fill, width = treewidth upper bound), `core_numbers` | `large_prime_graph.rs` |
| 5. Hypergraph partitioning for SpMV | **new** `fm_partition` (recursive FM bisection, column-net model), `connectivity_minus_one` | `large_prime_graph.rs` |
| 6. Krylov block and generator tuning | **new** block Wiedemann: block Krylov sequence, σ-basis matrix generator, verified kernel vectors, bordered `A x = b` with preconditioned retry; block-size schedule measured below | `large_prime_graph/block_wiedemann.rs` |

Not integrated, by design: the k=3 gain-forest harvester and coset-filtered
MITM (PR #4905 owns them); catalog families with no role in the LP pipeline
or no practical implementation (directed SSSP 2026, almost-linear max-flow,
2-SAT, #SAT, nested dissection's numerical setting, Casacuberta–Kyng sparse
inversion, minimum cycle basis).

## Correctness evidence

`cargo test --release --test large_prime_graph`: 13/13 pass (also in debug,
which runs the `debug_assert` FM cut check). The tests include:

- gain-DSU rank = dense Gaussian rank on 600 random LP blocks over
  `ℓ ∈ {3, 7, 1000003, 2^61−1}` (rows of arity ≤ 2, repeated keys and zero
  coefficients included); explicit balanced/unbalanced cycles of length 2–8;
  the catalog's triangle (rank 3) and bridge (left nullity 1, needing the bridge);
- core numbers = brute-force k-core peeling on 200 random multigraphs;
- Hopcroft–Karp size = Kuhn's algorithm on 300 random supports; structural
  rank ≥ field rank; DM block identities (`|R_over|−|C_over|` = unmatched rows,
  etc.) and no edge leaving the over-determined block;
- both forests are spanning with `e − v + c` fundamental cycles;
- minimum degree: path (fill 0, width 1), cycle (fill n−3, width 2), K5;
- FM never worse than its contiguous start at k = 2 and keeps balance;
- the evaluator replays **every** relation from both filters against the input.

**Build status.** When #4929 landed, `main` did not compile (unclosed
delimiters in `ecbench/spec.rs` and `ic_framework/mod.rs:561`), so its tests
were run in a standalone crate. After the repair (#5009, `main` at
`7d61e3b45`) the real crate's library compiles and, in the real crate,
`tests/large_prime_graph.rs` passes 13/13 and `tests/block_wiedemann.rs` 5/5
(`cargo test --release`). That run stubbed `src/bin/hecx.rs` locally,
because that binary still has unclosed delimiters on `main` (lines 160, 327,
597, 766) and cargo builds every binary for integration tests; the stub was
not committed. The #4929 tests and examples imported `crypto::`, but this
crate's library is `crypto_lib`; the follow-up fixes the imports.

## Measurements (frozen synthetic streams)

Streams: `examples/lp_graph_eval --seed 7 --rows R --lp-columns 2R/3
--fb-columns R/2 --arity 1,6,12,{0|3}` (LP arity weights 0:1:2:3), large
primes log-uniform on `[C/32, C]`, coefficients uniform nonzero mod
`2^61−1`; two `--unit` arms with all LP coefficients 1. Full records in
`results/`, table in `summary.csv`, figure `figure.svg`, PDF `report.pdf`
(`python3 make_report.py`).

| R | arity | DSU rank / left nullity | pivot out | MST out | MST/pivot Z | MST/pivot wall | L BFS / low-stretch | FM/contiguous Σ(λ−1), k=2/4/8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2000 | ≤2 | 942 / 1058 | 1058 | 1058 | 0.983 | 22.6× | 2918 / 3085 | 0.81 / 0.79 / 0.76 |
| 2000 | ≤3 | 875 / 869 (2-entry rows) | 1031 | 1031 | 0.975 | 27.7× | 2450 / 2747 | 0.83 / 0.80 / 0.77 |
| 4000 | ≤2 | 1882 / 2118 | 2118 | 2118 | 0.975 | 45.3× | 6983 / 7941 | 0.81 / 0.77 / 0.74 |
| 4000 | ≤3 | 1762 / 1674 (2-entry rows) | 2036 | 2036 | 0.979 | 52.6× | 5083 / 5843 | 0.82 / 0.80 / 0.77 |
| 8000 | ≤2 | 3819 / 4181 | 4181 | refused | — | — | 13920 / 15824 | 0.80 / 0.77 / 0.75 |
| 8000 | ≤3 | 3578 / 3329 (2-entry rows) | 4038 | refused | — | — | 11262 / 11708 | 0.82 / 0.80 / 0.78 |
| 32000 | ≤2 | 15221 / 16779 | 16779 | refused | — | — | 65538 / 68737 | 0.81 / 0.78 / 0.75 |
| 32000 | ≤3 | 14334 / 13256 (2-entry rows) | 16125 | refused | — | — | 49497 / 52947 | 0.82 / 0.80 / 0.78 |

Observations (each limited to these synthetic streams):

1. **Exact DSU agrees with the existing filter.** On every stream whose rows
   all have ≤ 2 large primes, the DSU left nullity equals the number of
   complete relations the pivot filter emits (1058, 2118, 4181, 16779), and
   the dense rank where computed. Gain-DSU time: 0.35 ms (R=2000) to 7.1 ms
   (R=32000), against 2.5–86 ms for the pivot filter. As the catalog says,
   metadata timing alone does not pass: the DSU produces rank, not relations.
2. **The conservative `StructuralRankBound` was already tight here** (lower
   bound = exact rank wherever its 4096-row contract applied), including the
   `--unit` arms with 229/419 balanced cycles: every component also held an
   unbalanced cycle or a singleton. The exact DSU differs from it only on
   components whose cycles are all balanced and unanchored (unit tests).
3. **MST merging**: same relation count, 1.7–2.5 % fewer residual nonzeros
   and 1–2 % fewer source terms than the pivot filter, at 23–53× the wall
   time; refused atomically above its default `max_rows = 4096`.
4. **Low-stretch heuristic loses on LP graphs**: L is 2–15 % *larger* than
   BFS on every stream (it wins on a 24×24 grid, 8778 vs 13754, in the unit
   test). BFS remains the right default for witness expansion here.
5. **FM partitioning** lowers the column-net communication model Σ(λ−1) of the
   residual matrix by 17–26 % against contiguous row blocks at k = 2, 4, 8.
   This is a model value; no distributed product was timed.
6. **Treewidth route not applicable**: minimum-degree width on the residual
   column graph is 0.77–0.80·N wherever elimination finished (e.g. 3095 for N = 3998), far from the
   `t = o(√N / log N)` regime in which the catalog's `O(N t² log² N)` route
   would beat `O(NZ + N²)`; at R = 32000 elimination hit the 5 M fill cap.

## Real relation streams (`ecbench_large_prime`)

`examples/lp_graph_collect` runs the binary-curve collector
(`ecbench_large_prime::solve_with_options`, two large primes, 4 summands,
target `[7]G`) with the new opt-in `SolveOptions::capture_relations`, which
copies the exact `PartialRelation` batch handed to `filter_large_primes`, and
evaluates it. Generic curves are `ic_boundary::random_binary_instance(n,
20261123, 16)`; Koblitz curves are `koblitz_instance_best(n)`, run with the
plain (`filter`) and the signed-Frobenius-orbit (`orbit`) large-prime graph.
Every run recovered the logarithm 7. Records: `results_real/`.

| stream | R | C | rank / left nullity | balanced / unbalanced cycles | pivot out | MST | L BFS / low-stretch | residual N | min-degree width |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| generic n=16 | 20000 | 57 | 57 / 19943 | 9153 / 3951 | 19933 | refused | 47615 / 47615 | 13 | 11 |
| generic n=20 | 60000 | 228 | 228 / 59772 | 26816 / 26813 | 59771 | refused | 193194 / 241716 | 14 | 13 |
| generic n=24 | 120000 | 965 | 965 / 119035 | 55828 / 55228 | 119035 | refused | 494523 / 494523 | 33 | 32 |
| Koblitz n=17 plain | 29726 | 57 | 57 / 29669 | 6873 / 20294 | 29669 | refused | 80587 / 80587 | 6 | 5 |
| Koblitz n=17 orbit | 29757 | 54 | 54 / 29703 | 4891 / 22285 | 29703 | refused | 80559 / 80559 | 6 | 5 |
| Koblitz n=19 plain | 60000 | 231 | 231 / 59769 | 25719 / 25741 | 59769 | refused | 180413 / 214813 | 18 | 17 |
| Koblitz n=19 orbit | 60000 | 228 | 228 / 59772 | 20331 / 31122 | 59772 | refused | 189415 / 223297 | 18 | 17 |
| Koblitz n=23 plain | 120000 | 982 | 982 / 119018 | 56262 / 56359 | 119018 | refused | 499207 / 499207 | 27 | 26 |
| Koblitz n=23 orbit | 120000 | 966 | 966 / 119034 | 12886 / 99745 | 119034 | refused | 493361 / 493361 | 27 | 26 |

Observations (these instances; trial caps far above what the solve needed):

1. **Exact DSU = existing filter on real data.** Every stream has LP arity
   ≤ 2, and on every one the DSU left nullity equals the pivot filter's
   complete-relation count, except generic n=16 and n=20, where the filter
   output is 10 and 1 lower: exactly the duplicate relations it removes
   before elimination (`report.duplicate_relations`; no fill rejections). Dense rank agreed where computed
   (n=16, 17). DSU time 1.2–6.5 ms against 33–259 ms for the filter.
2. **Real LP blocks are tiny and dense:** C = 54–982 columns for 20k–120k
   rows, so the LP graph is far past its cycle threshold. With `±1`
   coefficients about half of all cycles are balanced; the signed-Frobenius
   orbit graph makes balanced cycles rarer (12886 vs 56262 at n=23), the
   cyclic-gain effect measured in workspace note `graph-theory-ic-20261121`.
3. **MST filter refuses every real stream** (column degree above its 64
   limit, and above 4096 rows). **Low-stretch trees tie or lose** against BFS
   (up to 25 % worse at n=20). **Residual matrices are N = 6–33 columns and
   dense** (min-degree width N−1, FM equal to contiguous): partitioning and the
   treewidth route have nothing to act on at these sizes.

## Block Wiedemann schedule (`block_wiedemann/`)

`examples/block_wiedemann_eval --dim N --weight 6 --dead 4 --seed 1`, modulus
`2^61−1`, `m = n = b`; every run found a verified kernel vector with the first
seed.

| N | b | products (sequence) | sequential rounds 2N/b | projection mults | generator mults | generator degree | wall |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2000 | 1 | 6000 (4008) | 4008 | 8.0 M | 16.0 M | 1991 | 0.77 s |
| 2000 | 4 | 4531 (4032) | 1008 | 32.3 M | 64.5 M | 498 | 1.22 s |
| 2000 | 16 | 4253 (4128) | 258 | 132.1 M | 266.0 M | 124 | 3.76 s |
| 8000 | 1 | 23979 (16008) | 16008 | 128.1 M | 255.2 M | 7970 | 11.2 s |
| 8000 | 4 | 18026 (16032) | 4008 | 513.0 M | 1023.2 M | 1993 | 20.1 s |
| 8000 | 16 | 16627 (16128) | 1008 | 2064.4 M | 4125.0 M | 498 | 62.1 s |

As the catalog states, the block size changes scheduling, not total product
work: sequence products stay ≈ 2N for every `b`, while the number of
sequential rounds falls as `2N/b`. Projection (`O(N² b)`) and this quadratic
σ-basis grow linearly in `b`, so on one thread wall time *rises* with `b`;
the gain needs the `b` products of a round to run in parallel (or a fast
`Õ(N b^{ω−1})` generator, not implemented). Horner reconstruction and
kernel search add `≈ N/b` products, the difference between the two product
columns.

## Real relation streams (Joux–Vitse two-large-prime collector)

Added 2026-11-25. Source: `examples/jv_sieve_deferred_pair_compare` at
`1dbc66c01`, fixture `--generate --p P --seed 1`, worker `--method two-lp
--seed 1 --max-descent-residuals 262144` on the public fixture only. The
relation batch is the collector's own `work.final_projection.inputs` (source
relations plus at most 32 target descents), unchanged; the modulus is
`work.l`. Run summary: `results_real/jv_two_lp_runs.json`; evaluator records:
`results_real/jv_two_lp_p*.json`.

| p | relations (full / 1LP / 2LP) | recovered | R | C | rank / left nullity (≤2-entry rows) | balanced / unbalanced | pivot out | MST out, Z vs pivot | L BFS / low-stretch |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 401 | 37 (4 / 12 / 21) | no (descent cap) | 69 | 40 | 35 / 30 | 0 / 2 | 30 | 30, −0.8 % | 7 / 7 |
| 809 | 320 (41 / 123 / 156) | no (descent cap) | 352 | 99 | 99 / 251 | 37 / 37 | 253 | 253, −4.6 % | 525 / 475 |
| 1201 | 1852 (208 / 685 / 959) | yes, matches fixture | 1854 | 156 | 156 / 1698 | 418 / 386 | 1698 | refused (degree 69) | 4101 / 4366 |
| 1511 | 3046 (398 / 1089 / 1559) | yes, matches fixture | 3048 | 191 | 191 / 2857 | 700 / 669 | 2857 | refused (degree 65) | 6921 / 7231 |

p = 101 produced no source relations and p = 211 only 5; neither was
evaluated. Observations (single runs):

1. **Exact DSU = pivot filter again.** At p = 1201 and 1511 every row has at
   most two large primes, and the DSU left nullity equals the pivot filter's
   output exactly (1698, 2857); dense rank agrees. At p = 401 and 809 a few
   descent rows carry 3–4 large primes, outside the DSU domain, so the
   filter's output is the comparison only on the ≤2-entry part.
2. **About half the cycles are balanced**, as in the plain (±1) binary streams.
3. **MST** helps a little where it runs (−0.8 %, −4.6 % residual nonzeros) and
   refuses the two streams that solved (column degree above 64).
4. **Low-stretch trees** win at p = 809 (−9.5 % cycle length) but lose at
   1201 and 1511 (+6.5 %, +4.5 %): no consistent gain over BFS on real data.
5. Residual matrices are small (N = 132–573). At the two solved sizes the
   min-degree width is N − 17 and N − 16 (dense), and FM partitioning saves
   0–5.3 % of the column-net volume against contiguous rows (k = 2, 4, 8).

## Prime-field and Gaudry-cubic relation streams

Added 2026-11-25. Both collectors gained an opt-in capture flag (default off;
no counted work, no serialized output changes):
`OrbitIcOptions::capture_relations` → `LogsReport::captured_relations` in
`prime_orbit_index_calculus` (the rows handed to `solve_two_term_system`), and
`GaudryOptions::capture_relations` → `GaudryReport::captured_relations` in
`gaudry_cubic` (every relation offered to the large-prime eliminator, before
reduction). `examples/lp_graph_collect_fields` runs either and evaluates the
stream; records `results_real/fields_*.json` hold the collector's own report
next to the evaluator's.

**Prime-field automorphism-orbit IC** (single large prime; rows are the
one- and two-term relations `x_o − e(γ)·x_{o₁}` with automorphism gains;
`--seed 1`). The collector solves this gain graph itself, so its rank is an
independent check of the gain-aware DSU:

| curve | bits | orbits | rows | collector rank / DSU rank | pinned comps (collector / DSU) | solved columns | balanced share | duplicate rows | L BFS / low-stretch |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| generic (w=2) | 36 | 300 | 450 | 267 / 267 | 1 / 1 | 258 | 77.7 % | 26.4 % | 1278 / 1287 |
| generic (w=2) | 40 | 2000 | 3000 | 1729 / 1729 | 1 / 1 | 1676 | 75.9 % | 27.1 % | 10747 / 12456 |
| j = 0 (w=6) | 36 | 300 | 450 | 273 / 273 | 1 / 1 | 269 | 30.5 % | 9.8 % | 1484 / 1601 |
| j = 0 (w=6) | 44 | 2000 | 3001 | 1839 / 1839 | 1 / 1 | 1819 | 30.5 % | 9.4 % | 12922 / 16197 |
| j = 1728 (w=4) | 36 | 300 | 450 | 272 / 272 | 1 / 1 | 268 | 37.9 % | 12.4 % | 1630 / 1918 |
| j = 1728 (w=4) | 44 | 2000 | 3000 | 1789 / 1789 | 2 / 2 | 1756 | 40.9 % | 13.4 % | 13409 / 17487 |

(Also run at 28 bits with the one-target base of 8 orbits: agreement again.)
Generic at 44 bits / 2000 orbits did not run: the collector's own large-prime
table asked for 6.6 GB (`collect_large_prime_probe`), so 40 bits is used.

1. **Two independent exact solvers agree** on every stream: collector rank =
   DSU rank and collector "determined" components = DSU flagged components
   [pcc:unverified]; the collector's solved columns all certified.
2. **Balance follows the automorphism group**: about three quarters of all
   cycles are balanced with gains `±1` (generic), about 31 % on `j = 0`
   (`μ₆`) and about 40 % on `j = 1728` (`μ₄`); every stream above came from
   one collection round.
3. **Duplicate rows**: 26–27 % of the generic collector's rows (9–13 % on
   `j = 0`, `j = 1728`) are exact repeats. The pivot filter removes them
   (`pivot out = left nullity − duplicates` holds exactly on every stream);
   each repeat still cost a probe.
4. **Low-stretch trees lose** to BFS on every prime-field stream, by up to
   30 % (`j = 1728`, 44 bits).

**Gaudry IC on `E(F_{p³})`** (`run_gaudry_opts`, double large primes, small
base `⌈|F|^{2/3}⌉`, `--seed 1`; p must be `≡ 1 (mod 3)`). Every run recovered
the target's logarithm (`solved = true`):

| p | residuals | relations captured | rows ≤2 LP entries | DSU nullity (≤2-entry rows) | pivot out | MST |
| --- | --- | --- | --- | --- | --- | --- |
| 211 | 1125 | 96 | 28 | 6 | 25 | 25, Z −28 % |
| 409 | 2488 | 159 | 31 | 3 | 31 | 31, Z −18 % |
| 1009 | 7543 | 437 | 54 | 4 | 64 | refused |
| 1999 | 23327 | 1010 | 92 | 6 | 242 | refused |

In this legacy path the eliminator treats every column `≥ small` as large,
the target column `small` included, and the capture mirrors that split. Most
rows therefore carry three "large" entries and fall outside the DSU's
two-entry domain; the LP structure here is thin and dominated by the target
column. MST helps where it runs and refuses from p = 1009 on (degree > 64).

## Parallel block Wiedemann

`kernel_vector_parallel` runs the `n` products of each Krylov round, the
`m·n` projections and the σ-basis column eliminations on the rayon pool.
Each parallel step reads only data fixed before it (the pivot column is
copied), so kernel vectors and every count equal the serial path;
`tests/block_wiedemann.rs::parallel_path_is_identical_to_serial` checks this
over 3 primes, 4 block shapes and 1, 2, 4 threads, and the schedule below
re-checked counts in every cell. `examples/block_wiedemann_eval --threads T`
(4-core cloud VM, single runs, orientation only; `block_wiedemann/bw_par_*`):

| N | b | serial | 2 threads | 4 threads |
| --- | --- | --- | --- | --- |
| 2000 | 1 | 0.57 s | 0.59 s | 0.61 s |
| 2000 | 4 | 0.99 s | 0.67 s (1.48×) | 0.68 s (1.45×) |
| 2000 | 16 | 3.15 s | 1.80 s (1.75×) | 1.29 s (2.45×) |
| 8000 | 1 | 9.17 s | 9.61 s | 9.57 s |
| 8000 | 2 | 11.03 s | 7.31 s (1.51×) | 8.61 s (1.28×) |
| 8000 | 4 | 16.42 s | 10.39 s (1.58×) | 7.60 s (2.16×) |
| 8000 | 16 | 49.97 s | 27.47 s (1.82×) | 17.48 s (2.86×) |

The parallel gain grows with `b` (more independent products and columns per
step), up to 2.86× on 4 threads. The fastest configuration at N = 8000 is now
blocked (b = 2 on 2 threads, 7.31 s, or b = 4 on 4 threads, 7.60 s) and beats
the scalar serial run (9.17 s) by about 1.2×; the quadratic σ-basis still
bounds larger `b`, so a fast `Õ(N b^{ω−1})` generator remains the next lever.

## Sub-quadratic matrix generator (PM-basis)

Added 2026-12-05 (crypto #6886). The matrix generator (σ-basis) was an
iterative order basis, `O(s·m·L²)` in the sequence length `L` — the phase that
capped the parallel gain above. `BwParams::generator` now selects a
divide-and-conquer order basis (`PM-basis`, Giorgi–Jeannerod–Villard) over
Karatsuba polynomial-matrix products, sub-quadratic in `L`:
`Generator::{Iterative (default), PmBasis, Auto}`; `Auto` uses PM-basis at
`L ≥ PM_BASIS_MIN_ORDER = 1024`.

**Same σ-basis.** PM-basis and the iterative path compute the same order basis
(same degree profile). Checked on 180 random inputs against the defining
property `G·P ≡ 0 (mod x^L)` with matching degree profiles, and in-crate
(`tests/block_wiedemann.rs`) by equal generator σ-degree and verified kernel
recovery under both, and `solve` recovering the same `x` under all three
`Generator` values.

**Generator-stage scaling (prototype, 61-bit prime, m=n=4; single runs)
[pcc:unverified]:** M-basis grows ×4.1 per order doubling (quadratic);
PM-basis ×3.0–3.4 (sub-quadratic), so the gap widens with `L`:

| order L | M-basis | PM-basis | speedup |
| --- | --- | --- | --- |
| 1024 | 0.60 s | 0.68 s | 0.89× |
| 2048 | 2.54 s | 2.31 s | 1.10× |
| 4096 | 10.1 s | 6.90 s | 1.46× |
| 8192 | 41.7 s | 23.3 s | 1.79× |

**Whole-solve wall, in-crate (`block_wiedemann_eval --generator`, 4-core VM,
single runs; `block_wiedemann/bw_{iterative,pm}_*`) [pcc:unverified]:** the
generator is one phase of the solve, so the net gain is smaller but real and
grows with `L = ⌈N/m⌉+⌈N/n⌉`:

| N | b | L | iterative | PM-basis | speedup |
| --- | --- | --- | --- | --- | --- |
| 4000 | 1 | 8008 | 2.71 s | 2.35 s | 1.15× |
| 4000 | 4 | 2008 | 4.29 s | 4.25 s | 1.01× |
| 8000 | 1 | 16008 | 10.19 s | 8.53 s | 1.19× |
| 8000 | 2 | 8008 | 12.65 s | 9.68 s | 1.31× |
| 8000 | 4 | 4008 | 17.96 s | 15.25 s | 1.18× |

Every cell recovered a verified kernel vector and matched the iterative σ-degree.
Karatsuba (not FFT) keeps the constant modest and is modulus-agnostic over any
odd prime `F_ℓ`; an FFT generator would lower it further but needs a suitable
root of unity. A native benchmark under the repository protocol remains future
work before any speed claim.

## FFT matrix generator (multi-modular NTT, transform hoisting)

Added 2026-12-07. The PM-basis generator above multiplies polynomial matrices
with Karatsuba. This replaces that inner product with a number-theoretic
transform for large orders, which lowers the constant without changing the
σ-basis.

**Why multi-modular.** The moduli this solver runs at are the group orders
`F_ℓ` themselves (e.g. `2⁶¹ − 1`), which have no large power-of-two root of
unity, so a direct NTT mod `ℓ` is not available. Each coefficient product is
instead computed exactly over three NTT-friendly 62-bit primes and recombined
by Garner, then reduced mod `ℓ`. The three primes
(`65535·2⁴⁶+1`, `16777167·2³⁸+1`, `33554429·2³⁷+1`, each 62-bit and prime,
each listed with a primitive root) carry transforms up to length `2³⁷`, and
their 186-bit product exceeds the largest coefficient `L·(ℓ−1)²` of a product
of two degree-`L` polynomials over `F_ℓ` for every `ℓ < 2⁶²` and `L < 2³⁷`
(`< 2¹⁶¹ < 2¹⁸⁶`), so the reconstruction is exact rather than approximate.

**Transform hoisting is what makes it pay.** A first attempt transformed inside
each scalar polynomial multiply and was *slower* than Karatsuba
(0.86×/1.14×/1.68× at orders 2048/4096/8192): an `s×s` by `s×s` product does
`O(s³)` scalar multiplies, so a transform pair per multiply dominates. The
committed version transforms each matrix *entry* once per prime, does the
`s×s` products pointwise in the transformed domain, and inverse-transforms only
the `s²` outputs — `O(s²)` transforms instead of `O(s³)` pairs. Dispatch is in
`PolyMat::mulmat`: the NTT path is taken when both operands have max entry
degree `≥ 32` and the summed degree is `≥ NTT_CUTOFF = 1024`; below that
Karatsuba wins and is kept.

**Exactness.** The NTT product is checked against entrywise Karatsuba
(`reference_mul`) over moduli `65537`, `1000003` and `2⁶¹ − 1` and shapes
`(1,1)·(1,700)`, `(2,2)·(2,600)`, `(3,2)·(4,520)`; 32/32 length-and-modulus
combinations matched in the standalone prototype. All three in-file tests run against the production file through a new
source-exact harness, `native_block_wiedemann/run.sh`: that module depends
only on `serde` and `rayon`, so the harness symlinks it and compiles its
original unit tests and the original `tests/block_wiedemann.rs` in under a
second. (The root crate's own `cargo test --lib` cannot be built in a 14 GB
container — the single `rustc` for its lib test target is killed by the OOM
killer — and the pre-existing `native_gain_dsu` harness cannot run lib unit
tests because its `jv_bitops` shim is too thin for `large_prime_filter`'s own
test module.) 3/3 unit and 9/9 integration tests pass. In-crate
(`tests/block_wiedemann.rs::ntt_path_agrees_with_the_iterative_generator`) a
`1024×1024` sparse matrix at `m = n = 2` drives the sequence past the NTT
cutoff and the NTT generator's σ-degree equals the iterative generator's, with
both kernel vectors checked against the matrix.

**Generator-stage scaling (prototype, 61-bit prime, m=n=b=4; single runs; one
run, so the M-basis column differs slightly from the Karatsuba table above)
[pcc:unverified]:**

| order L | M-basis | PM-basis + NTT | speedup | (Karatsuba was) |
| --- | --- | --- | --- | --- |
| 512 | 0.137 s | 0.180 s | 0.76× | — |
| 1024 | 0.540 s | 0.584 s | 0.92× | — |
| 2048 | 2.170 s | 1.452 s | 1.49× | 1.10× |
| 4096 | 8.722 s | 3.501 s | 2.49× | 1.46× |
| 8192 | 35.889 s | 8.465 s | 4.24× | 1.79× |
| 16384 | 143.381 s | 19.253 s | 7.45× | — |

`PM_BASIS_MIN_ORDER` moves from 1024 to 2048 to match where the NTT path
starts paying, so `Generator::Auto` now selects PM-basis at `L ≥ 2048`.

That the NTT path is actually taken (rather than silently falling back to
Karatsuba) is visible in the last column: from order 2048 up, the same
PM-basis recursion on the same inputs changes ratio, which only the inner
product can explain. The top of a PM-basis recursion at `L = 2048` multiplies
σ-bases of degree ≈1024 each, so both `ntt_applies` conditions
(`min degree ≥ 32`, `summed degree ≥ 1024`) hold there.

These are generator-stage and component measurements on one 4-core VM, not an
ECDLP speed claim and not a leaderboard row.

### Native benchmark under the repository protocol

Record `benchmarks/records/20261207T1933Z-bw-generator-ntt.json`
(`kernel:block-wiedemann-generator`), design frozen in
`benchmarks/20261207-bw-generator-ntt/PLAN.md` before any data was taken.
Four arms on one frozen sparse matrix over `F_(2⁶¹−1)` (dim 8000, 47,959
nonzeros, row weight 6, 4 zero rows, seed 1 — the same producer as the
PM-basis table above), identical `BwParams` seeds, 5 repeats, arm order
reversed on alternate repeats. All 80 runs recovered a kernel vector verified
against the matrix and the generator σ-degrees agree across arms in every
cell. Medians, in seconds [pcc:unverified]:

| b | L | σ-deg | M-basis | PM + Karatsuba | PM + NTT | A/A floor | Karatsuba÷NTT | M-basis÷NTT |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 16008 | 7970 | 8.814 | 7.503 | 7.157 | 0.994 | 1.048 | 1.232 |
| 2 | 8008 | 3985 | 10.490 | 8.423 | 7.568 | 1.027 | 1.113 | 1.386 |
| 4 | 4008 | 1993 | 16.094 | 12.582 | 10.525 | 1.005 | 1.195 | 1.529 |
| 8 | 2008 | 996 | 26.210 | 23.528 | 20.342 | 1.001 | 1.157 | 1.288 |

The **A/A floor** is a second execution of the PM+NTT arm divided by the
first, both the same configuration: it bounds the run-to-run spread on this
shared 4-core VM at 0.6–2.7 %. The **Karatsuba÷NTT** column changes only the
inner product, so it isolates this change: 1.05–1.20×, above the floor in
every cell, smallest at `b = 1` where the σ-basis is `2×1` and the hoisting
has almost nothing to amortise over.

**Read these against the prototype table above, not instead of it.** The
generator-stage ratios there reach 4.24× at order 8192; whole-solve ratios
here are 1.05–1.20× because the generator is one phase of a solve, and the
dense projection phase (`O(N² b)`) grows with `b` while the generator's `L`
shrinks — which is why the largest inner-product effect is at `b = 4` rather
than `b = 8`.

The generator's own operation counter, for the record and **not** as a cost
comparison — Karatsuba counts coefficient multiplies and the NTT counts
butterfly layers, so the two are different units:

| b | PM + Karatsuba | PM + NTT |
| --- | --- | --- |
| 1 | 126,679,513 | 91,552,577 |
| 2 | 333,069,899 | 203,162,479 |
| 4 | 869,521,960 | 551,719,178 |
| 8 | 2,240,748,218 | 1,774,662,098 |

At `b = 8` the Karatsuba arm's counter (2.24 G) exceeds the M-basis arm's
(2.05 G) while finishing 2.7 s sooner, which is a direct demonstration that
this counter is not a cost model across different inner products.

Isolation is `unstated` in the record: a shared 4-core cloud VM. That is the
honest tier available here, and it is why this is a component measurement of
one solve phase and not a speed claim. `benchrec.py upload` needs the `aws`
CLI, which is absent in this runtime, so the record carries the raw-file
hashes and the derived S3 location but the raw bytes need an upload by someone
with credentials.


## Next

- A complete cold solve, rather than a phase, before anything here becomes a
  speed claim: these records measure one phase's effect on its own solve on a
  shared VM, and `ecbench` plus the validation gate are what a claim needs.
- The dense projection phase (`O(N² b)`) now dominates the generator at
  `b ≥ 4` on these sizes, so it is where the next constant-factor work is.
- The prime-field collector's duplicate rows (up to 27 %) and its 6.6 GB
  large-prime table at 44 bits on generic curves are worth a look by its owner.

Sources checked (KB): research-kb MCP not available in this session; fallback
was the #4917 catalog and the six source files it pins, plus the modules read
here (`large_prime_filter*.rs`, `jv_large_prime_rank_bound.rs`).
