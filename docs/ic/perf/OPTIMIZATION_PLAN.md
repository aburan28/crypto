# Index-calculus performance plan

A standing plan for making the whole index-calculus attack faster, run as
a loop: **measure → change one thing → re-measure against the frozen
baseline → keep or revert → record**. Every step lands with its before
and after numbers, and every change that moves a pinned counter freezes a
new reference beside the old one rather than overwriting it
(`docs/ic/ci/README.md`, `AGENTS.md` §3 and §7).

Started 2026-09-24 on `main` at `9250d0cc` (after #694).

## 1. Where the time goes today

| stage | what exists | measured cost | measured in CI? |
|:--|:--|:--|:--|
| Whole pipeline, m = 3, pair table | `ic workflow`, three frozen rungs | icv1-f2m53-tm56619371-dac20a85: 1.65 s end to end (collection 0.95 s, descent 0.70 s) | **yes**, `ic-e2e-benchmark.yml`, reference v5 |
| Decomposition by summation polynomial + Gröbner, m = 2 | `koblitz_groebner` matrix-F4 + splitting | ≤ 0.2 s per stage ladder rung; Macaulay **build** ≈ 60× the **reduce** | no (`groebner_stage_bench`, compared by hand) |
| Same, m = 3 (chained S₃) | same | solving degree 6; 20,240 × 20,686 matrix, 27.4 s dense / 2.9 s sparse; 17-variable cell 82–494 s end to end; 27-variable cells estimated at days | no |
| m = 4 | enumeration arm only; Gröbner builder capped at 64 variables | no recorded Gröbner decomposition | no |
| m = 5, 6 | S₅, S₆ exist symbolically (`semaev_leading_form`, S₆ = 190,252 monomials) and are never Weil-descended | nothing recorded | no |
| GPU | `gpu/semaev`, `gpu/macaulay` | never run on a GPU; no GPU on the dev host | no |

The four blockers for m = 5 and 6, from the code survey:

1. **Monomials are `u64` masks** (`MAX_VARS = 64`) in every F₂ solver.
   Chained m = 4 already needs 66 variables at n = 21; m = 5, 6 cannot
   be expressed.
2. **Elimination** is M4RI with block width 4, scalar XOR loops, a
   serial pivot search, and no sparse–dense split in the solving path —
   although the diagnostic sparse path was already measured 9.6× faster
   on the m = 3 degree-6 matrix.
3. **Macaulay construction** (HashMap column index, full products
   `t·fᵢ` with no symbolic preprocessing) costs more than the
   reduction on every stage rung.
4. **No symmetrised binary S₅/S₆ system and no fast exhaustive or
   hybrid solver above degree 2**. FES/Monica is quadratic-only, and
   chaining pays `(m−2)·n` extra full-field unknowns to stay at degree 3.

## 2. The measurement suite (built first)

A change is kept only if it moves one of these, and it has to leave
correctness untouched.

| layer | harness | unit | gate |
|:--|:--|:--|:--|
| **L0 kernel** | `examples/gf2_elim_bench.rs` (new): reduces frozen Macaulay matrices dumped from real decomposition systems (m = 2, 3; degrees 3–6), plus random matrices of the same shape | ns per row-word; rank and a digest of the reduced basis must match | frozen JSON reference, compared by `scripts/pdp_bench.py` |
| **L1 oracle** | `examples/pdp_bench.rs` (new): a PDP ladder over m = 2…6 with **planted** targets (sum of m factor-base points, so a decomposition is known to exist) and random targets, per solver engine | seconds per decided target, success on planted targets, degree reached, largest matrix, word XORs | frozen reference `docs/ic/perf/pdp-reference-v1.json`; a cell that times out is recorded as *unreached*, never as a negative result |
| **L2 stage** | `groebner_stage_bench` (exists) | word XORs, build/reduce/read split | by hand against `research/groebner_stage_20260915` |
| **L3 end to end** | `ic workflow` + ρ, `ic-e2e-benchmark.yml` (exists) | pinned counters + same-host ρ/IC ratio | CI, reference v5 |

The PDP ladder has three tiers so the frontier stays visible:
**reach** (cells solved today, which pin regressions), **frontier**
(cells that are slow today: chained m = 3 at ℓ ≥ 5, m = 4 at small n)
and **aspiration** (m = 5, m = 6 at the smallest sizes that make sense).
A new reference is frozen whenever a cell moves tier.

## 3. Targets, in order

Each item says what it changes, which layer should move, and how the
change could turn out not to help.

**A. Elimination kernel (L0, then L1, L2).**
1. M4RI with block width 8 and multiple Gray-code tables; AVX-512 row
   XOR (512-bit lanes, `vpternlogq` for three-way XOR) with a portable
   fallback selected at runtime, as the scan kernel does.
2. A parallel pivot search: rows split across threads, and the table
   application parallelised from a lower threshold.
3. A Faugère–Lachartre sparse/dense split in the **solving** path:
   eliminate the sparse pivot block with sparse rows first, then run the
   dense kernel on the remaining Schur complement only. This is the
   measured 9.6× from the diagnostic path, moved into production.
   *Falsifier:* at small sizes the build dominates, so L1 may not move
   until B lands.

**B. Macaulay construction (L2, L1).**
1. Rank monomials with the combinatorial number system (graded
   reverse-lex rank is closed form) instead of hashing them.
2. Symbolic preprocessing: only the products `t·fᵢ` whose leading
   monomials are needed (true F4 selection; `pq_f4_f2` already has the
   skeleton), with the F5 criterion on by default where it proves
   useless rows.

**C. Wide monomials (unblocks m ≥ 4).** A width-generic monomial type
(`[u64; W]`, W = 1, 2, 4) for the F₂ solvers. W = 1 must stay exactly
as fast as today (checked at L0/L1), and W = 2 makes chained m = 4 at
n ≥ 21 and m = 5 representable.

**D. Algorithms for m = 5, 6 (L1: the aspiration tier).**
1. **Symmetrised binary S₅ and S₆.** Express them in e₁…e_m (FGHR
   symmetrisation) from the cached symbolic S₅/S₆ and Weil-descend them
   in the symmetric frame. This divides the solution count by m! and
   lowers the degree the solver has to reach.
2. **Hybrid guess-and-solve** (Bettale–Faugère–Perret): fix k
   variables, walking the 2^k guesses in Gray-code order so consecutive
   systems differ by one substitution (the `inherited_f4` idea, made
   systematic), and choose k by measured cost rather than by formula.
3. **Bitsliced exhaustive search for degree ≤ 4** (FES generalised
   beyond quadratic: Gray-code enumeration with k-th derivatives, 512
   candidates per AVX-512 register), as the leaf solver under the hybrid
   and as the baseline every Gröbner path must beat on the same cell.
4. Crossbred (exists, single-threaded) parallelised and put on the
   ladder as an engine.
   *Falsifier:* if the degree of regularity at m = 5 grows as the notes
   predict (Boolean degree m(m−1)), Gröbner cells may stay unreached,
   and the exhaustive and hybrid solvers set the frontier. That is a
   result, and it is recorded as one.

**E. End-to-end pipeline (L3).**
1. Descent is now 43 % of the icv1-f2m53-tm56619371-dac20a85 rung. Candidates: an AVX-512
   batched two-summand walk key, and a pair-table width priced for the
   descent as well as for collection.
2. Selection and table build at larger bases (`what_is_left` in
   `koblitz-collection-aim-20260922.json`: 23 % and 29 %).
3. When D reaches it, an **m = 4 rung** on the e2e gate, so the
   decomposition oracle's progress shows up end to end.

**F. GPU.** Port the L0 kernel and the D.3 exhaustive leaf to CUDA
(`gpu/macaulay` is the starting point). Everything is written to
compile in the existing `nvcc-compile` CI job. It **cannot be measured
here**, because the dev host has no GPU. It is benchmarked only once a
GPU host is available, and is never claimed from CPU numbers.

## 4. How each step is reported

Each step is a commit (or small PR) carrying a before/after table from
the layers it claims to move and a statement of the layers it did not
move. The step is classified by `AGENTS.md` §3: a faster kernel is
**engineering**; a lower degree of regularity or fewer unknowns for the
same decomposition question is an **algorithmic** change and says so. A
regression on any gated layer is reverted, not explained away.

## 5. Log

| date | step | layer moved | before → after | reference |
|:--|:--|:--|:--|:--|
| 2026-09-24 | #694 AVX-512 scan kernel | L3 | icv1-f2m53-tm56619371-dac20a85 collection 4.45 s → 3.55 s | v4 (counters identical) |
| 2026-09-24 | #694 windowed, aimed collection rungs | L3 | icv1-f2m53-tm56619371-dac20a85 IC 4.41 s → 1.65 s | v5 |
| 2026-09-24 | A.1 + A.2: `gf2_elim` Four Russians kernel (up to four adaptive-width Gray-code tables per pass, word-strip pivot search, BMI2 `pext` pattern gather, AVX-512 row update, rayon) replaces block-width-4 M4RI for the oracle's reduced row echelon form | L0; L1 dense solving | m = 3, degree 6 (20,240 × 20,686): elimination 4.12 s → 0.55 s (7.5×); dense `solving_profile` 3.84 s → 0.86 s, now ahead of the sparse path (1.98 s). Stage ladder unmoved: its matrices sit below the kernel's size gate, and the build dominates it (B) | `gf2-elim-reference-v1.json`; reduced form bit-identical on every cell |
| 2026-09-24 | B (part): decomposition systems instantiated from a per-thread `DecompositionTemplate` memo; Macaulay row cap read once per matrix | L2 | system build was 29 % of an m = 2 decomposition at n = 23 (callgrind); stage-ladder wall within its noise (tens of ms) | equations identical (new test) |
| 2026-09-24 | L1 frozen: `examples/pdp_bench.rs`, balanced ladder m = 2…6 | — | see §6 | `pdp-reference-v1.json` (a few frontier timings overlapped another job on the host; hits and statuses are unaffected) |
| 2026-09-24 | E.1: descent walk steps all 64 walks with `add_many_lazy(G, walks)` (the AVX-512 kernel) instead of `add_pairwise` | L3 | icv1-f2m53-tm56619371-dac20a85 descent 0.729 s → 0.622 s (−15 %, paired, 3 runs each); icv1-f2m41-tm2308219-7f48b14a unchanged within noise | v5, every counter identical |
| 2026-09-24 | E.1: the workflow's solve stage decides its targets in parallel (rayon, state written per target under a lock) | L3 wall only | solve-stage wall: icv1-f2m53-tm56619371-dac20a85 0.756 s → 0.183 s (4.1×), icv1-f2m41-tm2308219-7f48b14a 0.212 s → 0.068 s (3.1×). The gated `descent_seconds_total` sums per-target walls, so the gate prices the same work as before — by design, since ρ runs on one core | v5, every counter identical |
| 2026-09-24 | D.2 probe: summand-first splitting (`SOLVER_SPLIT_RULE=lowest`) at n = 31, m = 3 | L1 | planted 0/2 → 1/2, at 63 s a target against meet in the middle's 0.1 ms | exploratory; default unchanged |
| 2026-09-24 | E.2: the windowed and aimed collection scan (`witnesses_fast_scan`) forms its rests with `add_many_lazy` — the AVX-512 kernel the full scan already used — completing ordinates only for keys the filter admits | L3 | icv1-f2m53-tm56619371-dac20a85 unit of 2048 probes on one thread 90 ms → 60 ms; precompute 0.95 s → 0.80 s, IC whole process ≈ 1.39 s | v5, every counter identical |
| 2026-09-24 | E.3: the folded table's orbit keys (`keys_of`, used by the full scan, the windowed/aimed scan and the descent) are computed in bulk by `FrobeniusCanon::canon_in_place`, a branch-free all-rotations minimum on AVX-512, sixteen keys per call | L3 | paired, 3 runs each: icv1-f2m53-tm56619371-dac20a85 IC whole process 1.43 s → 1.05 s (−26 %; descent 0.61 → 0.43 s, precompute 0.82 → 0.62 s); icv1-f2m41-tm2308219-7f48b14a 0.30 s → 0.21 s (−29 %). In isolation the bulk key is slower than the scalar one (16.6 vs 13.4 ns); in the scan it is faster, for a reason not established | v5, every counter identical |
| 2026-09-24 | *Tried, dropped:* two-stage prefetch in the scans (filter word at 2·lookahead, the admitted key's table run at the lookahead) | L3 | no change within noise (icv1-f2m53-tm56619371-dac20a85 precompute 0.648 → 0.632 s, paired 3×3). The hypothesis that false positives' table-run misses dominate the lookup loop is falsified | reverted |
| 2026-09-24 | *Tried, dropped:* a larger pair-table filter (16 bits a key instead of 4–8) | L1 micro | scan 61.7 → 54.1 ns a summand, but +50 % table memory at the 4 GiB budget, and the filter layout is a persisted format (`examples/load_fold_table.rs`) | not landed |
| 2026-09-24 | *Measured, open:* where a windowed scan's time goes at n = 53 (window 1024, one thread): subtraction 10.9 ns, bulk key 9.5 ns, filter test 3.1 ns, and **resolving the 12.3 % of keys the filter admits 13–15 ns** — about 75–110 ns an admitted key, almost all in `compact_contains`. A prefetch of the run and a branch-free AVX-512 tag compare each left it unchanged, so it is neither the run's cache miss nor the run scan's branches; not yet explained | L1 micro | — | nothing landed |
| 2026-09-24 | C: `wide_groebner` — the chained system in `u128` monomials (≤ 128 unknowns), solved by branching on summand bits only with a linearisation step (`gf2_elim`) at every node and a group lift at the leaves | L1 | n = 31, m = 3: planted 0/2 → **2/2** (82 s a target); n = 31, m = 4 (86 vars): **1/1 planted, 241 s** — the first m = 4 Gröbner decomposition at this size; n = 39, m = 3 (78 vars) and n = 31, m = 5 (123 vars): no target decided in 400 s; n = 31, m = 6 (154 vars) exceeds 128. Meet in the middle on the same cells: 0.1–0.6 ms, 7 ms (m = 5), 0.21 s (m = 6) | engine agrees with enumerate on every reach cell |
| 2026-09-24 | D (symmetry): `wide_groebner` searches only summands in non-decreasing order, branching each summand from its highest coordinate down (`KIC_WIDE_ORDER=0` / `KIC_WIDE_BRANCH=low` are the controls) | L1 | s a target, unordered → ordered: n = 15, m = 3 0.090 → 0.067; n = 15, m = 4 0.88 → 0.38; **n = 15, m = 5 4.95 → 0.62 (8×)**; n = 31, m = 4 241 → 75 (the branch order; ordering itself flat there) | answers identical |
| 2026-09-24 | **Correction:** the wide engine's "n = 31, m = 3: 2/2 planted at 82 s a target" (row C) did not reproduce. Rerun with the same seeds, both the commit that reported it (d8c4df66) and the current one fail to decide the cell's first target within 600 s. Whatever produced the earlier figure, it is not a property of the engine; the cell is recorded as unreached | L1 | — | row C's n = 31, m = 3 figure withdrawn |
| 2026-09-25 | D (hybrid finish): once m − 1 summands are fixed the last is looked up in the base (≤ 2^(m−1) additions) instead of branched over (`KIC_WIDE_FINISH=0` control) | L1 | s a target: n = 15, m = 4 0.39 → 0.24; n = 15, m = 5 0.56 → 0.44; n = 31, m = 4 75 → 57, and all four targets decided within the budget | answers identical |
| 2026-09-25 | C (past 128 unknowns): when the whole chain does not fit, branch on the k trailing summands with the chain *suffix* that does (`WideSystem::build_suffix`, k·(ℓ + n) unknowns) and decompose the remainder recursively | L1 | makes n = 31, m = 6 (154 unknowns) runnable at all; recursion tested on small curves by lowering the cap | new test |
| 2026-09-25 | Engineering: linearisation columns laid out by a counting pass and indexed with `FxMap` (a comparator sort and SipHash were ~50 % of a search) | L1 | n = 31, m = 4, ℓ = 5: 0.97 → 0.76 s and 3.86 → 2.74 s a target, node counts identical | same search |
| 2026-09-25 | **Degree experiment** (`KIC_WIDE_PROLONG=D`, off by default): prolong every node's system to degree D (each equation of degree < D times every variable present) before splitting. n = 31, m = 4, ℓ = 5, two planted targets | L1 | nodes 1,639 / 4,505 → 993 / 3,745 (D = 3) → 931 / 3,443 (D = 4); leaves 191 / 1,308 → 1 / 1; time 0.67 / 2.77 s → 15.6 / 46 s (D = 3) → 56 / 255 s (D = 4) | see below |
| 2026-09-25 | Engineering: `wide_groebner` searches its tree's subtrees in parallel (breadth-first frontier, rayon, shared budget and stop flag); constant substitutions without a multiplication | L1 | 4 cores, s a target: n = 31, m = 4 57 → **21** (all 4 targets decided); n = 31, m = 5 planted 13.5 → **1.65**; **n = 31, m = 6 (154 unknowns, suffix recursion): 2/2 planted at 9.6 s** — the first m = 6 Gröbner decompositions at this size here. Random targets at m = 5, 6 (almost surely no decomposition, so a full refutation) are still undecided within 700 s; meet in the middle answers them in 7 ms and 0.21 s | answers verified in the group |
| 2026-09-25 | D (point branching): `wide_groebner` fixes a whole summand a node, over the coordinate vectors whose abscissa is a factor-base point's, in non-decreasing order (`KIC_WIDE_POINTS=0` restores bit-by-bit branching). A summand bit the linearisation already eliminated as `v = g` now keeps `g + value` as an equation when it is assigned, instead of dropping it | L1 | 4 cores, s a target, baseline → new: n = 15, m = 4 0.104 → 0.056; n = 15, m = 5 0.23 → 0.12; n = 15, m = 3 0.022 → 0.053 (slower: ℓ = 5, m = 3 has little to prune); **n = 31, m = 4 15.1 → 2.5**; **n = 31, m = 5 214 (3 of 4 targets in 300 s) → 34.9, all four decided — both random targets fully refuted**, the first complete m = 5 cell at n = 31 | verdict digests identical on every cell both decided |
| 2026-09-25 | D (suffix symmetry): the suffix recursion's k summands are the k largest, so the recursive head searches only abscissae ≤ the least of them | L1 | **n = 31, m = 6 (154 unknowns): complete — 2/2 planted (1.7, 2.8 s), both random targets refuted (≈ 231 s each)**; before, no random target was decided in 700 s. Meet in the middle on the same cell: 0.21 s. **Correction** to the parallel-search row: its m = 6 "2/2 planted at 9.6 s" was the luck of the parallel search order — a rerun of the same baseline decided no target in 200 s | suffix test covers it |
| 2026-09-25 | *Measured, dropped:* at n = 31, m = 6 the suffix recursion with k = 3 is pure enumeration — a random target visits all C(34, 3) = 5,984 sorted suffix triples (the free-`w_0` suffix system prunes none), then ≈ 46,000 inner m = 3 searches, 6.1 M linearisations in all. Peeling one summand instead (k = 1, the m = 5 remainder in one 118-unknown search) is worse: 742,048 finish-lookup leaves and ≈ 840 s for one random target against ≈ 220 s | L1 | — | not landed |
| 2026-09-25 | Engineering: `wide_groebner` polynomial bookkeeping. Callgrind (n = 15, m = 4, one thread) put sorting and substitution at ~70 % of a search and elimination under 2 %. A branch assigns a summand's ℓ constants in one masked pass (`assign_constants`), a linearisation substitutes its whole batch of linear consequences in one pass a polynomial (`substitute_all`, sound because reduced form clears every pivot column from every other row; the leading variable is now the row's pivot column), and the columns are deduplicated by hash instead of sorting every term | L1 | instructions 8.95 G → 4.60 G. 4 cores, s a target, main → new: n = 15, m = 3 0.052 → 0.024; n = 15, m = 4 0.053 → 0.042; **n = 31, m = 4 2.82 → 1.33; n = 31, m = 5 39.8 → 31.1; n = 31, m = 6 154 → 49** (random refutation ≈ 300 → ≈ 97 s) | verdict digests identical on every cell |
| 2026-09-25 | *Tried, dropped:* the admitted-key cost in the windowed scan (the open row above). Timed at n = 53, window 1024, one thread: skipping resolution entirely 33 → 24.5 ns a summand, and `compact_contains` alone accounts for all of it. Prefetching each admitted key's `bucket_start` entry and run, staged ahead of the probe (16 and 8 keys; with and without hashing each key once a block), left it unchanged or worse: 33–37 ns against 33–39 ns (±3 ns run-to-run), and the icv1-f2m53-tm56619371-dac20a85 gate's IC total 0.90 / 1.00 / 0.91 s against 0.87 / 0.99 / 0.86 s. The icv1-f2m53-tm56619371-dac20a85 table stores 1.1 M pairs, about 4.4 MB of runs, so it mostly fits in the last-level cache: the cost is not DRAM latency, and prefetching cannot hide it | L1 micro | — | not landed |
| 2026-09-25 | Engineering: `wide_groebner` reads each reduced row back without a sort — columns ascend within a degree, so a row is one ascending run a degree, merged pairwise (`merge_degree_runs`); row term lists and the column index are preallocated. A k-way merge picking the least head each step was tried first and cost as much as the sort (dropped) | L1 | instructions, one thread: n = 15, m = 5 3.00 → 2.44 G; n = 15, m = 4 4.60 → 3.76 G. 4 cores, s a target, main → new: n = 31, m = 4 1.40 → 1.30; **m = 5 34.1 → 27.4**; m = 6 57.2 → 53.8 (m = 4 and m = 6 within run-to-run spread: main's m = 6 measured 49 earlier the same day) | verdict digests identical |
| 2026-09-25 | **Measured:** where icv1-f2m53-tm56619371-dac20a85's whole method goes (ρ off; callgrind, one thread, scalar paths — valgrind has no AVX-512). The logs stage is relation collection, not linear algebra: its extension is 71,680 of 73,728 trials (147 relations for 144 columns), linear algebra 0.7 ms. Collection scan 68 % of instructions (`add_many_lazy` 48 % incl. `batch_inv` 28 %; Frobenius canonicalisation 24 %; the admitted-key lookup < 2 %), descent 19 %, pair table 4.6 %, setup ≈ 4 %, selection and linear algebra < 1 % each. Natively SIMD takes the method from ≈ 4.0 to 2.5 CPU-s | L3 | wall, 4 threads: icv1-f2m53-tm56619371-dac20a85 1.00–1.05 s (collect 0.13–0.17, logs 0.57, solve 0.17–0.20); icv1-f2m41-tm2308219-7f48b14a 0.18–0.23 s | ranks the next E2E targets: relation yield a trial, then the batch inversion and the canonical key |
| 2026-09-26 | Engineering: the folded pair-table build keys a row with the scan's kernels (`add_many_lazy`, bulk `canon_in_place`) instead of `add_many` and a scalar key a pair, and keys each pair **once**, placing it by a two-level partition (256 coarse partitions by hash, then a counting sort within each) instead of a count pass plus a fill pass through shared atomic cursors. Past 2 GiB of transient (12 B a pair) it keeps the two-pass build. `KIC_FOLD_BUILD=scalar` is the control | L1 | build at n = 53, 4 threads: 15,000 points 0.09 → 0.04 s; **45,000 points 1.03 → 0.33 s** (at 45,000 the atomic placing was 0.5 of the old 0.93 s). Gate against v5: all three rungs pass, counters identical; ρ/IC icv1-f2m41-tm2308219-7f48b14a 7.75 → 8.34, icv1-f2m53-tm56619371-dac20a85 14.84 → 15.60 | tables identical (new test: bucket offsets, filter and each bucket's words) |
| 2026-09-26 | E (rungs, **new reference v6**): with the build cheap, a base-size sweep on the same curves (ρ off) moves the optimum from 15,000 to ≈ 20,000–30,000 points at degree 53 and from 4,759 to ≈ 6,000 at degree 41; collection unit size and window scale move it by less than run-to-run spread. New rungs `k0n41-subgroup-wide.json` (6000) and `k0n53-subgroup-wide.json` (30000), windows scaled with `|F|`; the v5 files are unchanged | L3 | same host, v5 rung → v6 rung: icv1-f2m53-tm56619371-dac20a85 IC whole process **1.775 → 1.013 s** (descent trials 7.80 M → 2.06 M, summands scanned 31.7 M → 16.1 M), ρ/IC 15.60 → 27.28; icv1-f2m41-tm2308219-7f48b14a 0.316 → 0.258 s, ρ/IC 8.34 → 10.28 | `ic-e2e-reference-v6.json` (engineering, AGENTS §3) |
| 2026-09-26 | **Measured:** algebraic PDP at n = 53 over a non-invariant `V` (`examples/pdp_n53_bench.rs`; there is no Frobenius-stable `V` of useful size at n = 53) | L1 | m = 2 decomposes to ℓ = 22 (refutation 80 s, 2^18 branches), m = 3 to ℓ = 12 (planted, up to 1,167 s); balanced cells out of reach; every cell 10³–10⁴× slower than enumeration | see §8 |
| 2026-09-30 | *Tried, dropped:* m = 4 relations in the icv1-f2m53-tm56619371-dac20a85 pipeline (`summands: 4`, full pair-table rows, ρ off). An m = 4 trial walks |F|²/2 pair lookups; by 8,000 points it already yields about one relation a trial, and past that the relations needed grow like |F| while a trial costs |F|² | L3 | best m = 4 cell 3.5 s (8,000 points; 2,000–5,000: 15–25 s) against 0.66 s for the v6 m = 3 rung on the same host | not landed |
| 2026-09-30 | Engineering: `KoblitzCurve::new` factored `#E` by big-integer trial division up to √r (≈ 2²² divisions at n = 53); for `#E < 2⁶⁴` it now factors in `u64` and stops as soon as the remainder passes a deterministic Miller–Rabin test (new test: same factorisation as trial division, every Koblitz order n ≤ 63). A re-sweep of the base size on current main keeps 30,000 points (0.55 s wall, ρ off) | L3 | curve construction at n = 53: 70 → 1 ms; icv1-f2m53-tm56619371-dac20a85 select stage 0.12 → 0.049 s; icv1-f2m31-tm90707-c95f16f5 IC whole process now 0.028 s. v6 gate: all rungs pass, counters identical | v6 |
| 2026-09-30 | **Measured:** native profile of icv1-f2m53-tm56619371-dac20a85 (v6 rung, ρ off, `perf` on the `cpu-clock` software event — no hardware PMU in this VM; AVX-512 paths live). Self time: `compact_contains` 14.2 %, `witnesses_fast_scan` 12.5 %, canonical keys (`least_rotation16_avx512` + `canon_in_place`) ≈ 15 %, AVX-512 point addition ≈ 10 %, scalar `batch_inv`/`inv`/`sqr` ≈ 9 %. In `compact_contains`, 87 % of samples sit on the loop that walks a run comparing tags | L3 | stages on this host: select 0.05, collect 0.15, logs 0.19, solve 0.07 s; run-to-run spread ≈ ±0.04 s | ranks what is left; no single target |
| 2026-09-30 | *Tried, dropped:* at 30,000 points (a 17.6 MB table, past the cache) staged run prefetch again, and a larger presence filter (8, 16, 32 bits a stored pair instead of 4) to admit fewer keys | L3 | 5 × 2 paired runs: staged 0.46–0.50 s against filter-only 0.44–0.47 s; filter sizes 0.43–0.53 s, all within spread | not landed |
| 2026-09-30 | *Measured, unchanged:* icv1-f2m53-tm56619371-dac20a85 descent with 2 against 3 summands | L3 | solve stage 0.065–0.079 s (2, the v6 rung) against 0.074–0.082 s (3) | v6 keeps 2 |
| 2026-12-15 | Engineering: the folded build's per-run filters and their merge. Under `FilterLayout::Top` the filter word is the hash's top `filter_bits − 6` bits and the partition the top `part_bits` of them, so each partition owns a contiguous word run and the fill runs' regions are disjoint: `fold_partitioned` fills one shared buffer through each run's own region and skips the sequential merge passes (the Low layout and narrow filters keep the copies and the merge). Shared host, 6 paired rounds, n53 rung, rho off, `perf stat`: instructions 2.6604 B → 2.6092 B (−1.94 %, no arm overlap); minor faults ~32 k → ~25.8 k (−20 %); cycles median ratio 0.949 (4/6, co-tenant noise). n31 instructions −0.3 %, faults −9 %; n41 faults −38 %, instructions ±0.3 % (its merge is 3 passes over 1 MB). Gate: every pinned counter identical, 32/32 targets confirmed by both methods on all three rungs; the wall-ratio component fails on this host exactly as the baseline does (co-tenant memory pressure; n53's ratio moved 3.47 → 6.58, still under its floor). Bit-identity against the two-pass builder: the partitioned/two-pass and thread-count identity tests (build 3c binary `dac3232c…`) | L3 | `research/ic_e2e_perf_20261215/round2/`; record `20261215T1926Z-ic-e2e-perf-loop-20261215` | v7 (counters identical) |
| 2026-12-15 | *Measured, dropped:* `KIC_SCAN_LOOKAHEAD` 32 → 64 (the scans' filter-test prefetch distance), 10 paired rounds, n53: cycles median ratio 0.984, `L1-dcache-load-misses` median ratio 1.016, instructions +0.1 % — inside the A/A spread on both | L3 | nothing landed; the knob stays, default 32 = the old constant | v7 |
| 2026-12-15 | *Measured, host-dependent:* `KIC_FILTER_DOUBLE`. This host (shared, Zen 5, THP 2 MiB allocation failing: `compact_fail` 21.2 M vs `compact_success` 6.4 M): `=0` is 0.64–0.82 × default cycles (median 0.75, 6/6 rounds), collect −60 %, build −66 %, counter-identical; n41 `=0` wins (0.78–0.94 ×), n31 neutral. The frozen 2026-11-15 study (isolated Xeon 4c, THP=always, 24 rounds) measured the opposite: doubling won collect −10 % (filter cycles 12.4 → 9.5 a summand). The width trades admission rate against filter residency and build footprint, and the winner flips with host conditions — default stays ON (the gate's host class matches the study); the knob is the instrument | L3 diagnostic | `research/ic_e2e_perf_20261215/knob_screen/` | v7 |
| 2026-12-15 | *Measured:* the three November features marked "not yet measured", instruction counts on the n53 rung (3 paired rounds each): `KIC_SCAN_VFILTER=0` +14.3 %, `KIC_WALK_VFILTER=0` +1.7 %, `KIC_INV_TABLES=0` +0.9 % — all three earn their keep, all stay on | L3 | `research/ic_e2e_perf_20261215/knob_screen/results.tsv` | v7 |
| 2026-12-15 | Engineering: the startup executable receipt moves off the critical path. A release `ic` is ~90 MB of text and the receipt read and BLAKE3-hashed all of it before the first stage — 46 % of a whole `k0n31` run's cycles (perf, 2026-12-15). The hash now runs on a worker thread started at the same moment and joined when the report is assembled; the mapping is read-only private, so it still pins the launch-time file against a rename-based rebuild, and the digest is the same sequential BLAKE3 of the whole file (two tests pin it against the old read loop and the worker against a synchronous hash). Process walls, 5 interleaved rounds, rho off (`research/ic_e2e_perf_20261215/round3/`): k0n31 1.082 → 0.968 s median (below the baseline's whole spread, 5/5 paired wins), k0n41 1.395 → 1.385 s (4/5), k0n53 5.422 → 3.013 s (5/5, walls co-tenant-noisy). Gate: every pinned counter identical, 32/32 confirmed on all three rungs; the wall-ratio component fails on this host as it does for the baseline, and n53's ratio moved 6.58 → 10.77 | process wall (the gate's stage timers exclude start-up) | `candidate/ic-merged-round3`, record `20261215T1926Z-ic-e2e-perf-loop-20261215` | v7 (counters identical) |
| 2026-12-15 | Engineering: the solve loop's per-target `state.json` fsync deferred to the stage end. The resume-critical record is `solutions.json` (written per target, unchanged): a resumed run's skip decision reads its verified indices alone, and a crash mid-solve leaves `state.json` at its pre-stage status, so the stage re-runs and skips — verified by code reading and a crafted mid-solve resume (state pending + 10/32 solutions kept → re-run completed 32/32). The stage-end state write already existed; the per-target one was an extra fsync, serialization and rename per target. Process walls, 5 interleaved rounds, rho off, baseline arm = the round-3 candidate (`research/ic_e2e_perf_20261215/round4/`): k0n31 1.618 → 0.920 s median (5/5 paired wins, medians do not overlap), k0n41 1.768 → 1.356 s (5/5, do not overlap), k0n53 8.529 → 3.205 s (4/5, one lucky quiet baseline round; co-tenant-noisy). Gate: every pinned counter identical, 32/32 confirmed on all three rungs; the wall-ratio component's k0n31 row sits at the noise floor on this host (0.03 against a 0.04 floor, where the round-3 gate read 0.07) and n53 moved 10.77 → 13.23 against its 14.94 floor | process wall | record `20261215T1926Z-ic-e2e-perf-loop-20261215` | v7 (counters identical) |
| 2026-12-15 | Engineering: the intermediate artifacts lose their fsync; the crossover timers keep the wait out. `write_atomic_no_fsync` replaces the durable write for the factor base, the per-unit relation files and the logs table — the three artifacts a resumed run re-derives behind an `exists()` guard (missing ⇒ the stage re-runs; `load_units` re-runs any unit it cannot match to the factor-base digest), verified empirically: artifacts deleted with the state left complete ⇒ all stages re-ran and the run completed. `state.json`, the per-target `solutions.json` and the final report keep their fsync. An `strace` of one k0n31 run showed 49 fsyncs totalling 1.2 s on this contended host (8–170 ms each), seven of them inside the select+collect+logs+pair-table timers the end-to-end figures are built from. Paired A/B, 5 interleaved rounds, rho off, baseline arm = the round-4 candidate (`research/ic_e2e_perf_20261215/round5/`): the crossover numerator (select+collect+logs+pair-table stage timers) k0n31 0.133 → 0.081 s (0.61×, 5/5, no overlap), k0n41 0.274 → 0.155 s (0.57×, 5/5), k0n53 0.285 → 0.195 s (0.68×, 5/5); process walls 0.79–0.87×, 15/15. Gate: every pinned counter identical, 32/32 confirmed on all three rungs; the end-to-end crossover now reads **yes on k0n41 and k0n53** (ratios 12.03 → 5.33 and 29.88 → 39.28 against floors 6.02 and 14.94 — both cross ρ; the k0n41 floor shortfall is this host's wall noise, as for baseline and candidate alike), k0n31 unchanged at 0.08 against its 0.04 floor, crossover still no | crossover numerator (stage timers) + process wall | record `20261215T1926Z-ic-e2e-perf-loop-20261215` | v7 (counters identical) |
| 2026-12-17 | Engineering: `state.json` renames without the `fsync` too — every resume combination self-heals (process crash ⇒ page cache intact, state stays current; power cut ⇒ the state may revert, guarded stages re-run and the artifact guards re-derive; ext4 ordered mode covers the rename window). The per-target `solutions.json` and the final report keep their fsync. Riding in the same round, a **resume defect fixed**: with `state.json` lost or reverted and `solutions.json` fully verified, the re-run solve stage skipped all 32 targets but `state.solved_targets` started at 0 and was only updated inside the per-target closure, so the completion check reported the stage failed — rc 1 with the solutions in hand (reproduced identically on the round-5 binary, hence pre-existing); the counter is now seeded from the per-target record at stage start, and a fresh run is field-for-field identical to the pre-fix binary's report. Resume contract then verified empirically on three combinations (state deleted + artifacts present; stale state with solve pending; everything deleted ⇒ full re-run): all complete 32/32. Paired A/B, 5 interleaved rounds, rho off, baseline arm = the round-5 candidate (pre-fix binary `fc1fde3a…`, shipping `c758be73…`): the crossover numerator k0n31 0.0820 → 0.0150 s (0.173×, 5/5, no overlap), k0n41 0.1687 → 0.0191 s (0.121×, 5/5), k0n53 0.2458 → 0.0856 s (0.348×, 5/5); walls 0.67–0.80×. Gate: every pinned counter identical, 32/32 confirmed on all three rungs; the end-to-end crossover reads **0.25 on k0n31** (its 0.04 floor cleared; ic_whole 0.0199 s against ρ 0.0051 s, still no), **29.27 on k0n41** and **68.12 on k0n53** (both yes). A pre-existing test red found on the way (`the_probe_budget_is_the_run_s_own_collection_volume`, deterministic on this branch and on the round-5 HEAD, code path untouched by this branch): the test asserts `collection_window: None` ⇒ full scan, but `ProbeBudget::for_run` defaults it to ⌈\|F\|/3⌉ — reported on the PR, fix belongs to main | crossover numerator (stage timers) + process wall | record `20261215T1926Z-ic-e2e-perf-loop-20261215` | v7 (counters identical) |
| 2026-12-17 | Engineering: the workflow caps rayon's global pool. The report prices `descent_seconds_total` as the *sum of per-target walls* and the workflow's parallel sections are small batches (32 targets × ~30 µs); rayon's default all-core pool (64 threads here) queues those tasks behind each other and behind co-tenants and inflates the priced walls several times the serial work. Measured on k0n31, fresh runs: per-target descent wall 0.000205 s at the default pool vs 0.0000294 s at one thread, with counters, relation logs and verified solutions identical at 1/4/8 threads — the work is scheduling-invariant, only the priced walls move. `workflow::run` now sets `RAYON_NUM_THREADS` to `min(available_parallelism, 8)` unless the caller set it explicitly (rayon initialises its pool lazily on first use, inside `run`; an explicit setting always wins, matching the thread discipline `ic price` already enforces). Paired A/B, 5 interleaved rounds, baseline arm = the round-6 candidate (`research/ic_e2e_perf_20261215/round7/`): the crossover numerator ic_whole (precompute + pair-table + descent-total stage timers, ρ on) k0n31 0.0129 → 0.0085 s (0.648×, 5/5, and the candidate's spread collapses to 0.0082–0.0086 against the base arm's 0.0119–0.0229 — contention no longer inflates it), k0n41 0.0203 → 0.0164 s (0.796×, 4/5), k0n53 0.0971 → 0.0931 s (0.941×, 3/5, one host-noise outlier in both arms; ρ margin 66×); walls 0.96–1.03×. A direct thread sweep on k0n53 (8/16/32/64) shows the cap does not structurally slow the large batch: precompute 0.043 s at 8 threads against 0.058 s at 64 — contention dominates even there. Gate: every pinned counter identical, 32/32 confirmed on all three rungs; the end-to-end crossover reads **0.45 on k0n31** (0.25 → 0.45 against the frozen 0.08; ic_whole 0.0130 s against ρ 0.0059 s, still no — its 0.04 floor is cleared with margin), **33.04 on k0n41** and **66.60 on k0n53** (both yes). Both gate runs are kept: `runs/r7-gate-00` (PASS 3/3, a host spike read n53 precompute 0.148 s) and the clean shipping record `runs/r7-gate-01`. Even at one thread ic_whole 0.0078 s is still above ρ: k0n31 parity needs the precompute cut next (select candidate scoring, the seed-independent collect units, the logs stage) | crossover numerator (stage timers) + process wall | record `20261215T1926Z-ic-e2e-perf-loop-20261215` | v7 (counters identical) |
| 2026-12-17 | Engineering: the `m_can_decompose` verdict is memoized. A workflow builds two `RelationCollector`s over the same factor base with the same summand count, and the second (the logs extension) re-walked the sumset layer to re-derive the same verdict — `kic_timing` charged it 0.000704 s of the 0.000741 s construction, ~97%. `FrobeniusFactorBase.derived` now carries a `OnceLock<(u64, Arc<bool>)>` cell keyed by `classes_fingerprint(kc)·A ^ m·B`, filled through the existing `derived_or_build` pattern (a key mismatch rebuilds without overwriting, so a different curve, base or `m` never reads a stale verdict; one `m` per workflow run hits the cache on the second construction). The verdict is deterministic, so nothing else moves. Paired A/B, 5 interleaved rounds, ρ on, `RAYON_NUM_THREADS=1`, baseline arm = the round-7 candidate (`research/ic_e2e_perf_20261215/round8/`): the crossover numerator ic_whole k0n31 paired ratio **0.474, 5/5 wins** (cand spread 0.0169–0.0482 s vs base 0.0364–0.1043 s), k0n41 0.949 3/5, k0n53 1.074 2/5 — neutral-within-noise where the ~0.0007 s mechanistic saving is a small fraction of a larger pipeline; absolute stage timers were inflated ~6× by this host's swap saturation, so the paired same-window ratio is the decision metric; the measured n31 cut (~0.018 s median) exceeds the mechanistic prediction and is attributed to the candidate binary by the paired protocol. Counters identical, 0 mismatches across 30 runs. Gate `runs/r8-gate-00` **PASS 3/3** with the wall-ratio component passing on this host for the first time in the loop (clean runs, no spikes): every pinned counter identical, 32/32 all rungs; the end-to-end crossover reads **0.59 on k0n31** (0.08 frozen → 0.45 r7 → 0.59 r8; ic_whole 0.00812 s against ρ 0.00475 s — parity still short by ~1.7×), **25.43 on k0n41** and **32.41 on k0n53** (both yes; the falls from the r7 readings are same-host ρ noise) | crossover numerator (stage timers) + process wall | record `20261215T1926Z-ic-e2e-perf-loop-20261215` | v7 (counters identical) |
| 2026-12-17 | Engineering: `Pruned` specs over `Divisor` parents skip the parent materialisation. The pruned recipe lifted the whole degree-11 invariant-factor subspace (2^11 abscissae, each a curve point pair plus a Frobenius orbit walk) to then discard ~79% of it; `select.materialize` was 0.0024–0.0025 s of the 1-thread k0n31 pipeline. The restricted base only needs the retained orbits' x-sets, and a signed orbit's x-set is the Frobenius x-orbit of its representative (negation on binary curves is `(x, y) ↦ (x, x + y)`, which fixes x), so the x-sets are produced by walking the 35 retained representatives' x-orbits directly; the parent metadata (subspace basis, dimension, linearised-divisor bitmask, exponent positions) is reproduced exactly as `build_frobenius_factor_base_from_divisor` computes it and the base is finished by the same `finish_factor_base_domain` the restricted path calls, so the result is byte-identical to materialise-then-restrict (replay test asserts it). Divisor index validation, `span_f2` parent-x-set membership and orbit-minimum checks preserved; fast path covers only `Divisor` parents on plain k=1 endomorphism curves with `ell ≤ 20`, everything else falls back to the materialise path. Paired A/B, 5 interleaved rounds, ρ on, `RAYON_NUM_THREADS=1`, baseline arm = the round-8 candidate (`research/ic_e2e_perf_20261215/round9/`): the crossover numerator ic_whole k0n31 paired ratio **0.713, 4/5 wins** (cand clean runs 0.00697–0.00761 s vs base median 0.01105 s; base r4 a 0.076 s spike), k0n41 0.994 / k0n53 0.928 neutral-within-noise where the spec is `SubgroupOrbits` (untouched); counters identical, 0 mismatches across 30 runs; the A/B ran while a baseline test-build was compiling, so the paired same-window ratio is the decision metric. Gate `runs/r9-gate-00` **PASS 3/3**: every pinned counter identical, 32/32 all rungs; the end-to-end crossover reads **0.69 on k0n31** (0.08 frozen → 0.45 r7 → 0.59 r8 → 0.69 r9; ic_whole 0.0071 s against ρ 0.00493 s — parity still ~0.0022 s short), **24.97 on k0n41** and **34.13 on k0n53** (both yes) | crossover numerator (stage timers) + process wall | record `20261215T1926Z-ic-e2e-perf-loop-20261215` | v7 (counters identical) |
| 2026-12-17 | Engineering: the `m_can_decompose` walk skips the redundant layer-1 recomputation and exits early on the final layer. The verdict walk started at the singleton `{O}` and recomputed the class closure it already had (`shared_cofactor_classes`' 1240 points = 20 π/negation orbits × 62), then walked iteration 2 as a 20-rep × 1240-class grid (24800 points) whose 1492-point orbit closure is exactly E[h] — the cofactor group. Two changes: (A) seed the walk with the class points/keys and loop from j = 2 (m ≤ 1 early-returns unchanged, m = 2 falls out of the empty loop); (C) on the **final layer only**, return true as soon as a grid seed's key is already in `class_keys` — sound because the classes are π/negation-closed and a finite invariant set of a bijection is closed under inverses, so orbit(s) ∩ class_keys ≠ ∅ ⇔ s ∈ class_keys. Since `class_keys` covers 1240 of the 1492 walk outputs (~83%), the first grid seed lands in a class with high probability and the full grid + closure never runs. Slow path and reference walk untouched; differential test pins the new verdict against the old implementation on m = 0..7 across 12+ curves. Paired A/B: the 5-round full-rung run was null under load ~80 (median 1.024 — measurement power, not absence of effect); the 15-round n31-only rerun (`RAYON_NUM_THREADS=1`, taskset 4-15) reads paired ic_whole cand/base median **0.835, 11/15 wins** (cand median 0.00962 s vs base 0.01049 s; cand clean runs 0.00653–0.0082 s), 0 counter mismatches across 30 runs; combined measured saving ~0.9–1.0 ms (lever A ≤ 0.4 ms + lever C collapsing iteration 2) | crossover numerator (stage timers) + process wall | record `20261215T1926Z-ic-e2e-perf-loop-20261215`; `research/ic_e2e_perf_20261215/round10/` | v7 (counters identical) |
| 2026-12-17 | Engineering: the `m_can_decompose` verdict gets a witness-based fast path. The verdict `∃ c₁..c_m ∈ classes: Σ = O` needs only one witness. For `m >= 3` on the fast path (n <= 63), a fixed-seed `StdRng` (seed `0x0dca_fe0c_a11e_7715`) runs up to 256 trials of m−1 random class additions via `fast.add`, checking `class_keys.contains(&pack_fast(sum))`; a hit returns true with an exact certificate (c_m = −sum is a class by negation-closure), exhaustion falls through to the existing deterministic walk unchanged. This replaces the cold call's 24800-point grid batch (~0.76 ms) plus replay (~0.4 ms) — the fine probe had charged 2.33 ms to the cold mcd, 97% of `collect.collector_new` — with the random search. m=1, m=2, the slow path (n > 63) and the reference walk untouched; three semantic tests (naive-walk differential, fast-vs-general differential, cofactor-class m=1..4) pin the verdict against the reference. Paired A/B, 15 n31-only rounds, `RAYON_NUM_THREADS=1`, taskset 4-15, baseline arm = the round-10 candidate (`research/ic_e2e_perf_20261215/round11/`): paired ic_whole cand/base median **0.836, 12/15 wins** (cand median 0.00856 s vs base 0.01000 s; crossover base 0/15 → cand 3/15), 0 counter mismatches across 30 runs; measured saving ~1.4 ms, consistent with the ~1.2 ms prediction. Gate `runs/r11-gate-00` **PASS 3/3**: every pinned counter identical, 32/32 all rungs; the end-to-end crossover reads **0.79 on k0n31** (0.08 frozen → 0.45 r7 → 0.59 r8 → 0.69 r9 → 0.71 r10 → 0.79 r11; ic_whole 0.00769 s against ρ 0.00604 s — parity still ~1.27× short), **23.97 on k0n41** and **31.22 on k0n53** (both yes) | crossover numerator (stage timers) + process wall | record `20261215T1926Z-ic-e2e-perf-loop-20261215`; `research/ic_e2e_perf_20261215/round11/` | v7 (counters identical) |
| 2026-12-17 | Engineering: eliminate the BinaryPoint round-trip in the cofactor-classes expansion. The pre-registered hypothesis (`batch_scalar_mul` dominates the cold `kic.mcd.classes` build) was falsified by a fine `KIC_TIMING` probe (reverted after): the batch is 17 % of the 1.385 ms cold build, while the expansion loop (755 µs) plus HashMap dedup (674 µs) are ≈ 54 % — the lever is the conversions, not per-op speed. `DerivedConstructions` gains a second cell `classes_fast: OnceLock<(u64, Arc<Vec<ArithFastPoint>>)>` beside `classes`, keyed by the same `classes_fingerprint`; `distinct_cofactor_classes` now delegates to a shared `_fast`/`_general` split (the fast expansion stores words via `entry(pack_fast(candidate)).or_insert(candidate)` — no `from_fast_point` per class, identical `pack_fast` keys and insertion sequence, so class order and the fixed-seed witness sampling are bit-exact); `m_can_decompose_uncached` branches on fast availability before fetching classes and consumes the cached words directly (no per-class `to_fast_point` lift), with `m == 1` becoming `contains(&None)` (Infinity ↔ None exact); the general path keeps the original cell and `m_can_decompose_slow` unchanged. Paired A/B, 15 n31-only rounds, `RAYON_NUM_THREADS=1`, taskset 4-15, baseline arm = the round-11 candidate (`research/ic_e2e_perf_20261215/round12/`): paired ic_whole cand/base median **0.874, 15/15 wins** (cand median 0.00455 s vs base 0.00519 s — ~0.64 ms saving, inside the 0.4–0.9 ms the conversion probe predicted), **crossover base 5/15 → cand 15/15**, 0 counter mismatches across 30 runs. Gate `runs/r12-gate-00` **PASS 3/3**: every pinned counter identical, 32/32 all rungs; the end-to-end crossover reads **1.39 on k0n31 — ρ parity reached** (0.08 frozen → 0.45 r7 → 0.59 r8 → 0.69 r9 → 0.71 r10 → 0.79 r11 → **1.39 r12**; ic_whole 0.00456 s against ρ 0.00636 s; confirmation draw `runs/r12-gate-01` reads 1.01, also yes), **27.05 on k0n41** and **42.02 on k0n53** (both yes; the fast path applies at n = 41 and n = 53 too, so all three rungs improved) | crossover numerator (stage timers) + process wall | record `20261215T1926Z-ic-e2e-perf-loop-20261215`; `research/ic_e2e_perf_20261215/round12/` | v7 (counters identical) |
| 2026-09-30 | **Measured:** does the IC lead over ρ grow with the rung? Base size swept per curve (ρ off), then 32 targets with ρ | L3 | K₀/2⁵³ (log₂ r ≈ 44, 30k points): IC 0.61 s, ρ 23.4 s, 38×; K₁/2⁵⁹ (≈ 45, 30k): 0.73 s, 21.1 s, 29×; K₀/2⁶¹ (≈ 48, 60k): 1.98 s, 64.9 s, 33×. At this scale IC grows about as fast as ρ; the ratio holds near 30–38× rather than widening | not frozen (a v7 rung is the owner's call) |
| 2026-09-30 | *Tried, dropped:* m = 6 sign pairing in the suffix recursion — leave the least suffix summand's sign open and pin its abscissa as the last summand of one m − k + 1 search instead of one m − k search per sign | L1 | n = 31, m = 6, 4 cores: 47.3 → 64.5 s a target (one pinned m = 4 search costs more than the two m = 3 searches it replaces); verdicts identical | not landed |

## 6. What the L1 ladder says (pdp-reference-v1)

Balanced cells (`m·ℓ ≈ n`), seconds per decided target, planted hits:

| cell | vars | Gröbner | SAT | meet in the middle | enumerate |
|:--|--:|:--|:--|:--|:--|
| n = 23, m = 2, ℓ = 11 | 22 | 10 ms, 8/8 | 1.5 s, 8/8 | 0.1 ms, 8/8 | 1.3 ms |
| n = 15, m = 3, ℓ = 5 | 30 | 35 ms, 8/8 | budget | < 0.1 ms | 0.9 ms |
| **n = 31, m = 3, ℓ = 10** | 61 | **3.7 s, 0/2 planted** (node budget) | budget | 0.1 ms, 2/2 | 0.9 s |
| n = 15, m = 4, ℓ = 4 | 46 | 69 ms, 4/4 | budget | < 0.1 ms | 2 ms |
| n = 15, m = 5, ℓ = 3 | 60 | 1.8 s, 1/1 | budget | 0.3 ms | 1.6 ms |
| n = 7, m = 6, ℓ = 1 | 34 | 14 ms, 4/4 | 2.3 ms | < 0.1 ms | < 0.1 ms |
| n = 31, m = 4 / 5 / 6 | 86 / 123 / 154 | not buildable (64-bit monomials) | — | 0.2 ms / 7 ms / 0.21 s | 55 ms / 0.75 s / — |
| n = 39, m = 3, ℓ = 13 | 78 | not buildable | — | 0.6 ms | — |

Reading it honestly:

1. On every cell the summation-polynomial + Gröbner oracle is **two to four
   orders of magnitude slower** than the exact meet-in-the-middle oracle
   the end-to-end pipeline already uses. The elimination kernel (A) moved
   a constant; it did not touch that gap.
2. At n = 31, m = 3 it is also **incomplete**: its splitting search
   exhausts 20,000 nodes (and 200,000, at 38 s a target) without finding
   decompositions that exist. The default split rule branches on the
   31-bit intermediate abscissa first. Guessing a summand instead and
   solving the m = 2 remainder is the obvious fix, and it would still cost
   about |F| × 5 ms ≈ 7 s a target, against 0.1 ms.
3. m ≥ 4 at n ≥ 31 could not even be written down until the monomials
   were widened (C). With `wide_groebner` it can: m = 4 at n = 31 decides
   a planted target in 241 s (75 s after the D row's branch order), m = 5 decides none in 400 s, and m = 6
   needs more than 128 unknowns. Meet in the middle answers the same
   cells in 0.2 ms, 7 ms and 0.21 s. Summand-first branching fixed the
   completeness failure; it did not change the verdict.

So the plan's order stands for the Gröbner track (C, then D.2 hybrid
guessing with summand-first splitting), with its success criterion stated
in advance: **a Gröbner cell counts as progress when it decides planted
targets that it previously missed, or when its seconds per target fall on
an unchanged cell; it counts as a crossover only when it beats the
meet-in-the-middle column on the same cell.** End-to-end work (E) proceeds
alongside it.

## 7. What raising the degree does (and does not do)

The degree experiment is the question behind "high degree of regularity"
asked directly, on a cell where the answer can be measured (n = 31,
m = 4, ℓ = 5, chained system of 80 unknowns). Prolonging each node's
system from its own degree (3) to degree 3 and 4 behaves the same way
at both degrees:

- **Near the leaves it is decisive.** Leaves fall from hundreds to one:
  once enough summands are fixed, the degree-3 matrix pins the rest down
  algebraically.
- **Above that it barely prunes.** Nodes fall only 1.2–1.7×, while each
  node's matrix grows from 93 × 7,378 to 4,728 × 24,527 (D = 3) and
  7,084 × 251,572 (D = 4). Net: 20× (D = 3) to 100× (D = 4) slower.

The search tree is the number of partial summand assignments that are
still consistent. For a first summand fixed, the chain's first link has
about 2|F| solutions (x₂, u₁), and no Macaulay degree below the system's
regularity can refute those, because they are real. So an algebraic
search like this one enumerates about |F|^(m−2) partial decompositions
before algebra finishes them. Exact meet in the middle does the same
enumeration with a table lookup in place of each finish. That is why the
Gröbner route trails it by orders of magnitude, and why neither faster
elimination nor higher degree has closed the gap.

Nor does a change of formulation escape it. With the summands as the
only unknowns (the symmetrised S_{m+1}), a first summand P₁ is
consistent exactly when R − P₁ decomposes into m − 1 base points; in a
balanced cell that holds for about m/|F| of the choices, so refuting the
rest early *is* solving an (m − 1)-point decomposition problem. Any
algebraic formulation enumerates about |F|^(m−2) partial decompositions
unless that smaller problem is cheap at low degree, which is what a
small degree of regularity would mean, and what the measurements here
(and the repository's FFD and solving-degree ladders) do not show. What
remains for the Gröbner route at m = 5, 6 is engineering: the constant
per node and the use of every core.

## 8. Algebraic PDP at n = 53

**Why the L1 ladder has no n = 53 rung.** The order of 2 modulo 53 is 52,
so `x^53 − 1 = (x + 1)·Φ` with `Φ` irreducible of degree 52. The only
Frobenius-stable subspaces of `F_{2^53}` then have dimension 0, 1, 52 or
53: there is no invariant factor base of useful size, which is also why
the icv1-f2m53-tm56619371-dac20a85 IC rungs use subgroup-orbit bases. The algebraic route at
n = 53 is therefore the classical Faugère–Perret–Petit–Renault /
Petit–Quisquater setting: `F_V = { P : x(P) ∈ V }` for a non-invariant
ℓ-dimensional `V ∋ 1`, with no Frobenius symmetry to fold.
`examples/pdp_n53_bench.rs` measures it over a frozen random `V` per ℓ
(`random_subspace_containing_one`, `plain_subspace_factor_base`).

**Measured (4 cores, s a target; planted targets are sums of m base
points, random ones `[k]G`; every answer verified in the group):**

| m | ℓ | \|F\| | unknowns | engine | planted | random (refutation) | enumeration, same cell |
|--:|--:|--:|--:|:--|:--|:--|:--|
| 2 | 10 | 1,017 | 20 | groebner | 2/2, ≤ 0.05 s | 2/2, 0.005 s | < 0.01 s |
| 2 | 14 | 16,437 | 28 | groebner | 2/2, ≤ 0.12 s | 2/2, 0.04 s (2^7 branches) | 0.06 s |
| 2 | 18 | 262,057 | 36 | groebner | 2/2, ≤ 0.9 s | 2/2, 2.1 s (2^13) | ≈ 0.01 s a lookup scan |
| 2 | 22 | 4,195,721 | 44 | groebner | 2/2, 2.5 / 25 s | 2/2, 80 s (2^18) | ≈ 0.2 s |
| 2 | 18 | 262,057 | 36 | wide | 2/2, 16–55 s | 2/2, 16 s | |
| 3 | 6 | 73 | 71 | wide | 2/2, ≤ 0.6 s | 2/2, 0.5 s | |
| 3 | 8 | 265 | 77 | wide | 2/2, ≈ 3 s | 2/2, 4 s | |
| 3 | 10 | 1,017 | 83 | wide | 2/2, ≈ 2 s | 2/2, 75 s (130 k nodes) | ≈ 0.02 s |
| 3 | 12 | 4,141 | 89 | wide | 2/2, 17 / 1,167 s (1.7 M nodes) | not run | ≈ 0.3 s |

So the Gröbner route **does decompose at n = 53** — m = 2 up to ℓ = 22
and m = 3 up to ℓ = 12, planted and (where run) random — but the balanced
cells, m·ℓ ≈ 53 (m = 2, ℓ ≈ 26; m = 3, ℓ ≈ 18), are out of reach, and
every cell is 10³–10⁴× slower than enumeration.

**Why, structurally.** With `e₁ = x₁ + x₂`, `e₂ = x₁x₂` and target
abscissa `x₃`, `S₃ = e₂² + x₃e₂ + x₃²e₁² + b`: F₂-linear in `(e₁, e₂)`,
and bilinear in the summand coordinates, since squaring is linear. An
m = 2 decomposition system is 53 bilinear equations in ℓ + ℓ unknowns.
Linear algebra closes a branch only once most of one side is fixed; the
measured refutation branching is ≈ 2^(1.4ℓ − 12.6) (2^7, 2^13, 2^18 at
ℓ = 14, 18, 22). That is below enumeration's 2^ℓ steps up to ℓ ≈ 31, so
the algebra does prune, but a node costs ≈ 0.3 ms against ≈ 40 ns an
enumeration step. Bilinear Macaulay matrices at higher bidegree reach
the needed rank only near `(ℓ/2, 1)`, whose column count is again of
order 2^ℓ. For m = 3, branching a summand leaves the m = 2 bilinear
problem, so the cost multiplies by ≈ |F| — the §7 argument, now at a
degree where no symmetry helps. Nothing measured here suggests a
first-fall or regularity degree small enough to change that; this
matches the published difficulties of the FPPR first-fall-degree
assumption.

**What would count as an advance here**, stated so it can be checked: a
formulation whose refutation cost per random target at a *balanced*
n = 53 cell is below the enumeration reference on the same host — not a
larger ℓ solved slower. None of the engines here is near that.
