# Protocol: diagnosis of the D2S n = 60 and D2 n = 54 jumps

Study `bdj-20261203/v1`. Seed policy `isogeny-labs/experiment-seeds/v1`.
Status `[pcc:unverified]`, L0, one shared 4-vCPU / 15 GB cloud container,
`CARGO_BUILD_JOBS=3`, kill on OOM (`prlimit --as`). **Single target only**
(owner instruction): every record is one cold solve, or the relation phase of
one cold solve, of one public `Q`; nothing is amortised across targets.

Builds on crypto PRs #5253, #5261, #5290, #5291 and #5301 (all merged on
`main`). Their modules are included unchanged by `#[path]`
(`harness/src/main.rs` header). New code: `harness/src/main.rs` (census
drivers, small-base orderings, `run_d2s_base`) and `harness/src/analysis.rs`.

## Part A — census (frozen before any census data)

### Question

Why does arm D2S (#5301) at n = 60 have mean combined-row weight 21.4 and
mean cycle length 21.6 (7.1 and 5.4 at n = 57, 8.3 and 6.5 predicted by the
uniform-class simulation), with 2.0× the predicted full rows and 0.83× the
predicted 1LP edges? Why does arm D2 (#5291) at n = 54 have yield weight
81 (14 at n = 51)?

### Instruments

1. **D2S census** (`bdj_harness census`). For each frozen #5301 case
   (n = 54, 57, 60: 2 curves × 2 targets; curves `curve|n|ci`, targets
   `target|n|ci|ti`, A1 stream `icstream-a1|n|ci|ti`, unchanged), the
   unchanged relation phase (#5261 oracle, #5253 `resolve`) is run once and
   every resolved row is fed to one `BfsLp` (#5301's `bfs.rs`, unchanged) per
   small-base ordering. Each ordering relabels the classes `1..F` (T stays
   column 0) and takes labels `1..fs` as the small base, `fs` from the frozen
   rule of the family. Each lane stops at the first #5290 checkpoint
   (`0.70·fs`, step `⌈fs/256⌉`) whose 2-core excess is ≥ 1, the point where
   D2S calls the LA (1.0 LA calls per solve at n ≥ 48 in #5301). No LA runs.
   Orderings:
   - `first`: identity, as run in #5291 / #5301 (the first fs classes in the
     #5253 enumeration, i.e. by span index over `gen::subfield_basis`).
   - `hash`: ascending keyed SHA-256 `bdj-fbsub|n|ci|<x as 0x-hex>`
     (`seeds::derive`), a seeded random subset of the same size.
   - `rsub`: ascending span coordinates after a random invertible F₂-linear
     map (rows from `Sm64` keyed `bdj-rsub|n|ci`): a random F₂-subspace
     prefix with the same staircase shape as `first`.
   - `hisub`: ascending bit-reversed span index: the span of the *last*
     basis vectors, a different explicit subspace.
   Families: `D2S` (β = 0.5, θ = 99.589) at n = 54, 57, 60; `D2S23`
   (β = 2/3, θ = 17.616) at n = 57, 60. At n ≤ 57 an uncounted `LpGraph`
   (re-rooting forest) shadows the `first` lane.
   Recorded per lane: rows by number of large primes, stop point, the BFS
   build census (same keys as #5301's `graph` object), the membership
   histogram of rows (number of columns × number of small columns) with the
   Binomial(3, ρ) reference, percolation statistics of the large-prime graph
   (components, largest and SV components, mean 2LP degree), and per case the
   occupancy of all classes over the stream (variance/mean against Poisson).
2. **D2 census** (`bdj_harness d2census`). For each #5291 D2 case at
   n = 51 (4) and 54 (2), the same relation phase for exactly the record's
   number of targets, fed to `LpGraph` (re-rooting forest, as run) and to
   `BfsLp` (one BFS build at the end), for `first` and `hash` orderings.
3. **Geometry** (`bdj_harness geom`, deterministic): for curves 0 and 1 of
   n = 45..60 and the rules of D2S, D2S23 and D2, the span dimension of the
   first-fs set, the largest clean subspace it contains, the fill of the next
   coset and its density in its span.
4. **Uniform simulation**: #5301's `data/predict.jsonl` and
   `data/predict23.jsonl` records, reused unchanged (same `BfsLp`, stopping
   rule and LA on uniform random classes).

### Positive controls (must hold before anything is interpreted)

- Lane `first` of every D2S/D2S23 census case reproduces #5301's record
  bitwise: `targets`, `relations` and every key of `graph`.
- `LpGraph` in the D2 census reproduces #5291's record bitwise: `relations`
  and `graph` keys `rows, full, one_lp, two_lp, discarded_3lp, yields_cycle,
  yields_join, groundings, tree_edges, vertices_touched, reduce_steps,
  max_reduce_steps, reroot_steps, yield_weight_mean, yield_weight_max,
  components, grounded_components, components_with_sv`.
- Engineering check before the freeze (not evaluation data): n = 48, ci = 0,
  ti = 0, lane `first` equal to #5301's record (targets 201202, relations
  33076, full 5576, 1LP 13476, 2LP 10928, depth 6, weight 4.2605).

### Hypotheses and predictions (written before the census)

- **C1 (16-bit implementation bug).** Already disfavoured before the census:
  the code audit finds no 16-bit type, mask or table in any included module
  (data/audit_16bit.txt), and #5301's D2S23 at n = 57 has fs = 72k > 2¹⁶
  with weight 6.0 matching its simulation (6.0). Prediction: lane `first`
  reproduces every record; no lane shows a discontinuity tied to 2¹⁶.
- **C2 (small base = structured prefix of the enumeration).** If the excess
  of full rows comes from the first-fs set being (close to) an F₂-subspace,
  then at n = 60 lane `hash` has full rows within ±10% of the Binomial(3, ρ)
  reference and weight within ±20% of the simulation (8.3), while `first`
  keeps ≈ 2× full rows and weight ≈ 20. If any subspace does it, `rsub` and
  `hisub` also show the excess; if only the enumeration's own low-degree
  subspace does, they do not. If `hash` also shows the excess, C2 is
  refuted and the cause lies in the relations themselves.
- **C3 (percolation).** The simulation already includes the uniform graph's
  percolation. Prediction: at the stop point, mean 2LP degree and the giant
  fraction of lane `hash` at n = 60 are within 10% of what the same lane
  shows at n = 57 scaled by the simulation; the deviation of `first`, if
  any, comes with a different membership histogram, not just a different
  graph density.
- **C4 (Jump B forest).** On identical D2 relations at n = 54, `BfsLp`
  gives mean yield weight ≤ 15 against `LpGraph`'s 68 / 94 (records), so the
  re-rooting forest is the cause of Jump B; at n = 51 the two differ less.
  If `BfsLp` on D2's relations is also heavy (> 30), Jump B is not the
  forest but D2's small base (fs = 4F^{2/3}, fs/F = 0.079).
- **C5 (per curve / case).** The jump is in all four n = 60 cases (it is in
  #5301's records: weight 19.6–25.3), so it is not one curve.

Decision rule: C2 is **confirmed** for Jump A if `hash` at n = 60 is within
the C2 bands while `first` reproduces the record; then Part B (cold solves
with the `hash` base) is frozen and run. Otherwise Part B is not run and the
cause is reported as unresolved with the census evidence.

### Resources

Census processes: 3 threads, `prlimit --as 12 GiB`, wall budget 4 h per
process. A killed process is a resource-limit record, never a negative result.

## Part B — cold solves (frozen later, before any solve data)

Written only if Part A's decision rule confirms a cause.

### Part A outcome (recorded before Part B is frozen)

D2S census, all 12 cases: lane `first` equals #5301's record bitwise
(targets, relations, fs and the whole `graph` object) on 12/12. At n = 60,
lane `hash`: full rows 1.002–1.029 × the Binomial(3, ρ) reference, mean
row weight 8.27–8.30 (simulation 8.29); lane `first`: 1.97–2.02 × and
19.6–25.3. `rsub` and `hisub` behave like `hash`. The decision rule is met:
C2 is confirmed for Jump A, in its narrow form (the enumeration's own
prefix, not any F₂-subspace). D2S23 and D2 census still running at this
freeze; they do not enter Part B.

**Amendment A1 (post hoc, labelled as such).** Mechanism analysis added after
the n = 60 census: `bdj_harness classes` computes for every factor-base
class its 2-part component in E(F) ≅ Z/h × Z/ℓ from `[ℓ]P` (with the
halving criterion `Tr(x) = Tr(a)` as an independent check of 2E
membership) and the class mix of every small base, plus the predicted
full / 1LP factors of the model "P1, P2 uniform, P3's 2-part component
forced by `P1 + P2 + P3 = R ∈ ⟨G⟩`". Deterministic; no seeds beyond the
orderings above. It was not preregistered.

## Part B — cold D2S solves with the keyed-hash small base (frozen before any solve data)

`bdj_harness solve protocol.json data/runs_solve.jsonl 3` (`run.sh solve`),
`run_d2s_base`: #5301's `run_d2s` verbatim except that the factor base is
relabelled by the ordering right after it is built; the ordering work is
charged one `h` per class in phase `fb`.

- **Arm D2SH**: D2S rule (β = 0.5, θ = 99.589), ordering `hash`, LA stream
  `la-bdj|n|ci|ti|D2SH`, relation stream `icstream-a1|n|ci|ti` (unchanged).
  Rungs n = 60, 57, 54 (in that order), #5301's 4 cases each.
- **Arm D2Sfirst (control)**: ordering `first`, #5301's LA stream
  `la-d2s|n|ci|ti|D2S`, n = 48 (4 cases): must equal #5301's D2S records in
  every field except wall times.
- **Checks** (every solve): `[d]G = Q` inside the counted solve, `d = d_true`
  by the evaluator; every row of every LA call group-law checked (uncounted);
  uncounted `LpGraph` shadow yield-count identity at n ≤ 57; replay of
  n = 57, ci = 0, ti = 0, D2SH from the frozen manifest (`run.sh replay`),
  identical but wall times.
- **References, unchanged**: D2S (#5301 `data/runs_d2s.jsonl`, same cases);
  rho 16 seeds per case: n = 57, 60 #5301 `data/runs_rho.jsonl` (W = 256),
  n = 54 #5290 `data/runs_rho_new.jsonl` (W = 64), as #5301 used them.
- **Statistics** (`bdj_harness analyze`): per-case D2SH / mean rho and
  D2SH / D2S; per-rung geometric means; 95% hierarchical bootstrap (curves,
  targets, rho seeds) B = 10000 for s = 1, u = 1 and 2000 for the other band
  points (u ∈ {0, 0.1, 1}, s ∈ {1, 0.25}); key `boot|bdj|<label>`.
- **Resources**: 3 threads, `prlimit --as 12 GiB`, wall budget 8 h; a
  killed process is a resource-limit record, never a negative result.

### Predictions (written before any solve data)

- **P1 (exactness)**: every D2SH and D2Sfirst log correct and verified; 0
  LA-row failures; 0 shadow mismatches; D2Sfirst equal to #5301 at n = 48.
- **P2 (n = 60)**: D2SH census as in Part A (row weight 7.5–9.5, cycle mean
  5.5–8, BFS depth ≤ 25); LA/fs² in [15, 28]; D2SH/D2S in [0.45, 0.70];
  D2SH/rho in [25, 45] (point about 35). No parity.
- **P3 (n = 54, 57)**: no alignment there (class model factor 1.00), so
  D2SH/D2S in [0.85, 1.15] and D2SH/rho within the #5301 D2S/rho CI or
  overlapping it (27.5 [23.5, 33.0] at 54; 26.1 [23.1, 30.0] at 57).
- **P4 (slope)**: with D2SH at n = 60 the n = 54 → 60 cost growth per rung
  is within 1.6× of rho's, instead of #5301's 2.4× jump at n = 57 → 60.
