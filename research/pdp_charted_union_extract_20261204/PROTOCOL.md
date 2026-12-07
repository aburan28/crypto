# Protocol: union-of-charts equality and the quotient dimension of the charted pair-lift systems (PDP-gate 2, phase 2)

Frozen 2026-12-04 before any code or data for this study. Workspace goal "PDP
admission gate", item PDP-gate 2 (`ecdlp-ic` subproblem
`solver.completeness.charted-complete-bounded`); tracking PR crypto#6777.
Builds on phase 1 (`research/pdp_charted_complete_20261204/`, run
`run-20261204T0134Z`, PR #6759 merged). Every result is `[pcc:unverified]`
until a validator replays it. Public toy / synthetic parameters only.

## Question

Phase 1 ran each chart of the one-sided signed pair lift (generic G with its
inverse, collision C, identity I) through `f4_tower` with no wall deadline and
only counted bounds, measured the solving degree `D(t)` and counted work, and
established, against an independent brute-force reference:

- **C1**: every exhaustive rational relation is a solution of its chart's
  system (reference ⊆ variety);
- **C2**: a chart F4 refutes has no rational relation;
- **C3**: every planted target's chart is consistent and found.

Phase 1 left two things for the item's full acceptance: the **union-of-charts
equality** (does the union of the three chart systems' solution sets equal the
exhaustive group-law signed relation set?) and whether the complete solution
set can be read out in **bounded** work (no enumeration of a set that grows
with the tower height `t`). Phase 2 asks:

1. **Completeness** (`Q-COMPL`): is every exhaustive relation recovered as a
   chart solution? (phase-1 C1 is the point-level witness of this direction.)
2. **Growth** (`Q-GROW`): how do the exhaustive relation count `N_ref(t)` and
   the chart systems' quotient dimension `D_quot(t)` grow with `t`? The
   quotient dimension `D_quot = dim_{F_p}(R / I)` of a chart's complete
   Gröbner basis is the number of solutions of that system over `F̄_p` counted
   with multiplicity; it upper-bounds the rational-solution count and is the
   size of the set a complete read-out must handle.
3. **Soundness, at the count level** (`Q-SND`): where `D_quot` is a clean
   small multiple of `N_ref`, there is no room for a closure solution beyond
   the genuine relations and their intrinsic sign/auxiliary multiplicity; a
   larger `D_quot` is reported as slack (closure-only or non-rational
   solutions, or higher multiplicity) to be resolved by point-level extraction.

### Hypotheses (stated before data)

- **H-bounded**: `D_quot(t)` is bounded on a ladder (then the complete
  solution set, and a complete read-out, can be `p^{o(1)}`-compatible, and
  point-level extraction is the remaining acceptance piece).
- **H-grow** (the decomposition's kill): `N_ref(t)` or `D_quot(t)` grows with
  `t` (then a complete charted solver that recovers the full union
  necessarily enumerates a set that grows with `t`; the "complete per attempt"
  reading of the acceptance is `2^{Θ(t)} = p^{Θ(1)}`). From the group law the
  balanced `m`-fold relation count per target is predicted to be of order
  `(2·|V|)^{m-1} / r = 2^{(m-1)(t+1)} / r`, so `N_ref(t)` is predicted to grow
  for `m = 3, 4`; no prediction is made for whether the `D_quot` slack over
  `N_ref` itself grows with `t`.

What would change the reading: `D_quot` constant over the last three completed
`t` of an `m = 3` or `m = 4` G ladder supports H-bounded; `N_ref` or `D_quot`
rising with `t` on such a ladder is H-grow. This reading is reported *per
cost model*: that the full relation set grows is a property of index calculus
(many relations per target), so the kill is recorded for the "recover the
whole union per attempt" reading, and the amortized / first-relation cost is
named as the reframing for a successor item, not measured here.

## Systems, fixtures, cells, targets and order

Identical to phase 1 (`research/pdp_charted_complete_20261204/PROTOCOL.md`,
sections "Systems", "Cells, targets and order"), and the chart systems are
built by the **same frozen constructor** (phase-1
`native_ladder.rs::chart_system`, re-exported, not re-derived). Fixtures:
p = 769 (a = 2, b = 5, r = 751) and p = 12289 (a = 2, b = 28, r = 12373),
base `V = μ_{2^t}` (g = 1), generator = first x with y ≠ 0, order recounted.
Cells: m = 2 at p = 12289, t = 2..10, charts G, C; m = 3 at p ∈ {769, 12289},
t = 2..7, charts G, C, I; m = 4 at p ∈ {769, 12289}, t = 2..5, charts G, C, I.
Targets per cell: Q = k·G for k = 1..8 and the planted targets, as phase 1.
No random streams; seed manifest empty (`isogeny-labs/experiment-seeds/v1`).

## Instruments

1. **Quotient dimension** `D_quot`. A public accessor
   `TowerF4Report::quotient_dimension(ring, bound)` (and the free function it
   delegates to) returns the number of standard monomials of
   `R / (active leading monomials)` by the engine's existing, tested
   `staircase_at_most`, or `None` when it exceeds `bound` or the ideal is not
   zero-dimensional. Only a thin public wrapper is added; the counting logic
   is not reimplemented. `D_quot` is read only for a **complete, consistent**
   run (not inconsistent, `!oversize`, `!timed_out`, `pairs_above_bound == 0`).
   Bound `B_dim = 2^20`; a complete consistent run whose staircase exceeds
   `B_dim` is recorded as `dim_oversize` (that cell's `D_quot` is a lower bound
   and the growth reading uses the bound).

2. **Exhaustive relation set** `N_ref`. The phase-1 independent brute force
   (`check.rs::brute`, reused verbatim): every ordered signed `m`-tuple of base
   points with `P1 + … + Pm = Q`, assigned to its chart by `(P1, U = P1+P2)`.

3. **F4 run**. The phase-1 harness per chart and target, one complete
   `f4_tower` call, same bounds: degree cap 32, `max_nnz = 4·10^8`,
   `max_dense = 8·10^8`, no deadline; per process 7 GiB (`prlimit`), one CPU
   (`taskset`), 3600 s wall; stop rule and two-slot scheduling as phase 1.

## Observables

Per (p, m, t, chart, target), for every F4 call: inconsistent, complete,
`solving_degree_max` (D), `D_quot` (or `dim_oversize` / `not_zero_dim` /
`not_read` when inconsistent or censored), `muladds`, stop flags; and the
exhaustive relation count `N_ref` for that chart (= phase-1 `relations_<k>`).
Per cell: the max D and max `D_quot` over the cell's complete consistent runs,
`N_ref` summed and per chart, and the counted work.

## Controls and checks (independent native checker)

- **P1 completeness (= phase-1 C1, re-checked here)**: every exhaustive relation,
  written as its chart point (tower values `Y_{i,j} = (x_i/g)^{2^j}`, selector,
  free values from the points), makes every equation of its chart's system
  vanish (`TowerRing::eval`). Any failure stops the ladder's reading.
- **P2 refutation soundness (= phase-1 C2)**: a chart F4 refutes has `N_ref = 0`.
- **P3 dimension floor**: for a complete consistent run with `D_quot` read,
  `D_quot ≥ N_ref` (the rational relations are solutions, phase-1 C1, so the
  closure count with multiplicity is at least the rational count). A violation
  stops the ladder's reading.
- **P4 planted**: every planted target's chart is consistent, `N_ref ≥ 1`, and
  `D_quot ≥ 1`.
- **P5 staircase cross-check**: on a sample of complete consistent runs, the
  public `quotient_dimension` accessor agrees with an independent
  recomputation of the standard-monomial count from the basis's public leading
  monomials (`lm`, `mask_of`, `free_of`, `degree_of`) under the tower
  reduction. Any disagreement stops the reading.

Reported, not a failure (as phase 1): a chart F4 calls consistent with
`N_ref = 0` (closure-only or non-rational solutions); and `D_quot > N_ref`
(slack: sign/auxiliary multiplicity, higher multiplicity, or closure-only
solutions) — the slack is reported per cell for a later point-level extractor.

## Readings and decision rules

- `N_ref(t)` per (p, m, chart): the exhaustive relation count; its growth is
  read directly (τ̂_ref = least-squares slope of `log2 N_ref` against `t`).
- `D_quot(t)` per (p, m, chart): the max quotient dimension over the cell's
  complete consistent runs; growth τ̂_dim likewise.
- **Completeness verdict** `Q-COMPL`: PASS on a cell iff P1 holds for every
  target there (every relation is a chart solution). This is the direction the
  acceptance calls "union ⊇ reference".
- **Growth / kill verdict** `Q-GROW`: on an `m = 3` or `m = 4` G (or union)
  ladder, if `N_ref(t)` rises at every step over at least four consecutive
  completed `t`, or `D_quot(t)` does, record **H-grow** — a complete charted
  solver recovering the whole union enumerates a set growing with `t` (the
  decomposition's kill for the "complete per attempt" reading), with the
  amortized-cost reframing named. If `D_quot` is constant on the last three
  completed `t`, record **H-bounded**. Otherwise inconclusive at the sizes
  reached.
- **Soundness verdict** `Q-SND`: on a cell, if `D_quot == N_ref` for every
  complete consistent target (so the variety is rational, radical and has no
  spurious solution, given P1), record union equality **by count** for that
  cell; else report the slack `D_quot − N_ref` and leave point-level soundness
  (no spurious *rational* solution) to a successor extractor. A point-level
  extraction from the f4 basis is explicitly **out of scope** for this phase
  and is named as the remaining acceptance piece.
- Against the cost model (m = 4 needs per-attempt exponent τ < 1): τ̂_ref and
  τ̂_dim are reported as the distance, not as a pass or fail; constants
  dominate at these sizes.

## Bounds (stated before running)

F4: degree cap 32, `max_nnz = 4·10^8`, `max_dense = 8·10^8`, no deadline. Per
process: one CPU, 7 GiB address space, 3600 s wall. Quotient-dimension bound
`B_dim = 2^20`. Whole run: at most 10 h; ladders not reached are reported as
not run. A kill by `prlimit`/`timeout` or a `dim_oversize` is a resource/count
limit, never a decision.

## Non-claims

No point-level extraction of the f4 variety, no relation-rate, rank, p^{o(1)}
statement or Pollard-rho comparison. `N_ref` and `D_quot` are exact counts on
public toy curves; this is a local deterministic development check, not an
isolab benchmark; no benchmark or leaderboard row (the validation gate needs a
replay certificate, a validator report and a matched rho reference). Wall and
RSS are diagnostics. Union equality is established only *by count* and only on
cells where `D_quot == N_ref`; point-level soundness is named as open.

Sources checked: `research/pdp_charted_complete_20261204/{PROTOCOL,RESULTS}.md`
and its `check.rs`/`native_ladder.rs`; `research/pdp_signed_pairlift_20261129/`;
`src/cryptanalysis/f4_fp_tower.rs` (`staircase_at_most`, `TowerF4Report`);
`src/cryptanalysis/ic_framework/pkm_semaev.rs` (the descent vs grid read-out,
the successor extractor's home). research-kb: unavailable in this session
(`scripts/research-kb`: no executable; no MCP tool). Lessons read:
`tools/lessons.py brief --scope controlled-experiment`.
