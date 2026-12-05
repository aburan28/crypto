# Protocol: charted signed pair-lift systems under complete, count-bounded F4 (PDP-gate 2, phase 1)

Frozen 2026-12-04 before any code or data for this study. Workspace goal "PDP
admission gate", item PDP-gate 2 (`ecdlp-ic` subproblem
`solver.completeness.charted-complete-bounded`); tracking PR crypto#6730.
Every result is `[pcc:unverified]` until a validator replays it.

## Question

`research/pdp_signed_pairlift_20261129/RESULTS.md` gave exact charts for the
one-sided signed-ordinate lift of a leaf pair and said a solver must treat the
generic chart (with an inverse), the collision chart and the identity chart as
separate systems. PDP-gate 1 (`research/pdp_implicit_base_cold_20261203`)
removed the Θ(p^(1/4)) base build from the cold attempt; the solver is now the
binding stage, and its censoring is wall-time based (250 ms), so a censored
attempt is neither complete nor replayable. Draft crypto#6722 measured the
product-auxiliary pair lift (`pair_lift=1`, `uuqq`) at p = 12289, m = 4:
complete at t = 3 with 1.11·10^10 F4 multiply-adds and 8.49·10^6 matrix
nonzeros, and at t = 4 a step planning 6.10·10^8 dense entries.

Phase 1 asks: when each chart of the signed lift is run through F4 with no wall
deadline, only count-based bounds, how do the solving degree D and the counted
work grow with the tower height t (|V| = 2^t = B)?

- H1: D(t) is bounded on the ladder (then per-attempt work can be
  p^(o(1))-compatible, and phase 2, solution extraction and union equality,
  follows).
- H2: D(t) grows at least linearly in t (then complete per-attempt work is
  2^(Θ(t)) = p^(Θ(1)); the decomposition's kill criterion).

What would change the reading: D constant over at least the last three
completed t values of a ladder supports H1; D rising by at least one at every
step of a ladder of at least four completed t values is H2 (kill).

## Systems (one F4 call per chart and target)

Curve `y² = f(x) = x³ + ax + b` over F_p; base `V = g·μ_(2^t)` with g = 1;
leaf i has tower block `Y_(i,0..t−1)`, `Y_(i,j)² = Y_(i,j+1)`,
`Y_(i,t−1)² = 1`, `x_i = g·Y_(i,0)`; a projective selector `z` has `z² = z`.
Free variables are ring variables of `f4_tower` (at most `MAX_FREE = 5`).
Target `Q = (x_Q, y_Q)` is a constant. The lifted pair is `(P1, P2)` with
`U = P1 + P2`; charts partition the relations by U:

- **G (generic)**: U finite and `U ≠ ±P1`. Unknowns `u, v` (U), `y` (ordinate
  of P1), `h`: `v² = f(u)`, `y² = f(x1)`, `(u − x1)²(x2 + u + x1) = (v + y)²`,
  `h(u − x1) = 1`.
- **C (collision)**: `U = −P1`, `P2 = −2P1`: `u = x1` and
  `4f(x1)·x2 = (3x1² + a)² − 8x1·f(x1)` (no ordinate; `f(x1) = 0` makes the
  equation inconsistent on a nonsingular curve, matching `P2 = O`).
- **I (identity)**: `U = O`, `P2 = −P1`: `x2 = x1`.

`U = P1` would need `P2 = O` and is not a relation. The rest of the system:

- m = 2: U = Q, so `u = x_Q`, `v = y_Q` are constants (G: free `y, h`; C:
  `x1 = x_Q` and the doubling equation; I does not occur since Q ≠ O).
- m = 3: terminal `S3(u, x3, x_Q) = 0` (G: free `u, v, y, h`; C: `S3(x1, x3,
  x_Q) = 0`; I: `x3 = x_Q`).
- m = 4 (balanced): pair (P3, P4) to `W = (w : z)` by the bihomogenised
  `S3((x3:1), (x4:1), (w:z)) = 0`, normalisation `(1 − z)(w − 1) = 0`, and
  terminal `S3((u:1), (w:z), (x_Q:1)) = 0` (G: free `u, v, y, h, w`, five, the
  engine maximum; C: `u = x1`, free `w`; I: `x2 = x1` and `S3(x3, x4, x_Q) = 0`).

## Cells, targets and order

Fixtures: the PDP-gate 1 curves (p = 769: a = 2, b = 5, r = 751; p = 12289:
a = 2, b = 28, r = 12373; prime order, order recounted, generator = first
point with y ≠ 0).

- m = 2: p = 12289, t = 2..10; charts G, C.
- m = 3: p ∈ {769, 12289}, t = 2..7; charts G, C, I.
- m = 4: p ∈ {769, 12289}, t = 2..5; charts G, C, I.

Targets per (p, t, m): `Q = k·G` for k = 1..8, and planted targets built from
base points in V order (first points with a rational ordinate, the smaller
ordinate first), one per chart where the chart can hold a relation: G-planted
from four (m = 4), three or two distinct base points; I-planted with
`P2 = −P1`; C-planted only when some base point has `x(2P) ∈ V` (a
selection-only pass decides this before the run and the absence is reported).
No random streams; seed manifest empty (`isogeny-labs/experiment-seeds/v1`).

V is enumerated in ascending residue order in [0, p); the generator is the
first point x = 0, 1, … with y ≠ 0, its ordinate the root `PrimeCurve::sqrt`
returns (the fixture code of PDP-gate 1, order recounted and recorded per run).

Order: each (p, m, chart) ladder runs in increasing t; inside a cell the
planted targets run first, then k = 1..8. Stop rule, fixed now: once a target
ends `oversize`, with pairs left above the degree cap, or killed for memory or
time, the remaining targets of that cell and every higher t of that ladder are
not run and are recorded as stopped. Ladders are independent and run two at a
time.

## Bounds (stated before running)

`TowerF4Options::new(32)` (degree cap D ≤ 32), `max_nnz = 4·10^8` matrix
nonzeros, `max_dense = 8·10^8` reduced-block entries (4 bytes each), no
deadline (no wall-time censoring inside F4), `full_rank_exit` default. Per
process: one CPU (`taskset`), address space 7 GiB (`prlimit`), so that two
processes fit the 15 GB host, wall limit 3600 s; a kill by either is a
resource limit, never a decision. Whole run: at most 10 h wall; ladders not
reached by then are reported as not run. A run is **complete** when it ends inconsistent or with no
pairs left (`!oversize && !timed_out && pairs_above_bound == 0`).

## Observables

Per F4 call: inconsistent, complete, `solving_degree_max` (D),
`degree_reached`, `last_productive_degree`, `muladds` (the work unit),
`max_rows`, `max_cols`, `max_nnz`, `max_dense_entries`, `steps`, stop flags;
wall and peak RSS as diagnostics only. Per target and chart: the exhaustive
rational relation count (below) and whether F4 called the chart consistent.

Exhaustive reference (native, independent of F4): every signed tuple of
rational base points with `P1 + … + Pm = Q`, assigned to its chart by U
(m = 4 by meet-in-the-middle on `P1 + P2` and `Q − P3 − P4`).

## Controls and checks

- **C1 formulation**: every reference relation, written as a chart point
  (tower values `Y_(i,j) = (x_i/g)^(2^j)`, selector, free values from the
  points), makes every equation of its chart's system vanish (`TowerRing::eval`).
- **C2 decision soundness**: a chart F4 refutes has no reference relation.
- **C3 positive controls**: every planted target has a reference relation in
  its chart and F4 does not refute that chart.
- Reported, not a failure: charts F4 calls consistent with no rational
  relation (solutions over F̄_p only, or rational abscissae of non-rational
  points).

Any C1–C3 exception stops the reading of the ladder it belongs to.

## Readings and decision rules

- D(t) per (p, m, chart): the largest D over the targets' complete runs.
- Work: log2 of the largest `muladds` over targets, and τ̂, the least-squares
  slope of that against t (log2 B = t, so τ̂ is the work exponent in B).
- **Kill (H2)**: for chart G at m = 4 or m = 3, on some p, a ladder of at least
  four consecutive completed t values with D(t+1) ≥ D(t) + 1 at every step.
- **Continue (H1)**: D constant on the last three completed t values of the
  m = 4 or m = 3 G ladder; phase 2 (solution extraction, union equality with
  the reference, the decomposition's acceptance) is then frozen separately.
- Otherwise inconclusive at the sizes reached; the largest completed t per
  ladder and the first censored one are reported.
- Against the cost model (m = 4 needs per-attempt exponent τ < 1): τ̂ is
  reported as the distance, not as a pass or fail, since constants dominate at
  t ≤ 5.

Phase 1 cannot meet the decomposition's acceptance on its own (that needs the
union equality of phase 2). If m = 4 at t = 4 or 5 exceeds this host (15 GB,
4 CPU), it is recorded as a resource limit; the ≥ 64 GB isolab-eks route needs
an AWS identity this session does not have.

## Predictions (stated before data)

From crypto#6722's growth (t = 3 complete, t = 4 oversize on the
product-auxiliary system), the m = 4 G ladder is predicted to stop at t = 4
on this host; the m = 2 G ladder is predicted to complete further. No
prediction is made for the sign of D's growth.

## Non-claims

No relation rate, rank, extraction, p^(o(1)) or Pollard-rho comparison. Local
deterministic counts on public toy curves (a local development check, not an
isolab benchmark). Wall and RSS are diagnostics.

Sources checked: `research/pdp_signed_pairlift_20261129/RESULTS.md`,
`research/pdp_implicit_base_cold_20261203/RESULTS.md`,
`research/projective_balanced_f4_20261129/RESULTS.md`, crypto#6722
(`research/pdp_f4_progress_20261203/RESULTS.md`); Petit–Kosters–Messeng PKC
2016 §§2–3. research-kb: unavailable (`scripts/research-kb`: "no executable
found"; no MCP tool in this session). Lessons read:
`tools/lessons.py brief --scope controlled-experiment` (L-c53b34f2a6ce:
nonempty known-answer controls).
