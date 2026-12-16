# PROTOCOL — correlated target streams and the relation matrix (SUBEXP-3)

Frozen 2026-12-14T02:3xZ, before any measurement of the matrix statistics. Seeds: `SEEDS.json` (policy
`isogeny-labs/experiment-seeds/v1`). Every number produced under this protocol carries `[pcc:unverified]`.
No `PCC-*` claim is minted and no coordinate-input evaluator is built (AGENTS.md "Coordinate-Input Gate").

## Question
Does generating index-calculus relations from a *correlated* target stream (arithmetic progression, doubling
chain, smallest-x points) change the structure of the relation matrix (2-core, Markowitz elimination cost,
spectrum, co-occurrence spectral gap) relative to iid targets and a matched Erdős–Rényi random matrix? This is
the toy test named by SUBEXP-3 (`research/ecdlp_subexp_ideas_20261110`, heatmap `unexamined`).

## Hypothesis (H0, the prediction) and falsifier
- **H0 (closure):** every correlated schedule is statistically indistinguishable from `iid` and from `ER_null`
  on every statistic below (|d| < 3, typically < 1).
- **Falsifier (a lead):** for the same `m`, the same schedule and the same statistic in {`core_rows`,
  `sge_muls`}, the standardized difference `|d| >= 3` against BOTH `iid` and `ER_null` with the same sign at
  **two or more** field sizes `p`. Then the result is reported as an open lead with the next test, not a closure.
- `d = (mean_a − mean_b)/sqrt((sd_a² + sd_b²)/2)` (n−1 sds, 10 seeds per arm). For the seed-invariant `low_x`
  arm (single value) `d = (x − mean_b)/sd_b`. A zero pooled sd with a nonzero difference is flagged `degenerate`
  and counts as a hit.
- **Instrument power (must hold for a closure to mean anything):** three planted matrices must separate from
  BOTH `iid` and `ER_null` by `|d| >= 3` on a predeclared statistic: `planted_block` → `fiedler_gap`;
  `planted_star` → `sigma1` and `deg_disp`; `planted_pendant` → `core_rows`. If any fails at any cell the
  decision is `inconclusive (instrument lacks power)`.
- **Calibration:** `iid_AA` (an independent iid panel from `root_aa`) vs `iid` is the A/A control; the count of
  A/A comparisons with |d| ≥ 1, 2, 3 is the false-positive baseline against which the correlated schedules'
  counts are read.

## Instances (public synthetic toy curves, ordinary, `j ≠ 0, 1728`)
`y² = x³ + 3x + b`, smallest `b ≥ 1` with prime order `n ≠ p`; generator = smallest `x ≥ 1` with a nonzero
point (smaller-y root). Frozen in `SEEDS.json` (verified by the binary before running):

| p | bits | b | n |
|---|------|---|---|
| 16381 | 14 | 12 | 16493 |
| 65537 | 16 | 73 | 65983 |
| 262147 | 18 | 16 | 262027 |
| 1048573 | 20 | 20 | 1046993 |

No NIST-size curve, no wallet or third-party key; sizes ≤ 20 bits only (the 24-bit rung is not run: the
matrices are tiny, the limiting object is the curve search, and the brief makes 24 bits conditional on < 10 min,
which this protocol does not attempt).

## Relation matrix
- **Factor base** `B`: the first `n_cols` points with `x = 1, 2, …` that have a nonzero smaller-y root (an
  x-interval of positive-y points; `n_cols = 160/260/420/700` for `m = 2`, `80/110/140/220` for `m = 3`, one per
  `p` in increasing order).
- **Rows:** for a target `R`, a row records `R = ±P_{i_1} ± … ± P_{i_m}` with distinct factor-base columns and
  coefficients `±1`, first nonzero coefficient normalized to `+1`, rows deduplicated. The per-target column of the
  full IC system is **dropped** (each target contributes a private column, so the matrix studied is the
  factor-base projection; this is the object SUBEXP-3 asks about, and it is NOT a solvable linear system for a
  discrete log). `target_rows = ceil(1.25 n_cols)`. All decompositions of each target are harvested.
  For `m = 3` the pair map `x(±P_i ± P_j)` is built once (setup).
- **Probe cap:** 400 000 targets; a shortfall in rows is recorded (`shortfall_matrices`), never hidden.
- **Schedules** (same curve, factor base and seed stream for all curve arms):
  `iid` (`R = [k]G`, `k` uniform); `ap_chain` (`R_{j+1} = R_j + T`, `T = [t]G`, start `[s]G`); `doubling`
  (`R_{j+1} = 2R_j`, restart from a fresh `[k]G` on identity); `low_x` (points with `x` just above the factor
  base, ascending — deterministic); `ER_null` (uniform distinct columns, same `(rows, cols, weight)`, random
  signs); `iid_AA` (A/A, root_aa); planted controls `planted_block`, `planted_star`, `planted_pendant`
  (same `(rows, cols, weight)`; definitions in `src/rows.rs`).

## Statistics per matrix
`core_rows`, `core_cols` (2-core after peeling columns of degree ≤ 1 with their rows); `rank` over `F_n` and
`sge_muls`, `peak_nnz` from exact Markowitz structured Gaussian elimination over `F_n` (pivot = argmin
`(row_len−1)(col_deg−1)` over nonzero entries of unused rows, ties → smallest (row, column); `sge_muls` = total
multiply-subtract updates = Σ over eliminated rows of pivot-row length); `sigma1`, `sigma2` (top-2 singular values
of `M`, power iteration on `MᵀM`, 200 iterations, deflated); `deg_disp` (variance/mean of rows-per-column over all
`n_cols`); `fiedler_gap` (1 − μ₂ of `D^{-1/2} A D^{-1/2}`, co-occurrence graph, 400 deflated power iterations).
**f64 is used for the spectral statistics only** (`sigma1`, `sigma2`, `fiedler_gap`); the rest are exact integers.
Convergence residuals of the three power iterations are recorded per matrix.

## Design
- 10 independent seeds per `(p, m, arm)` at **all four** sizes (primary panel, abs. reps 0–9), a superset of the
  brief's "10 at 65537 and 262147, 1 at the largest". A second panel (`confirm`, reps 10–19) is run after the
  primary panel as held-out replication and reported separately; the primary panel alone decides the falsifier.
  `low_x` is computed once per cell and replayed at the next seed as a determinism check.
- Tests per statistic: standardized difference `d`, Welch t (exact t-distribution p), permutation p (10 000
  shuffles, add-one corrected). Because ~650 comparisons are made, p-values are read against the A/A
  false-positive counts, not against 0.05; the falsifier uses `d`, not p.
- Comparison pairs: each correlated arm vs `iid` and vs `ER_null`; `iid_AA` vs `iid`; `iid` vs `ER_null`; each
  planted control vs both.

## Reference arms and cost accounting boundary
The matrix study has no solver: `C_LA`, `C_descent`, `C_recovery` are NOT measured, so no end-to-end cost
`C_cold` and no comparison to rho as a *solver* is made (the total is "unknown", never zero). What is reported,
in one binary with one counter: relation-harvest group additions, field multiplications and inversions (setup
= factor base and pair map, harvest = target scan) and exact SGE multiplications over `F_n` per matrix. The
matched reference measured in the same process is a plain Pollard rho (16-way walk, Brent cycles, no negation
map; a negation map would reduce its count by at most ~√2) solving a fresh DLP on each curve, reported as group
additions, muls and invs, 10 targets per `p`. It is context for the harvest cost, not a comparison of the
matrix study to rho.

## Stop condition
All cells of the primary panel complete (≤ 5 min wall each, single thread, `taskset -c 20`, < 4 GB RSS) or a cell
is recorded as censored with the exact resource that broke. No cell is re-rolled; no seed is replaced after
outcomes. Decision words: `negative-for-this-protocol (closure)`, `lead (falsifier hit)`, `inconclusive`.

## Out of scope / honesty
Toy sizes ≤ 20 bits. A matched random matrix null is not a model of every possible structured IC matrix. A null
result closes SUBEXP-3 for these three schedules and this matrix object only. Related, not duplicated:
sibling PR #8125 (`prime-ic-novel-leads-20261213`, Riemann–Roch rational-graph bases).
