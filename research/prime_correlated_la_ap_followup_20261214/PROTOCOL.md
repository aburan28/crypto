# PROTOCOL — is the `ap_chain` m = 2 relation-matrix deviation an artifact?

Frozen before any statistic of this study was measured. Seeds: `SEEDS.json` (policy
`isogeny-labs/experiment-seeds/v1`). Follow-up to isogeny-labs/crypto#8148
(`research/prime_correlated_la_spectral_20261213`, merge commit `73e3f263d9`), which reported — outside its own
frozen falsifier — that at `m = 2` the `ap_chain` target schedule yields a **lower rank over `F_r`** than both
nulls (|d| 3.1-4.1 primary, 2.3-5.0 confirm) and a **much smaller giant component** of the signed relation graph
(≈ 100 columns against ≈ 375 at p = 262147), and stated "I do not have a mechanism".

Every number produced under this protocol carries `[pcc:unverified]`. No `PCC-*` claim is minted and no
coordinate-input evaluator is built (AGENTS.md "Coordinate-Input Gate"), so no claim of a solver, a speed-up,
a sub-rho cost or any NIST-size relevance is made or implied.

## Question
Is that deviation an artifact of (A1) the **order** in which targets are probed together with the row cap,
(A2) **duplicate targets**, (A3) the **AP code path** itself, (A4) the **step** `T`, or (A5) the **coverage**
(factor-base density) of the x-interval factor base — or does it survive every one of those controls as a
property of the arithmetic-progression target *set*?

## Mechanism under test
At `m = 2` a relation row `R = s_i P_i + s_j P_j` is a **signed edge** `{i, j}` of a graph on the factor base,
so the matrix is a signed-graph incidence matrix and (for char ≠ 2)

> `rank = (# non-isolated columns) − (# balanced components that contain an edge)`      (identity I)

where a component is *balanced* when some switching `σ : V → {±1}` makes every edge `(+1, −1)`-signed.
Lower rank therefore means **fewer columns touched, more components, or more balanced components** — nothing
else. The reported rank deficit and the reported component fragmentation are the same phenomenon, and the
question is which input property produces the fragmentation. Identity I is also what makes the 22-bit rung
affordable: it computes `rank` in `O(E α(V))` instead of `O(rows · cols²)`.

## Hypotheses and the pre-registered decision rules
`d = (mean_a − mean_b)/sqrt((sd_a² + sd_b²)/2)` with n−1 standard deviations over 10 seeds, exactly as in #8148.
A zero pooled sd with a nonzero difference is flagged `degenerate` and counts as |d| ≥ 3. All rules below are
read on the **primary** panel; the **confirm** panel (held out, reps 10-19) replicates and is reported separately.

- **R — replication gate (must pass for the rest to mean anything).** `ap_chain` vs `iid` on `giant`:
  |d| ≥ 3 with a negative sign at **two or more** sizes. If R fails, the finding is reported as
  *not replicated under an independent root* and A1-A5 are reported as descriptive only.
- **A1 — target order.** `ap_shuffled` visits exactly the same AP target window as `ap_chain`, in a shuffled
  order (same `T`, same start, same window `W`; only the visiting order differs).
  - `order is not the cause`: |d(ap_shuffled, ap_chain)| < 3 at ≥ 3 of 4 primary sizes **and**
    |d(ap_shuffled, iid)| ≥ 3 at ≥ 2 sizes, on `giant`.
  - `order is the cause`: |d(ap_shuffled, iid)| < 3 at ≥ 3 sizes **and** |d(ap_shuffled, ap_chain)| ≥ 3 at ≥ 2.
  - otherwise `inconclusive on order`.
- **A2 — duplicate targets.** Exact, not statistical: `dup_targets` (probed points equal to an earlier probed
  point **up to sign**) is recorded for every matrix. Duplicates are **excluded** as the explanation iff
  `dup_targets = 0` in every primary `ap_chain` cell. The `ap_dedup` arm (same window, consecutive order,
  skipping any target already probed up to sign) is run regardless, and `|d(ap_dedup, ap_chain)| < 3`
  everywhere is the corroborating statistical form.
- **A3 — the AP code path (A/A for the mechanism).** `ap_nonconsec` draws `R = R_0 + jT` with `j` uniform in
  `[1, r−1]`, the same `T` and the same `R_0` as `ap_chain`. Because `r` is prime, `⟨T⟩` is the whole group,
  so `ap_nonconsec` is **distributionally identical to `iid`**. Pre-registered prediction: |d| < 3 against
  `iid` on every statistic at every size. A deviation here is a harness defect, and would itself be the answer.
- **A4 — the step.** `ap_step_g` (`T = G`), `ap_step_2g` (`T = [2]G`) and `ap_step_fb` (`T = P_0`, the
  smallest-x factor-base point) against `iid` and against `ap_chain`, consecutive order. Reported as
  step-dependent or step-independent; `ap_step_fb` is the case where consecutive targets differ by a
  factor-base element.
- **A5 — coverage / factor-base density.** Define the coverage `δ = 4·C(n_cols, 2)/r`, the expected number of
  `±P_i ± P_j` representations per group element. The main ladder has decreasing `δ`
  (3.085 / 2.041 / 1.343 / 0.935 / 0.687 at 14/16/18/20/22 bits), so `δ` is confounded with `p`. A density
  sub-panel at fixed `p = 262147` sweeps `n_cols ∈ {210, 297, 420, 594, 840}` (`δ = 0.335 … 5.38`) with
  `iid`, `ap_chain` and `er_null`, 5 seeds.
  - `coverage artifact`: the `ap_chain`/`iid` ratio of `giant/n_cols` rises towards 1 as `δ` grows, and at the
    highest `δ` |d(ap_chain, iid)| < 3 on `giant`.
  - `not explained by coverage`: the ratio is flat or falls across the sweep.
- **Instrument power.** `planted_block` (a block-diagonal matrix of the same `(rows, cols, weight)`) must
  separate from both nulls by |d| ≥ 3 on `giant`; otherwise the connectivity instrument is declared
  `inconclusive (lacks power)`.
- **Calibration.** `iid_AA` (independent root `root_aa`) vs `iid` is the A/A control. The counts of A/A
  comparisons with |d| ≥ 1, 2, 3 are the false-positive baseline against which every count above is read.
- **Harness self-check (voids a cell if it fails).** Identity I must hold exactly — `rank_uf` from
  union-find/balance must equal `rank_gauss` from exact Gaussian elimination over `F_r` — in every cell where
  elimination is run (all cells of the main ladder up to 20 bits and the whole density sub-panel; at 22 bits
  elimination is run for seed 0 only, by the stop condition below). Every row is also verified on the curve:
  `Σ s_k P_k ∈ {R, −R}`.

## Instances (public synthetic toy curves; ordinary, prime order, `j ≠ 0, 1728`)
`y² = x³ + 3x + b`, smallest `b ≥ 1` with prime order `n ≠ p`; generator = smallest `x ≥ 1` with a nonzero
smaller-y root. The four 14-20 bit curves are **the same instances as #8148** (independently recomputed by this
crate's `predecessor_instances_reproduce` test, which fails if any differs); the 22-bit rung is new. Frozen in
`SEEDS.json`; the binary recomputes and verifies all of them before running.

| p | bits | b | n = r | n_cols | rows | δ |
|---|------|---|-------|--------|------|---|
| 16381 | 14 | 12 | 16493 | 160 | 200 | 3.085 |
| 65537 | 16 | 73 | 65983 | 260 | 325 | 2.041 |
| 262147 | 18 | 16 | 262027 | 420 | 525 | 1.343 |
| 1048573 | 20 | 20 | 1046993 | 700 | 875 | 0.935 |
| 4194301 | 22 | (frozen in `SEEDS.json`) | | 1200 | 1500 | 0.687 |

`m = 2` only. `m = 3` is **out of scope**: #8148 found no deviation there, and identity I (hence the cheap
exact rank) is specific to weight-2 rows. No NIST-size curve, no wallet, no third-party key.

## Relation matrix (identical to #8148 at m = 2, so the arms are comparable)
Factor base `B` = the first `n_cols` points with `x = 1, 2, …` having a nonzero smaller-y root. A row records
`R = ±P_i ± P_j` with distinct columns, first nonzero coefficient normalized to `+1`, rows deduplicated; the
per-target private column is dropped, so the object is the factor-base projection and **not** a solvable
discrete-log system. `rows = ceil(1.25 · n_cols)`. All decompositions of each probed target are harvested.
A shortfall in rows is recorded, never hidden.

## Arms
`iid` (`R = [k]G`, `k` uniform); `iid_AA` (A/A, `root_aa`); `er_null` (uniform distinct columns, matched
`(rows, cols, weight)`, random signs); `ap_chain` (`T` uniform, consecutive, the #8148 schedule);
`ap_shuffled`; `ap_dedup`; `ap_nonconsec`; `ap_step_g`; `ap_step_2g`; `ap_step_fb`; `planted_block`.
All AP arms share one `T` and one start `R_0` per `(p, rep)` (paired), drawn from the `targets` stream in the
frozen order `T`, then `R_0`; `ap_step_*` replace only `T`. The AP window is `W = 16 · rows` consecutive steps,
frozen in `SEEDS.json`; a harvest that reaches the end of the window is a recorded shortfall.

## Statistics per matrix (frozen set)
`rank_uf` and `rank_gauss` (identity I and exact elimination over `F_r`); `giant` (largest component by
columns); `components` (components containing ≥ 1 edge); `balanced` (balanced such components);
`tree_components`; `cols_touched` (non-isolated columns); `distinct_pairs` (distinct unordered `{i, j}`);
`parallel_rate = 1 − distinct_pairs/rows`; `targets_used` (probed targets contributing ≥ 1 row);
`max_rows_per_target`; `dup_targets`; `probes`; `shortfall`; `core_rows` (2-core after peeling columns of
degree ≤ 1 with their rows, iterated to a fixpoint). All are **exact integers** — this study has no
floating-point statistic, which removes the f64 caveat #8148 carried on its spectral statistics.

## Design
10 independent seeds per `(p, arm)` at all five sizes (primary, abs. reps 0-9) and 10 further seeds held out
(confirm, abs. reps 10-19), run after the primary panel and reported separately; the primary panel alone
decides R and A1-A5. Density sub-panel: 5 seeds (reps 0-4). Tests per statistic: `d`, Welch t (exact
t-distribution p) and a permutation p (10 000 label shuffles, add-one corrected). Many comparisons are made;
p-values are read against the A/A counts, not against 0.05, and every decision rule above uses `d`.

## Reference arms and the cost-accounting boundary
This study, like #8148, has **no solver**: `C_LA`, `C_descent`, `C_recovery` are not measured, so the cold
end-to-end `C_cold` is **unknown — never zero** — and no comparison of this matrix study to rho as a solver is
made. What is measured, in one binary with one set of counters: relation-harvest group additions, field
multiplications and field inversions (setup = factor base and point map; harvest = target scan), per matrix.
The matched reference, in the same process on the same curve, is a **negation-map** Pollard rho (16-way walk,
Brent cycle detection, fruitless-cycle escape by doubling) solving a fresh DLP, 10 targets per `p`; #8148's
reference had no negation map, so this reference is strictly stronger. Costs are reported in group additions
and in field muls / invs separately, and the §5a band prices the unpriced native work of both arms at
0, 0.1 and 1 GAE per operation.

## Stop condition
Every cell of the primary panel completes within 300 s wall, single thread, `taskset -c 20`, < 4 GB RSS, or the
cell is recorded as **censored** with the exact resource that broke. At 22 bits `rank_gauss` is computed for
seed 0 only (the `O(rows·cols²)` elimination is the one superlinear step); all other statistics are computed for
every seed. No cell is re-rolled and no seed is replaced after outcomes are seen. Decision words:
`artifact (<which control explains it>)`, `survives the controls`, `not replicated`, `inconclusive`.

## Out of scope / honesty
Toy sizes ≤ 22 bits, one curve per size, one factor-base shape per size outside the density sub-panel. A matched
ER matrix is one null. Identity I is proved here only in the null-space lemmas that core Lean supports; the
counting form is checked numerically against exact elimination, not proved in Lean (see `REPORT.md`, "Lean").
Nothing here is evidence about cryptographic sizes. Related, not duplicated: sibling PR #8125
(`research/prime-ic-novel-leads-20261213`, Riemann-Roch rational-graph bases) — its leads are not re-implemented.
