# Protocol — prime-field split-PDP solving degree (2026-12-09)

**Question.** Does cutting the point-decomposition system into blocks joined by
auxiliary abscissae (`point splitting`) lower the F4 solving degree, or the
degree of regularity, against the unsplit `S_{m+1}` over a **prime** field?

**Status.** Protocol frozen before any measurement. Branch
`research/split-dreg-20261209`, draft PR #7468. Everything produced under it is
`[pcc:unverified]` until an independent replay signs it.

## 1. Why this is the open measurement

`research/summation_polynomial_alternatives_20261130/SURVEY.md` records that no
November representation of the decomposition condition has F4 evidence, and
`research/notes/index-calculus/RESEARCH_SYMMETRIZED_SEMAEV.md`'s sibling
`summation_split/FINDINGS.md` names the missing run: *"over exactly the same
unspecialized positive-dimensional `S_{m+1}` constraint, add a declared
independent slicing scheme so all systems have comparable zero-dimensional
fibers, then run F4 on paired `m = 3, 4, 5` instances"*.

`src/cryptanalysis/pdp_split.rs` already builds the block-split systems and
measures their solving degree — but only after Weil descent over `F_{2^n}`,
with Boolean unknowns. This protocol is its prime-field counterpart.

## 2. Objects

- Curve `E: y² = x³ + ax + b` over `F_p`, toy primes only.
- Target abscissa `x_R` of a rational point, drawn from the seeded stream.
- Arms, all on the same `x_R` and the same slices:

| plan | `m` | links | unknowns |
|---|---|---|---|
| `[3]` | 3 | `S_4(x1,x2,x3,x_R)` | 3 |
| `[2,1]` | 3 | `S_3(x1,x2,u1)`, `S_3(u1,x3,x_R)` | 4 |
| `[4]` | 4 | `S_5(x1,x2,x3,x4,x_R)` | 4 |
| `[3,1]` | 4 | `S_4(x1,x2,x3,u1)`, `S_3(u1,x4,x_R)` | 5 |
| `[2,2]` | 4 | `S_3(x1,x2,u1)`, `S_4(u1,x3,x4,x_R)` | 5 |
| `[2,1,1]` | 4 | `S_3(x1,x2,u1)`, `S_3(u1,x3,u2)`, `S_3(u2,x4,x_R)` | 6 |

- Symbolic links: `S_3` from the standard 13-monomial form, `S_4` from the
  closed-form resultant of two quadratics in `U`, `S_5` by interpolating the
  numeric resultant `Res_U(S_4(x1,x2,x3,U), S_3(x4,x_R,U))` on `{0..8}^4`
  (per-variable degree 8, so nine points per axis determine it).

## 3. Declared slicing scheme

Both arms of an instance receive the **same `m − 1` independent linear slices**
over the `x`-unknowns, drawn from SplitMix64 with the instance seed. This is
what makes the fibres comparable:

- unsplit arm: `m` unknowns, 1 equation, dimension `m − 1`;
- split arm: `2m − 2` unknowns, `m − 1` links, dimension `m − 1`.

After slicing both are zero-dimensional. No auxiliary is sliced, so the split
arm's extra unknowns are constrained only by the links.

## 4. What is measured

Read from the repository's own `F4Report`, never recomputed:

- `solving_degree_max` — the framework solving degree (`docs/ic/FRAMEWORK.md` §3);
- `solving_degree`, `degree_reached`, `max_cols_to_solution`, `steps_to_solution`;
- `field_ops` (`F_p` multiplications in row reduction);
- `first_hilbert_deviation_degree`, `staircase_extinction_degree` under
  `record_hilbert_diagnostics` — **diagnostics**, explicitly not fall-degree or
  regularity measurements (the field's own doc comment says so);
- `timed_out`, `pairs_above_bound`, `inconsistent`, `resource_limit`.

Ordering is grevlex for the measurement; a second lexicographic run supplies
the triangular basis used by the check.

## 5. Gates, run before any number is read

1. **Soundness.** Every solution of every arm is lifted to `E(F_p)` points and
   some signed sum must have abscissa `x_R`. Solutions with an abscissa that
   does not lift are counted separately (algebraic-closure solutions, see
   `research/hourly/point-splitting.md`, 2026-11-30).
2. **Agreement.** The projected `x`-solution sets of the arms of one instance
   are compared. A split arm that *misses* solutions — the known affine
   identity-join failure — is reported as a miss, not asserted away.
3. **Truncation.** Any arm with `pairs_above_bound > 0`, `timed_out`, or a
   resource-limit refusal is reported as incomplete and excluded from any
   comparison.

## 6. Reference and boundaries

- Reference: the unsplit arm of the same instance, same slices, same `F4`
  options. There is no cross-method ratio here and no rho comparison.
- Counted unit: `F_p` multiplications as reported by the solver
  (`field_ops`), plus the reported matrix widths. Wall time is not a metric.

## 7. Success and stop conditions

- **Success (measurement, not a claim):** every gate passes on every instance
  and the table reports solving degrees for both arms at `m = 3` and `m = 4`.
- **Direction change:** if the split arm's `solving_degree_max` is not below
  the unsplit arm's on any instance, the recorded result is that point
  splitting does not lower the solving degree at these sizes, with the
  auxiliary-variable count as the stated reason.
- **Stop:** `m = 5` is out of scope until `m = 3, 4` are gated; a symbolic
  `S_6` is not built and no plan needing one is attempted.

## 8. Reproduction

```sh
cargo test --release --lib pdp_split_fp -- --nocapture
```

The panel is driven by `run_instance` in `src/cryptanalysis/pdp_split_fp.rs`;
seeds are SplitMix64 streams, so an instance is reproducible from its seed
alone.

## 9. Guarded projective chain arm (added 2026-12-10, before its first run)

**Question.** Does representing every intermediate abscissa as `(U:Z)` repair
the affine chain's identity-join completeness defect, and what does the repair
cost in variables, predicted degree of regularity, F4 solving degree and field
operations?

**Systems.** For `m = 3, 4`, keep the `m − 2` intermediates as `(U_k:Z_k)` and
add, per intermediate, the selector `Z_k² − Z_k = 0` and the normalisation
`(1 − Z_k)(U_k − 1) = 0`.  The links use the same bihomogeneous coefficient
identities as the repository's PKM projective chain.  The identity chart is
`(1:0)`; `(0:0)` is excluded.  The declared linear slices are identical to the
affine arm's.

**Controls, run before reading a degree.**

1. A generic finite `m = 3` chain satisfies every link and selector.
2. A cancelling first pair uses `(U:Z) = (1:0)` and satisfies every equation.
3. At `m = 4`, cancellation in the first pair propagates the second summand's
   abscissa to the next join.
4. `(U:Z) = (0:0)` is rejected.

**Comparison.** Predicted `d_reg` from
`dreg_forecast::semi_regular_degree_field`; measured `solving_degree_max`,
`field_ops`, matrix width, verified decompositions and first fall/extinction
with the polytope-matched null.  Auxiliaries are not constrained to the factor
base: `crypto-autoresearcher:knowledge/techniques/KN-TECH-b18366.md` states that
constraining them is a different system with a different solution set.  That
source also records the proved binary `d_ff = 4` together with `d_reg > 4` in a
larger regime, so a low first fall alone is not accepted as a `d_reg` result.

**Decision rule.** A failed planted control is an implementation defect, not a
negative complexity result.  If the controls pass, report the degree and cost
separately; a lower degree with more operations is not a speedup.  No full
index-calculus algorithm is costed: the same source notes that lower chains
must be unsatisfiable for the chain equivalence and that the written algorithm
tries successive arities, which this arm does not charge.

**Sources checked (KB).** Revision `d47bbc4827ae4884b5df841f6110b2f2`, last
refresh `2026-11-20T01:04:31Z` (older than the December records, so repository
files remain authoritative).  `source:cc8155c99eb947baa64e6e3d48cb896d`,
`crypto-autoresearcher:knowledge/techniques/KN-TECH-b18366.md`, supplied the
unconstrained-auxiliary and lower-chain requirements and the `d_reg > d_ff`
caveat.  `source:3d136dbf90a939d77ccadf5098baf988`,
`crypto-autoresearcher:experiments/EXP-SDEG-8dfcf9/specification.yaml`, is a
guarded-solver design with zero scientific runs and was not treated as
evidence.

## 10. End-to-end pipeline comparison (design frozen before any run)

**Question.** Does any split encoding lower the complete index-calculus cost,
not merely the polynomial system's degree?

**Harness.** The repository's `ic_framework::run_pipeline` and its `RunReport`,
not a new cost model.  Arms are the existing `pkm-semaev` modes: `full` where
supported, `chain`, `projective`, and at `m = 4` the balanced projective tree.
All arms use the same public/synthetic prime-order instance, factor-base spec,
target, seed, linear algebra and `max_trials`.

**Primary boundary.** The best measured existing `pkm-semaev` pipeline on that
instance is the baseline.  `S = total_gae / sqrt(r)` is the unit.  The
comparison is the cold complete pipeline: factor-base construction, every
decomposition attempt including misses, solving, lifting, relation verification,
linear algebra, descent and final scalar recovery.

**Acceptance.**

- Every arm must return `verified = true` and the same recovered scalar.
- `cost_qualification` must not report missing prices.  If it does, the arm is
  a lower-bound diagnostic and cannot support a total-cost or speedup claim.
- Failed, exhausted and capped arms stay in the table.
- The initial comparison is against the pipeline baseline.  A matched-rho
  statement additionally requires `ecbench` under §12 of `AGENTS.md`; a caller
  supplied `rho_s = 1.0` is not a rho measurement.

**Falsification.** If the split arm's verified cold `S` is not below the
baseline's, the recorded result is no end-to-end gain at that instance, with
per-phase costs retained.  A degree improvement without a lower `S` is not an
E2E improvement.

## 11. Balanced tree and pair-lift arms (added 2026-12-10, before their runs)

**Balanced `m = 4`.** Replace the left-associated chain by two independent pair
links followed by one join: `S_3(x_1,x_2,U_1)`, `S_3(x_3,x_4,U_2)`,
`S_3(U_1,U_2,x_R)`, with the same identity selectors.  Controls: a generic
witness; a cancelling first pair `(U_1:Z_1) = (1:0)` with a finite second pair;
and rejection of `(0:0)`.  This is the divide-and-conquer arm.

**Pair-lift `m = 4`.** Add one product unknown per leaf pair, `q_i = x_{2i−1}
x_{2i}`, and write the pair-link coefficients as `s² − 4q`, `−2(s(q+a)+2b)`
and `(q−a)² − 4bs`, where `s = x_{2i−1}+x_{2i}`.  This is the existing PKM
construction that lowers the pair-link input degree from six to four; it is not
a new identity.  Every product equation is charged as a separate equation.

**Comparison.** Same slices, target and seed as the left chain.  Report
predicted `d_reg`, measured solving degree, field operations and verified
decompositions independently.  A lower generator degree alone is not a win;
the pair-lift arm must not be reported as faster unless its complete measured
cost falls.  The end-to-end acceptance rule of §10 governs any pipeline claim.

## 12. Pair-lift variable order and matrix-budget arm (frozen before its run)

**Question.** Pair-lift has the lowest predicted and measured solving degree,
but its first matched E2E cell was more expensive than the balanced tree and
had one `budget_exceeded` call.  Does a different free-variable order, or a
larger matrix budget, remove that obstruction and lower the complete measured
cost?

**Arms.** The existing affine and balanced controls, pair-lift `uuqq`,
`qquu`, `uquq`, and `uuqq` with `max_nnz = 4000000` in place of `1000000`.
Same curve, factor base, public target, seed, linear algebra and trial budget
as §11.  New output directory and benchmark record; the earlier cell is not
overwritten.

**Acceptance.** All completed arms must recover and verify the same scalar.
An arm with any `budget_exceeded`, timeout, truncation or failed verification
is reported as such and cannot support a complete-cost claim.  Read solver
operations and the full band with every unpriced counter.  No claim from
`w = 0.1` alone, from degree alone, or from a censored call.

## 13. Affine balanced tree arm (frozen before its E2E run)

**Question.** The affine balanced tree removes every selector variable while
retaining the two independent pair sums.  Does that reduce the complete
pipeline cost against projective balanced and the best pair-lift order?

**Arm.** `pkm-semaev:m=4,mode=chain,tree=balanced`, against affine left,
projective balanced and pair-lift `qquu`, with the same public target, factor
base, seed, linear algebra and trial budget as §11.

**Scope limitation.** An identity pair sum has no affine abscissa, so this arm
is not a complete replacement for the projective chain.  The direct test uses a
finite generic witness.  Any E2E run must report whether it recovered the
target and must not turn a small identity-join coverage loss into a claim of
equivalence.

**Acceptance.** Same recovered scalar on every completed arm, zero invalid
relations, all unpriced counters listed, and the full band.  A lower operation
count with an unverified or exhausted target is not a win.  No total-cost or
matched-rho claim from the `w = 0.1` reading alone.

## 14. Affine-balanced replication (frozen before its run)

**Question.** Does the corrected affine-balanced stage result replicate on
fresh public targets, or was it a single-target artifact?

**Design.** Same arms and accounting as §13 with four targets drawn from the
fresh held-out seed `20261211`.  No arm was tuned on these targets.  Each
target is a separate one-target workload; results are not replaced by a batch
average.

**Acceptance.** Every completed arm must recover and verify the target on each
workload.  Report per-target solver operations, `S(w=0.1)`, failures,
`budget_exceeded`, and the full band.  The previous session's failure and this
replication stay in separate records.  No baseline ratchet, total-cost claim or
matched-rho claim from one target or from the `w = 0.1` reading alone.

## 15. Affine-balanced `t = 3` scaling gate (frozen before its run)

**Question.** Does the affine-balanced stage result survive a larger factor
base, where earlier projective-cold cells were censored?

**Design.** `prime-kummer:t=3`, two fresh public targets, `max_nnz=4000000`,
otherwise identical arms and accounting to §14.  This is a new cell, not a
rewrite of the `t = 2` evidence.

**Acceptance.** Every completed arm must recover and verify its target.
Timeouts, truncations, `budget_exceeded` and censored cells stay in the record
and cannot support a completed-cost comparison.  A lower operation count on a
censored arm is work before an earlier stop, not a speedup.  The full band and
unpriced counters are reported as before.
