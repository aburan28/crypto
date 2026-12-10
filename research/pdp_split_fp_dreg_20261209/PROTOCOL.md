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
