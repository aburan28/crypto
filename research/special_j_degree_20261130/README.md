# Special-j solving degree at matched group order: exploratory tier-0 pass (2026-12-01)

**Date.** 2026-12-01. **Kind.** exploratory correctness run (not preregistered, no frozen
protocol). **Code.** `examples/special_j_degree.rs` at `fe3f6f4a8df` (added in this PR).
**Card.** `backlog/XP-20261130-special-j-solving-degree`. The frozen protocol for the fuller test is
`backlog/XP-20261130-special-j-solving-degree/PROTOCOL.md`. **Question source.** The workspace
IC thesaurus, `docs/ic-thesaurus/structure-generic.md` ("Special-j curves (j = 0, 1728) and
S3 support"), status `OPEN-NEXT-STEP`: at fixed group order, does the prime-field Semaev
system for a j = 0 or j = 1728 curve have a lower first-fall or solving degree, and a lower
counted F4 cost, than a generic-j curve of the same order?

## Protocol as run

- `p ∈ {1009, 10007}`. Special curves `y² = x³ + 1` (j = 0) and `y² = x³ + x` (j = 1728).
  For each, a generic curve `y² = x³ + ax + b` with `1 ≤ a, b ≤ 80` whose `#E` equals the
  special curve's, by the same naive point count (`#E = 1 + Σ_x (1 + χ(f(x)))`). Matches:
  p = 1009: (3, 23) for N = 951 and (1, 32) for N = 1043; p = 10007 the same orders with
  their own matches.
- System: `S_{m+1}(x_1..x_m, z) = 0` plus `Π_{j<B}(x_i − j) = 0` per summand, `m ∈ {2, 3}`,
  `B ∈ {6, 8}`, `z ∈ {1, 2, 3}` (small integer targets; most cells unsatisfiable, which is the
  IC-relevant regime).
- Instrument: the repository's `f4_fp` F4 (grevlex, `max_degree = B + 12`, 120 s budget) with
  `field_ops_total()` deltas and `take_run_log()` step degrees. `solving_degree` is the
  framework's productive-step degree; it is not the quotient socle degree the 2026-11-05
  campaign called `d_reg`.
- Control: the solution count is enumerated over the factor base independently of F4, and
  `inconsistent` is compared with it; 96/96 cells agree, no timeouts.

## Observations

1. **No solving-degree effect at these sizes.** For every `(p, m, B, z)` the three arms have
   the same `solving_degree` and `solving_degree_max`. The only degree differences track the
   solution set: the two SAT cells (`m = 2`, `D = 3` where `sol = 2`) and one `m = 3` cell with
   28 rather than 22 solutions (`D = 5`). The degree is membership-bound at `B = 6, 8` — the
   `S₃`/`S₄` support change from `a = 0` or `b = 0` cannot move it.
2. **A counted-cost effect, in the opposite direction from the lead.** At `m = 3, B = 8`, with
   identical degree `D = 4`, identical solution count (22), both primes and all three targets:
   - j = 0 costs **1.44–1.66×** the generic matched curve and **1.61–2.31×** the j = 1728 curve;
   - j = 1728 costs **0.72–1.00×** the generic curve.
   At `m = 3, B = 6` and at `m = 2` all arms are within a few percent. The ratio is constant
   across the two primes and the three targets, so it is a property of these systems, not
   noise; it is a solver-cost effect (row density), not a degree effect.
3. **A rough edge, not a result:** one curve per class per prime; the matched generic is the
   first found, so class-representative variance is unmeasured; and `solving_degree` here is
   F4's productive-step degree, not the HKY last-fall degree the lead names.

## Deficit-profile first pass (added 2026-12-01)

`examples/special_j_fall_degree.rs` implements the protocol's first-fall instrument and was run on the
same cells: at matched order **ℓ_fd is identical between j-classes** (13/17 for m = 2, B = 6/8; 18/20
for m = 3, B = 6/8), with only a one-degree drop on satisfiable targets; peak deficits are equal between
arms. Details and the per-degree profiles are in [`deficit/README.md`](deficit/README.md). So the null
holds on both instruments, not just the cost one.

## What this means for the lead

At membership-bound sizes the special-j support does **not** lower the solving degree, and the
counted F4 cost does not favour j = 0 (it is the most expensive arm in the `m = 3, B = 8`
cells). The thesaurus's premise — "fewer `S₃` monomials should change the Macaulay structure" —
is not supported where the membership polynomial of degree `B` sets the degree; this is the
same membership-degree law the 2026-11-05 campaign measured at `m = 3, 4`. The lead stays
open only for (a) the first-fall-degree instrument (deficit profile, which can differ at equal
solving degree) and (b) a regime where the Semaev polynomial, not the membership, binds — which
is not the index-calculus setting at `B = p^{1/m}`. A fuller run needs a frozen protocol, more
curves per class, and the independent order check (SEA or a second counter), none of which this
exploratory pass has.

## Files

`command.txt` (commit, toolchain, exact commands), `run.txt` (stdout and exit status), `records.json` (`special-j-degree/v1`,
96 records: curve, order, matched generic, `m`, `B`, `z`, solution count, `inconsistent`,
`enumeration_agrees`, `degree_reached`, `solving_degree`, `solving_degree_max`,
`max_step_degree`, `steps`, `max_rows`, `max_cols`, `field_ops`, `ms`, `timed_out`).
