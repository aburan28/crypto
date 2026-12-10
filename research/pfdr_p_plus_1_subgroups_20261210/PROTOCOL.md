# EXP-PFDR-PP1-SUBGROUP-20261210: odd-order torus-subgroup bases (the `p + 1` side) on the break-even ladder (preregistered, before data)

Date: 2026-12-10. Branch `claude/number-field-sieve-elliptic-aeei2r`. Follows
`research/p_plus_1_pattern_20261209/` (the `p + 1` evidence map) and
`research/pfdr_other_families_20261101/` (EXP-PFDR-2d36f9-R2-FAM, reading
`O-SUB-BE`). Goal: `docs/ACTIVE.md`, "find a pattern for p+1".

## Question and claim classes

Does a factor base built from a **small odd-order element of the norm-one
torus** (order `d` dividing `p + 1`) show growth of the pair-sum coincidence
multiplier `κ` that reaches the break-even rate `δ* = 1/3`, and does it differ
from the same construction on the split side (`d` dividing `p − 1`)?

| sentence | class |
|:--|:--|
| five-rung OLS slope of `log₂ κ` on `log₂ N` per line, with a curve-cluster bootstrap interval | comparative / statistical (this protocol) |
| the first study's Dickson line (generic parameter) read `SUB-BE`, slope about 0 | recorded (R2-FAM) |
| index-calculus cost, rho distance, anything at cryptographic sizes | out of scope: not established |

## Families (bases of exactly `b` points = `b/2` liftable abscissae, both signs; symmetric, distinct)

Unchanged from R2-FAM: kernel, counting convention, null (20 random symmetric
bases of the same `b` on the same curve), `b = f(bits, θ)` with `bits ∈
{16, 20, 24, 28, 32}`, `θ ∈ {0.30, 0.35}`, sizing safety 1.5, five-rung OLS
slope, 2000-resample curve-cluster bootstrap, break-even `δ* = 1/3`, classes,
replication block for an `ALIVE` line, controls C3 (gamma plants), C4 (Z/N),
C5 (A/A lines), C6 (z_cal on the independent null sets).

- `d = 1` **Dickson, generic parameter** (the control line; `u` random in `F_p^*`).
- `d = 4` **torus subgroup, `p + 1`**: `x_k = u^k + u^{−k}`, `k = 1, 2, …`, with
  `u` in the norm-one torus of `F_{p²}` of **exact odd order `d`** dividing
  `p + 1`, `d` the smallest odd divisor in `[3.4 b, 48 b]`. `u` is represented
  by its trace and `x_k` by the Chebyshev recurrence.
- `d = 5` **split subgroup, `p − 1`**: the same with `u ∈ F_p^*` of exact odd
  order `d` dividing `p − 1`.

The only change from R2-FAM (`implementation/run.py`): `DIMS = (1, 4, 5)`, the
two builders, and the curve rule. **Curves:** the seeds are
`SEED_BLOCK[block] + 1000 c + j`, `j = 0, 1, …`, the first whose prime has a
window subgroup on both sides for both `θ` and for which `d = 4` and `d = 5`
both return `b` points. So the three families run on the same curves.
Seed blocks: pilot 80,000,000, main 90,000,000, replication 100,000,000,
selftest 70,000,000 (new). The curve rule changes which curves are drawn
relative to R2-FAM, so `d = 1` is re-run here as the control, not borrowed.

Both new families keep their algebraic structure: every `x_k` lies in the trace
set of a cyclic subgroup of order `d`, closed under the Dickson maps `D_j`,
`j` coprime to `d` (checked on the set in the selftest, with exact order,
`b` distinct points on the curve and kernel against brute force).

## Claims

- **C1 (confirmatory):** the two `d = 4` lines (`θ = 0.30, 0.35`) have a five-rung
  slope below `δ* = 1/3` (class `SUB-BE` or `SUB-BE-GROWING`) with all blocking
  controls valid: reading `O-SUB-BE` for the `p + 1` subgroup base.
- **C2 (contrast, descriptive):** the `d = 4` and `d = 5` slope intervals
  (same curves) overlap at both `θ`. "Differs" is licensed only if the two
  95% intervals are disjoint at the same `θ`; otherwise "within the same
  interval". This is not a hypothesis test with a stated size, so no p-value
  is reported.
- **C3 (instrument):** the `d = 1` line reads as in R2-FAM (`SUB-BE`); the
  gamma-plant slopes are recovered (the plants are positive controls for
  growth); C4, C5, C6 pass. Otherwise the reading is `O-INVALID` and nothing
  about `d = 4, 5` is concluded.
- Any line classed `ALIVE` is replicated (block `rep`) before any
  `BREAK-EVEN-MET` statement.

## Power

The detector is the same as R2-FAM's: it recovered planted slopes 0.158 / 0.322
to 0.331 / 0.486 to 0.499 for plants of 1/6, 1/3 and 1/2 with the largest null
upper limit 0.0147. The slope interval half-width in that study was about 0.01
to 0.02, so a growth rate of `1/3` is far beyond resolution; a slope of about
`0.05` or more would be seen. The number of curves per rung is set by the same
pilot rule (`N_MIN = 10`, `N_MAX = 4000`, target 2500 coincidences).

## Execution, what does not count, scope

`scripts/run_all.sh` (local, 4 workers). Report `analysis-main.json`'s reading
verbatim. Changing the window, `b`, the rungs, the families, the curve rule or
the classes after the first main-block job is a new, labelled protocol; no
curve or line is dropped, and a failed job is a row.

**Scope sentence.** A clean result covers pair-sum coincidences of Dickson-type
x-bases at 16–32 bits (about 2^40 sums at the top rung), with `d` between
`3.4 b` and `48 b`. It does not price index calculus, does not test bases of
the size A5b used (`2^96` subgroup, 131,239 columns), does not test the full
trace set of the subgroup when `d` is much larger than `b`, and says nothing
about rho.
