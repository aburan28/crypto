# One-command native factor-base sweeper

See the [validation receipt](VALIDATION.md) and [four-page report](report.pdf)
for tested scope and current upstream integration blockers. Native validation
uses Rust 1.98.0.

Install the standalone native executable once from this checkout (Rust is
needed for this source-install step, not to launch an installed executable):

```sh
cargo install --locked --path . --bin factor-base-sweep
```

Put Cargo's installation directory (`$HOME/.cargo/bin` by default) on `PATH`.
Then launch from any directory, without Cargo or a source checkout:

```sh
factor-base-sweep run --out runs/my-bases --preset both
```

The release workflow also builds, smoke-tests and includes `factor-base-sweep`
in the Linux, Apple-silicon and Windows Rust archives. That download option
becomes available after this PR lands and a release succeeds; older archives
do not contain it. Extract the matching archive, verify its published checksum,
and put `factor-base-sweep` (or `factor-base-sweep.exe`) in a directory on
`PATH`. The executable starts its own native workers; no Cargo launcher or
language interpreter is used at runtime. Linux builds require compatible glibc.
Run `factor-base-sweep --help` to see its commands.

The preset uses **small native functional fixtures**: Koblitz `a=1,n=7`
and the repository's 16-bit prime roster. It tests geometric progressions,
scaled coordinates, symmetric exponents, bounded multiplicative-order
generators, Frobenius orbits (two strides), mixed product bases, random bases,
three trace-zero constructions, subfields, prime abscissae, Kummer towers and
isogeny-derived abscissae. A missing subfield is recorded as inapplicable.
Construction failures remain visible. A shape name alone is never evidence
that successful decomposition is cheap.

Expand the grid and control the work from that same command:

```sh
factor-base-sweep run --out runs/grid \
  --preset both --seed 42 --seed-count 4 --dimensions 3,4 \
  --train 32 --holdout 16 --max-degree 8 --candidate-seconds 30 \
  --max-abscissae 64 --max-matrix-cells 2000000 --memory-mib 2048 --threads 1
```

Seeds expand constructor recipes; all candidates on a curve get the same
seeded training targets and a separate matched holdout set. At most 1,024
candidate configurations are accepted. Different recipes can produce the same
point set: compare the curve identity and `factor_base.points_sha256` in the
native inventory when counting unique point sets. FB1 also binds family and
parameters; a different basis parameterization can have a different FB1 even
with the same points. Its algebraic system is still a distinct measurement
configuration. The coordinate basis in particular does not change with its seed.

For other existing native curve constructors or exact bases, first write a
plan, edit its explicit candidate list and budgets, then run it:

```sh
factor-base-sweep plan --out plan.json --preset binary
factor-base-sweep run --plan plan.json --out runs/custom
```

Each candidate declares `curve` (the native ecbench `CurveSpec`), a `label`,
`seed`, and either `shape` with `dimension`, or a `factor_base` constructor
string. An explicit binary recipe can name every basis word, for example
`binary-subspace:dimension=3,basis=0x1;0x2;0x4`. JSON plans retain the semicolons
literally. Invalid, dependent or out-of-field basis words are rejected.
Supplied public-target fixtures are refused: this search generates matched
public known-answer probes and does not solve a user-supplied discrete log.

## What the live lines mean

`Info:` lines are flushed as stages, candidates and trials complete. F4 emits
begin/matrix/complete events with variable count, degree, matrix dimensions,
productive degree, reduction multiplications and elapsed milliseconds. A
heartbeat reports the active stage even during construction or a long solve.
`--json-progress` replaces the human stderr lines with the same structured
events; stdout contains the final machine-readable run summary.

Relation-collection lines show:

- verified decompositions, refutations and exhausted probes separately;
- cumulative and last-eight-probe verified decompositions per second;
- independent training rank, columns and independent relations per second;
- provisional remaining-probe and rank-completion ETAs;
- provisional rate ratios to the first completed baseline and the previous
  completed candidate **on the same curve**, after at least four probes.

Rates cover the whole probe phase: finite-inventory correctness census,
system construction, F4, point-witness checks and incremental logging. They
exclude initial curve/base construction. A higher raw hit rate can still give
less independent progress. ETAs assume constant observed throughput and rank
yield; rank can stall. No ETA covers the complete discrete-log algorithm.
Unknown quantities print `unknown`, rather than zero seconds. Uncertainty
intervals and an accepted performance comparison are not implemented.

These are live operational observations on a shared host. They are **not**
isolated timing evidence or an accepted speedup. The record now carries a
complete operational wall-nanosecond denominator for cold setup, the positive
control and productive training, but there is still no automatic total-cost
winner: the unlike native counters are not yet priced under symmetric
operation bands. A future fastest claim also needs the repository's matched
external-reference gate.

`result.json` therefore reports algebraic and relation diagnostics separately:

- `observed_solving_degree` and `f4_matrix_work` record the solver degree and
  observed F4 matrix events/nonzeros; unobserved peak memory remains `null`;
- `polynomial_support` records exact input-system term counts. Binary descent
  records that descended system under `after_weil_restriction`, while the
  unavailable pre-restriction count remains `null`; prime runs mark both Weil
  restriction observations not applicable with `null`;
- `decomposition` reports attempts, verified successes and their empirical
  success probability. `raw_decomposition_count` remains `null` because the
  engine stops after the first independently verified point witness;
- `incremental_relation_rank_gains` reports the replayable rank increase from
  each admitted training row. Holdout, control and unsuccessful trials retain
  `null` rank observations; and
- `relation_phase_work` exposes solver and relation-matrix counters plus exact
  operational intervals for system construction and F4 root selection. It
  also records point-coordinate comparisons and the group and field work of
  verification. `total_charged_work` is cold setup plus the positive control
  plus productive training in operational wall nanoseconds; holdout work is
  reported separately and excluded from the rank denominator. Each trial's
  exclusive intervals sum to its recorded total and the independent audit
  replays every aggregate. The separately named solver-plus-matrix rate keeps
  its provisional 1:1 unlike-unit weighting.

Peak F4 memory, raw decomposition multiplicity, and symmetric cross-unit
native prices remain `null` or explicitly incomplete because this instrument
does not observe them. Operational rank per nanosecond is suitable for a
matched local calibration, not a portable operation-count speedup.

Degree, sparsity, success probability and independent rank are diagnostics, not
promotion criteria by themselves. Relation-phase operational completeness is
also not complete-DLP completeness. Complete-DLP promotion continues to require
the cold single-target pipeline in one calibrated operation unit, so
`total_cost_winner` and `full_pipeline_speedup` remain `null` until every
required DLP phase is measured and replay-verified.

## Algebraic scope and correctness

This backend uses **two summands (`m=2`)**. Binary systems use the existing
S3 descent on the exact linear subspace with Boolean field equations. Prime
systems use direct S3 plus exact finite-set membership polynomials; this is
not a low-degree tower/incidence formulation. Prime root extraction requires
`p <= 1,000,000`; binary shape construction requires field degree at most 31
and dimension at most 8. Extension fields, wide 83/130-bit targets, arbitrary
nonlinear binary inventories and `m>2` are not supported by this solver path.
Unsupported requests fail explicitly; no smaller substitute is run.

Each candidate must first solve a known decomposable positive control **in
the target prime subgroup**, checked by multiplying its point by the recorded
prime order. A base whose finite two-point sums never reach that subgroup is
retained as an unqualified failure. The finite search is counted in setup
point operations and remains under the candidate deadline; it is not free.
Completed records declare `positive_control_scope: target-prime-subgroup`.
The earlier source snapshot used any finite curve-point sum for its control;
its sealed records keep that historical scope. Upgrading changes executable
bytes, so resume requires the original binary as documented below. Random
train/holdout probes record independently checked finite-inventory truth.
Every accepted F4 root satisfies the original system; every reported
decomposition must pass actual point addition using the recorded inventory.
Only training witnesses enter the cofactor-projected relation matrix over its
prime subgroup modulus. Holdout/control rows do not affect training rank.
This validates relations, not a recovered discrete log.

`observed_solving_degree` is the maximum input degree and productive F4 step
degree over that solve's substitution tree. Refutations, successful
decompositions and exhausted solves are distinct. The best successful degree
uses training probes only. These are bounded procedural diagnostics, **not
certified degree of regularity**. No algebraic-closure certificate is produced.
Negative verdicts can use finite-field substitution/enumeration as well as F4;
their observed negative solving degree is not a certified algebraic refutation
degree. `certified_refutation_degree` stays null too.
`--max-degree` limits F4 critical-pair degree; it does not reduce the degree of
the original membership equations, which is retained in the observed diagnostic.
`certified_degree_of_regularity`, `total_cost_winner` and
`full_pipeline_speedup` remain null. The advisory forecast of the next section
is labelled as such wherever it is written.

## Degree-of-regularity forecast and cost triage

Every solve also feeds an **advisory degree-of-regularity forecast** for its
candidate (`crypto_lib::cryptanalysis::dreg_forecast`, schema
`dreg_forecast/v1`). It is written beside the measurement and never changes
what the sweep does: no candidate is stopped, skipped or shortened because of
it, and every candidate still runs its frozen budget. It exists so that a
reader can see, after a handful of relations, where a cell is heading and
discard a hopeless one earlier in the *next* plan.

The estimator treats each solve as one draw of the solving degree `D` of a
random target's system. Decided solves (verified decompositions, refutations
and algebraic solves without a point witness) observe `D` exactly; exhausted
solves observe only `D > c`, where `c` is the highest Macaulay degree F4
completed (one lower when a deadline interrupted it). The Kaplan–Meier
product-limit estimator of `S(d) = P(D > d)` is the maximum-likelihood
estimate under that right censoring; Greenwood's formula gives its standard
error. The **predicted degree of regularity** is the median of the estimated
distribution, with a 95 % band from the `±1.96·se` envelope; `>bound` means
the median lies above `--max-degree`. The same estimate restricted to the
decomposable targets forecasts the degree the relations themselves cost. A
prior of one pseudo-observation, half at the **semi-regular degree** of the
system shape (Bardet–Faugère–Salvy; the Boolean series
`(1+t)^v / Π(1+t^{d_i})` for binary systems, `Π(1−t^{d_i}) / (1−t)^v` for the
prime membership systems, field equations excluded) and half uniform, keeps the
forecast defined before the first solve and washes out as solves accumulate.

For Boolean `m = 2` binary-subspace candidates of shape `coordinate`, `gp`,
`scaled` or `random` with `n ∈ {11, 13, 17, 19, 23, 29, 31}` and `2 ≤ k ≤ 8`,
the point half of the prior sits at a **calibrated degree** instead
(`src/cryptanalysis/dreg_prior_table.rs`, `dreg_prior_table.json`): the mode
of the exact MutantXL solving degree over 40 systems per cell, measured in
ml-cryptanalysis `experiments/dreg-prior-calibration-20261112`. There, leaving
each `n` out in turn, it cut the prior's log-loss from 2.075 (semi-regular
point) to 0.833, and the point equalled the realised degree on 88.3 % of
systems against 29.7 %. MutantXL is a calibrated F4 proxy (10 of 11 control
cells), not F4. The forecast names the calibration in `prior_source`. Every
other candidate keeps the semi-regular point.

For binary-subspace candidates of dimension `k ≥ 7` that the calibrated table
does not cover (other shapes, such as `frobenius`, `symmetric`, `small-order`,
`mixed` and `tracezero`), the point is instead `min(semi-regular degree,
effective degree)`. The effective degree is the Boolean semi-regular degree of
the system left after eliminating the `n − dim(V·V) + 1` affine equations the
factor base guarantees at degree 2 (`dreg_forecast::effective_degree`,
`forecast::affine_falls`, computed from the persisted dump, so a replay matches
its record). In ml-cryptanalysis `experiments/dmut-mechanistic-20261114` it was
never below the measured MutantXL solving degree on any of 15,543 systems with
`k ≥ 7`, including 640/640 pre-registered fresh systems at n = 47–61; below
`k = 7` it failed on 44 small systems, so it is not used there. It is a forecast
point, **not a bound** `[pcc:unverified]`: a target with four or more
decompositions in `V × V` provably has solving degree at least 3, and such targets
exist with effective degree 2 at every `k` (12 constructed at n = 31–61, all
confirmed by MutantXL; `experiments/dmut-mechanistic-20261114/BOUND_ANALYSIS.md`
in ml-cryptanalysis). They are rare among random targets (heuristically about
`2^(2k−1−n)` of them), and the forecaster's empirical update corrects the point
once solves are recorded.

The semi-regular degree is also the yardstick: `structural_gain` is `true`
when the whole band lies below it, `false` when it lies on or above it.

The **cost accounting** records the mean F4 field multiplications per observed
solving degree, fills unobserved degrees by a log-linear fit (two or more
observed degrees) or the dense-Macaulay column-count scaling from the nearest
observed degree (the fill is named per row), and prices one more solve at the
forecast distribution. With the relation yield (Jeffreys posterior mean of the
fraction of training solves that added an independent row) and the rows still
missing, it projects the work of the remaining relation phase and of the whole
one (`columns + 1` relations). Against the generic floor `√(π r / 2A)` in group
additions (`A = 2n` on a Koblitz curve, 2 elsewhere) it reports the
`hope_ratio_band`: floor over projected work with a group addition priced at
1, 10 and 100 multiplications. Linear algebra, system construction, inventory
and verification are not in the projection, and the band is not a §5a
comparison or a speedup claim.

The relation matrix is charged beside the solver work: after every admitted
training row the forecaster records the matrix's cumulative multiply-subtracts
(`IncrementalGauss` row operations), fits the work of the `k`-th row as
`a + b·k` from the increments (incremental elimination costs more as the rank
grows; a single total is read as linear growth through the origin), and sums
it over the rows still missing and over `columns + 1` rows. Its unit differs
from the solver's, so the combined totals
(`projected_relation_phase_work_with_linear_algebra`,
`hope_ratio_band_with_linear_algebra`) price one row operation at a recorded
`price_in_solver_units` (default one), an assumption the record names. The
advice reads the combined band when linear algebra was observed.

`advice` is given after four real solves: `hopeless_at_bound` when even the
optimistic edge of the band puts the median above `--max-degree`; `doubtful`
when the projected relation phase exceeds the rho floor even at 100
multiplications per group addition, or the band shows no structural gain;
`promising` when it undercuts the floor even at one multiplication per group
addition; `undecided` otherwise. `relation_trend` records the solving degree
of each successive relation with the Pearson correlation of index and degree,
so a cell whose relations get harder as the matrix fills is visible.

Where it appears:

- `Info:Regularity forecast:` lines after every trial, and a `forecast` event
  in `events.jsonl` with the compact view;
- `forecast` on every `*.result.json` trial record (the view after that solve)
  and `independent_rank`;
- `degree_of_regularity_forecast` (the full record: survival curves, work by
  degree, projection, trend) in `result.json`;
- `forecast` on every candidate of `summary-NNNN.json`, recomputed by the
  supervisor from the attempt's records, for interrupted and capped attempts
  too, with `forecast_replay_matches_worker` on completed ones; and
  `triage`, the candidates ranked by advice, predicted degree and projected
  work;
- `factor-base-sweep triage --run DIR [--out FILE]`: the same ranking from the
  records on disk, at any time, including beside a live sweep. It takes no
  lock and launches nothing; records still being written are counted as
  unreadable, never guessed.
- `factor-base-sweep refine --run DIR --out next.json [--drop
  hopeless_at_bound,doubtful] [--seed-count K] [--dimensions 3,4] [budget
  flags]`: the next plan from the triage. A candidate whose latest attempt
  was inapplicable, or whose forecast has at least four solves and an advice
  in `--drop`, is dropped; the rest are kept and expanded over consecutive
  seeds and the dimensions given; budgets are inherited unless the tuning
  flags change them. The provenance (`next.refine.json`) lists every kept and
  dropped candidate with its advice and reasons. It runs nothing and fails,
  rather than writing an empty plan, when it would drop everything. The
  `dreg-triage` skill (`isogeny-labs/workspace:.agents/skills/dreg-triage/SKILL.md`) describes the
  plan → run → triage → refine loop under the repository's rules.

`certified_degree_of_regularity` stays null everywhere. The forecast is a
statement about the observed solving-degree distribution of this solver
procedure on this cell's probes, not an algebraic certificate.

The same forecaster runs inside the ecbench `ic.pipeline` (every algebraic
oracle's solver calls, written on the record's `solver` block) and the N83
summand sweep cell (`examples/n83_msweep_cell.rs`, Gröbner engines); see
[FRAMEWORK.md](../FRAMEWORK.md), "Degree-of-regularity forecast".

## Records, resume and verification

```sh
factor-base-sweep run --out runs/my-bases --resume
factor-base-sweep verify --run runs/my-bases
```

Resume requires the **same executable bytes and frozen plan**. It verifies
the recorded `F4_*` solver environment too; changing those overrides refuses
resume. Ratios to a candidate retained from an earlier resume segment are
marked explicitly, since host and load conditions can have changed. It verifies
sealed attempt hashes and skips finished attempts, including recorded failures
and caps. It retains an interrupted attempt and starts a new numbered attempt;
it never overwrites a completed inventory or transcript. To change budgets,
seeds or executable, start a new output directory. Concurrent writers are
refused. A torn final event-log line is preserved and requires explicit
recovery; it is never silently truncated. Exit zero means orchestration
finished; inspect each candidate's outcome in `summary-NNNN.json`.

The output retains `manifest.json`, durable `events.jsonl`, write-once
summaries, and each candidate's numbered attempts. Completed attempts include:

- exact ordered signed point inventory and native FB1 identity (`base.json`);
- recipe, explicit basis words, FBM1 measurement identity and an order Merkle
  root bound to the number of points (`derivation.json`);
- signed point-to-column/coefficient lookup (`lookup.json`);
- every exact system, target, verdict, degree/resource counters and verified
  witness, plus polynomial support, F4 matrix work, decomposition success,
  training rows and independently replayable rank gains;
- captured worker stderr and SHA256/lengths of every attempt artifact.

These hashes detect changed files; they are not an authenticated digital
signature or a regularity certificate. `verify` additionally reconstructs the
native inventory, recipe, FBM1 and order root, checks systems, replays point
witnesses and the projected relation matrix. It does not rerun F4 or certify
the solver's negative verdict independently beyond the finite point census.

Each candidate has a supervisor deadline covering construction and solving.
Linux workers also have an address-space limit and die if their supervisor
exits. Other platforms report address-space enforcement unavailable. The
matrix threshold is enforced by killing the worker on an observed over-budget
F4 matrix event; it is asynchronous, not an allocation-time memory bound.
Timeouts, caps and unqualified positive controls never count as refutations.

The historical #1898/#1975 evidence, store objects and #1963 draft experiment
card are untouched. This CLI introduces no S3 operation or research campaign.
