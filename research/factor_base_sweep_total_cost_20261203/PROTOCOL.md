# Matched local prime-field factor-base cost calibration

Status: preregistered local L0 diagnostic. The canonical
`experiment-protocol` checker is encrypted and unavailable in this workspace,
so this record is not represented as a validated protocol freeze.

## Question and permitted conclusion

On the repository's public 16-bit prime roster fixture, how do the three
native factor-base constructors order by independently replayed training rank
per cold operational wall nanosecond when targets, seed, budgets, F4 solver,
thread count and curve are matched?

The run may report the observed ordering and the leading measurements at this
exact L0 scope. It cannot support a speedup, a portable operation-count claim,
or a complete-DLP promotion. `total_cost_winner` and
`full_pipeline_speedup` must remain null. Raw decomposition multiplicity and
peak F4 memory remain null because the instrument does not observe them.

## Frozen instrument and arms

- Source: the first commit on PR #6699 that contains this protocol and the
  total-cost instrumentation.
- Executable: `target/release/factor-base-sweep`, SHA-256 recorded before the
  run and again in the native run manifest.
- Rust: 1.98.0, locked release build, one worker thread.
- Plan: `plan.json`; seed 11781661; 12 training targets and 8 holdouts per arm;
  maximum F4 degree 8; 60-second candidate cap.
- Arms, in fixed order: abscissa baseline A, Kummer, isogeny-derived,
  abscissa A/A repeat. The repeated baseline brackets order drift. The fixed
  order is disclosed and prevents a timing speedup claim.

All arms use the same curve fixture and target derivation. The worker runs a
known decomposable positive control in the target prime subgroup before each
arm. Every train and holdout target receives an independent exhaustive
finite-inventory truth census; solver refutations that contradict it fail the
run. The supervisor independently reconstructs the inventory, point witnesses,
relation rows, rank gains and cost aggregates.

## Metrics and accounting

Primary diagnostic: `training_independent_rank /
relation_phase_work.total_charged_work`, where the denominator is cold setup +
positive control + productive training in operational wall nanoseconds.
Holdout work is reported but not charged to productive rank. Trial totals are
the sum of exclusive target-generation, truth-census, system-construction,
solver recursion/final-filter, witness-processing and relation-matrix spans.

Report beside it:

- maximum successful solving degree;
- exact input polynomial support;
- F4 matrix events and nonzeros;
- decomposition attempts, verified successes and success probability;
- replayed incremental relation-rank gains;
- native F4 field multiplications, point-coordinate comparisons, verification
  group operations, root-evaluation field multiplications and relation row
  operations; and
- null raw decomposition count, null peak F4 memory, and incomplete symmetric
  cross-unit native pricing.

The native summary orders arms by the primary diagnostic but marks every row
`promotion_eligible: false`.

## Controls, stopping and validity

- Positive control: the built-in target-prime-subgroup two-point witness must
  solve and verify for every arm.
- Negative/correctness control: exhaustive finite-inventory truth must agree
  with every completed solver verdict; original equations must accept every
  returned algebraic root.
- A/A: the first and last arms have the same constructor and seed. Their
  difference is reported as the local order/noise observation.
- Fixed stopping: every arm attempts exactly 1 positive control, 12 training
  targets and 8 holdouts unless the 60-second candidate cap or a declared
  resource/error stop fires. Failures remain in the run.
- No tuning, retry, arm deletion or seed change after data inspection.
- The run is invalid if native replay fails, any positive control fails, the
  plan/binary hash differs, or a trial cost does not reconcile.

## Preflight and run route

The focused release unit suite and the binary/prime CLI replay test must pass
before the run. `.resume/RESUME.md` and `scripts/checkpoint.sh gate` must bind
the exact source. The run is local because the user explicitly requested a
local prime-field calibration. It is recorded through `tools/benchrec.py run`
when that recorder accepts the study; any recorder or protocol-checker blocker
is retained rather than bypassed.

The report must include the native summary, raw record paths, host manifest,
flow counts, an evidence-linked graph and a PDF. No complete-DLP benchmark is
launched unless a candidate produces a replay-verified complete cold
single-target DLP record in a shared calibrated operation unit; this sweeper
does not implement that pipeline, so promotion is expected to remain null.
