# Prime31 Kummer/S3 SAT protocol amendment 2

Frozen 2026-11-29 after preserving the first B2 grader preflight failure and
before any successful B2 grader output, selected B2 relation, Kummer formula,
or solver row.

## Observed input precondition failure

The base protocol fixed `planted-00` at every rung. At B2 its exact eight-point
sum is the identity. The typed relation schema requires a finite affine target,
so the isolated grader exited before emitting any label or panel record. The
failed command, empty record, stderr, resource record, summary, and decision
are preserved under `results/kummer-git-only-20261129/b2-grader/` and
`B2_GRADER_PREFLIGHT_FAILURE.*`.

No candidate relation, formula, or solver row existed when this amendment was
frozen. This amendment is therefore an input-validity repair, not a response to
candidate performance.

## Superseding planted selection rule

At each B2/B3/B4 rung, scan the already frozen planted indices `00` through
`07` in ascending order. Select the first index whose exact planted affine sum
is finite. Record every earlier identity-valued index as invalid for the typed
finite-target panel. If no finite planted index exists, stop the campaign.

Selection is allowed to inspect only whether the exact sum is finite. It may
not inspect relation multiplicity, solver formula, solver status, conflicts,
decisions, propagations, time, or memory. The isolated grader must use a finite
natural relation only as its slot-domain template, record invalid planted
indices, and query every finite planted target normally. The selected planted
case must have nonzero isolated multiplicity and its known construction must
replay independently, as before.

The lowest-natural-negative rule is unchanged. The base protocol's no-retry
rule still applies to every solver row; the failed B2 grader preflight is not a
solver retry and remains permanently visible.

All correctness gates, solver arms, resources, order, growth thresholds,
holdout status, stops, custody, and claim boundaries are unchanged. Standing
remains `[pcc:unverified]`, `registered=false`, and
`checkpoint_s3_admitted=false`.
