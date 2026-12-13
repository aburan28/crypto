# H115 GitHub-custody pre-dispatch erratum

Erratum ID: `H115-FROBENIUS-KUMMER-GITHUB-CUSTODY-ERRATUM-001`

Status: frozen before the workflow is merged, before any workflow dispatch,
and before any candidate score, selected predicate, decoder result or
scientific timing is observed.

## Scope

This erratum corrects custody mechanics in
`H115_GITHUB_CUSTODY_PROTOCOL.md`. It does not change the frozen producer,
verifier, five curves, 648 predicates, 15 rows, 366 targets, seed derivation,
controls, acceptance rule, operation counters or claim boundary.

The complete randomized-control stream specification remains the one frozen in
`PROTOCOL.json`: domains `random-line` and `matched-label`, the first two
ordered `CURVES.json` entries, generator multipliers 1, 2 and 3, and replicates
0 through 7, for 96 logical streams. Each seed is the first eight big-endian
bytes of `SHA256(domain || 0x00 || curve_slug || 0x00 || multiplier || 0x00 ||
replicate)`, consumed by SplitMix64. The independent verifier implements the
same derivation. This enumeration clarifies the existing manifest and neither
adds nor changes a stream.

The first workflow version used `set -e` around the producer command. A
nonzero producer exit or GNU `timeout` status therefore terminated the shell
before it could replace the initialized `not-started` receipt with the actual
exit status, partial-output digest and final manifest. The always-upload step
could retain the initialized receipt even though the producer had started.

The same version limited the producer to one invocation inside one workflow
run, but did not mechanically exclude a GitHub rerun or a second manual
dispatch. Artifact names containing `github.run_attempt` distinguish attempts;
they do not enforce the scientific stop rule.

## Corrected custody contract

Before any producer invocation, the merged workflow must:

1. run only on `refs/heads/main` at its exact merged revision;
2. require `github.run_attempt == 1`;
3. serialize this workflow under one non-cancelling concurrency group;
4. query the GitHub Actions API with read-only Actions permission and admit
   only the earliest indexed `workflow_dispatch` run for this workflow;
5. retain a normalized admission receipt binding the workflow path, current
   run ID, attempt, indexed dispatch count and earliest dispatch ID.

The run step must disable `errexit` only around the single producer command,
capture its status immediately, restore `errexit`, and finalize the terminal
receipt before returning failure. Exit zero, a representative nonzero exit and
GNU `timeout` status 124 are exercised without scientific inputs in the
contract job. The terminal receipt records one of `success`,
`producer-nonzero` or `producer-timeout`, plus the exact status, output
presence, SHA-256 and byte count. Nonzero and timeout outputs remain censored
and are never verified as scientific results.

## Limits

GitHub concurrency and the API admission check prevent an admitted second run
under the observed Actions service state; they do not make the workflow an
external consensus protocol. If the API is unavailable or the current run is
not indexed, admission fails closed before the producer.

An `if: always()` upload runs only while GitHub still schedules steps on a
live runner. Host loss, runner termination or platform cancellation can stop
the shell before receipt finalization or prevent artifact upload. Such an
outcome is terminal missing/incomplete custody evidence and is not a scientific
result or permission to dispatch again.

The relevant platform semantics are GitHub's official workflow concurrency,
contexts, rerun and Actions REST API documentation:

- https://docs.github.com/actions/using-jobs/using-concurrency
- https://docs.github.com/actions/learn-github-actions/contexts
- https://docs.github.com/actions/managing-workflow-runs/re-running-workflows-and-jobs
- https://docs.github.com/rest/actions/workflow-runs

No candidate packet existed when this erratum was filed. The corrected
workflow remains subject to the original exact-once, zero-scientific-retry
stop rule.
