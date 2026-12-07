# Resume: P-192 DP rho parallel wall time on Iso Lab L2

## Goal

Run the frozen workspace amendment-v4 study (`dp_parallel_manifest.json`, byte-identical
scripts) once on an Iso Lab L2 worker and compare it with the L0 KVM run, under
`research/p192_dp_wall_isolab_20261204/PROTOCOL.md` (amendment v5, predictions P1-P6).

## Frozen scope

Study inputs are pinned by `research/p192_dp_wall_isolab_20261204/study.sha256` and checked
again by `build-bundle`. Runtime: `python:3.13.18-slim` by digest, `requirements.lock`
(cypari2 2.2.9, PARI 2.19.1). Do not edit the study scripts or the manifest; a change needs
a new amendment.

## Execution boundary

One L2 command Job: c8a.2xlarge, 4 CPU (requests = limits), 4Gi, 1800 s, zero retries,
launched once. Owner budget USD 5.00 in total over all attempts.

## Stop conditions

Stop before publication or launch unless the official checkpoint succeeds, live budget
receipts show at least USD 5.00 headroom, and the cpu-l2-spot pool admits 4 CPU / 4Gi.
Never resubmit a failed or ambiguous launch without a new owner decision. Any integrity
failure (I1-I4) means no measurement is reported; keep the partial payload.

## Next

Copy the payload to the workspace study, score P1-P6 from `comparison.json`, produce the
report, graph and PDF, and add the results-index record (isogeny-labs/workspace#317).
