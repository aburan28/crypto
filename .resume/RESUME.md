# Resume: crypto @ codex/p192-quartic-stagewise-large-prime-20261130

## Goal

Generate and independently replay a new stage of actual divisor relations on
the supplied P-192 plane quartic without extending the closed fixed-base or
five-anchor conic schedules. Measure tangent-relation yield, promoted columns,
rank, residual closures/nullity and complete functional cost after transport
through the retained genus-3 correspondence.

## Lead / hypothesis

The accepted conic run promoted 1,536 private quartic/P-192 columns at three
columns per rank. A tangent at each promoted point has a double known
intersection and degree-two residual, so a deterministic stagewise expansion
can lower projected-column growth to at most two per independent row. The lead
comes from Diem's staged large-prime construction (ePrint 2005/119) and
`research/p192_quartic_conic_expansion_20261129/REPORT.md`. It is confirmed at
bounded scope by at least 512 fully replayed rows, positive rank gain over 940
and no more than two new projected columns per rank. It is killed for this
scope by missing that gate or any arithmetic/replay mismatch.

## Spec

Protocol:
`research/p192_quartic_stagewise_tangent_20261130/PROTOCOL.md`.
Deterministic manifest:
`research/p192_quartic_stagewise_tangent_20261130/seed-manifest.json`.
Published source base: `2e25a4371a` in merged PR #5812; control audit merged
in PR #5816; ledger note merged in PR #5820; acceptance gate merged in PR
#5823; capacity/result continuation PR #5830. Tracking PRs #5806 and #5809
auto-merged earlier records. Frozen hashes are model `38df7f...540`,
accepted base `2d774d...500`, backmap `72f2b7...129`, accepted conic result
`d715ce...bb1`. Curve is OpenSSL `prime192v1`, subgroup order
`6277101735386680763835789423176059013767194773182842284081`.

## State

The literature review, protocol, assessment, deterministic manifest, native
producer, separate GMP/OpenSSL checker and wrapper are committed. A subsequent
static audit added the promised flex, coefficient-aware duplicate/odd,
residual-root, source-ordinal and dependency-coefficient controls. Both workers
compile under strict C++17 warning gates; wrapper syntax and JSON checks pass.
The official checkpoint gate failed because this runtime has no AWS profile,
checkpoint upload token or token file. The condition is linked to
`problems/quotient-target-calibration-checkpoint-gate.md`. No scientific run
has started and no tangent outcome has been observed. The
EKS/AWS route is unavailable (no executor skill or `aws` binary), so the
protocol selects the one-CPU local functional route and makes no performance
claim. Conductor and research-KB are also unavailable and recorded in the log.

## Next steps

1. From `/workspace/crypto`, push this checkpoint with
   `scripts/checkpoint.sh push` and require success.
2. Run exactly once:
   `research/p192_quartic_stagewise_tangent_20261130/run.sh research/p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json research/p192_quartic_conic_expansion_20261129/evidence/replay-20261129-v2/result.json research/p192_quartic_stagewise_tangent_20261130/evidence/run-20261130-v1`.
3. Inspect all exit/cost/stage/result/checker/replay files. If an invariant
   fails, preserve the entire v1 directory and fix only the implementation;
   never tune the schedule from the outcome.
4. Update this checkpoint, commit accepted evidence, write RESULTS/REPORT,
   render the required visual/PDF, run repository gates and update PR #5830 or
   a continuation result PR if automation merged it.

## Runs in flight

none

## Stop and success conditions

One deterministic run, one pinned CPU, 1 GiB per process, 600 seconds per
build and 7,200 seconds per worker. Process all 1,536 sources and stop on the
first invariant mismatch. Success at bounded relation-collection scope means
at least 512 admitted rows, every KM/P-192/checker/replay gate passing, positive
rank gain over 940 and new projected columns no greater than twice rank gain.
Any other outcome is retained exactly; a null closure is not a universal
negative result. No target recovery or rho claim is part of this gate.

## Open questions

Whether any tangent residual is reused, produces a one-large-prime row, or
creates residual nullity is deliberately unresolved until the frozen run.
Independent signature/PCC standing and scaling beyond the 1,536-source prefix
remain separate obligations after a successful functional replay.
