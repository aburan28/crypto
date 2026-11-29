# RR5 B677 Git-only execution amendment

Frozen 2026-11-29 before any B677 extraction call in this continuation. The
owner's instruction is: **“Ignore s3 for now.”** Git is the sole custody path.
This amendment replaces only the unavailable S3/EKS transport requirement; it
does not change the frozen mathematical question, fixture, requests, limits,
acceptance gates, or interpretation in `PROTOCOL.md`.

## Evidence class and authorization

Calls launched with
`PRIME31_RR5_CUSTODY=git_only_owner_override_20261129` are always labelled
`registered=false`, `checkpoint_s3_admitted=false`, and `[pcc:unverified]`.
They are local, bounded correctness experiments, not registered protocol rows.
No S3, AWS, EKS, or checkpoint command is required or permitted by this path.

The amendment authorizes exactly one call for each of these frozen rows:

1. `positive / structured`;
2. `positive / cofactor`, after the structured result is committed and pushed,
   whether or not the structured candidate completed;
3. `h0 / structured`, only if the structured positive completed, recovered its
   grader-only row, and every returned row passed independent replay; and
4. `w0 / structured` under the same condition, after the H0 result is committed
   and pushed.

No retry, replacement target, changed limit, alternative presentation for H0
or W0, split-sector solver call, parameter search, or additional B677 row is
authorized. Existing artifact directories are never overwritten.

## Unchanged experiment contract

The curve, 509-point Dickson fibre, 168-point Y7 extension, canonical signing,
positive signs `(+,-,+,+)`, H0, W0, public selector, exact cofactor reference,
and all replay and mutation gates remain frozen by `PROTOCOL.md`. The Y7 CSV
must retain SHA-256
`fc484615394ee423190747d05001cea526580fb0df0279fbcf789ab6cafc0c46`.

Every call retains degree 10, a shared 30-second candidate deadline, 20,000
construction terms, 4,096 assignments, 20,000 admitted pairs, 8,192 symbolic
monomials, 2,000,000 matrix entries, one Rayon worker, a 180-second process
limit, and a 2 GiB address-space limit. A build, degree, resource, deadline,
output, process, or forbidden-enumeration stop is incomplete or an
implementation failure; it is never converted to `Empty`.

The grader may construct and print the positive control row, but the candidate
receives only the public fixture, target, and frozen limits. Every returned row
must pass a separate integer group-law replay and the authentic RHS adapter.
Complete/Empty claims require complete native traversal and zero forbidden
branch, domain-evaluation, and fallback counters.

## Current-source bridge and controls

The historical standalone closure had drifted from current production F4. The
bridge now copies the exact current `f4_fp.rs`, `reuse.rs`, `canonical_row.rs`,
`pair_certificate.rs`, `certified.rs`, and `fp_gemm.rs`; it refreshes reviewed
whole-source pins and declares the production `libc` dependency used by current
F4 timing. Two compile-only integration omissions are repaired: the already
tracked split-selector module is declared, and its call supplies the existing
optional visitor argument. No equation, fixture, target, ordering, traversal,
or resource limit changed.

Before this freeze, the release native suite passed 46/46 tests under one
worker, 180 seconds, and 2 GiB. That includes both B8 gates, the B677 fixture and
122-variable/123-equation circuit, all five selector sectors, 476 individual
auxiliary mutations, exact replay, and eight current F4 resource controls. The
independent public example passed 8/8 tests under the same envelope.

## Custody and interpretation

Before each authorized call, `rr5_git_custody_gate.sh` requires the exact
override literal, a clean attached worktree, a published branch head or merged
commit, exact source-manifest and executable hashes, the pinned GNU Time binary,
and every bound source/protocol/runner hash. The runner preserves the preflight,
command, timestamps, stdout, stderr, process resources, parsed input/result,
exit status, source manifest, receipt, summary, and hashes in Git. Each result
must be committed and pushed before the next call.

The candidate still reports `phase_accounting_complete=false`; the build
manifest is explicitly non-hermetic; and one frozen query cannot establish a
distributional or asymptotic result. Therefore these calls cannot support a
speedup, scaling law, B31 feasibility claim, complete relation-collection cost,
or advantage over MITM, BSGS, or rho. A successful row is only bounded
correctness evidence. A failed or incomplete row is an engineering stop for
this exact implementation and envelope, not a lower bound on SAT, F4, tensor
Boolean methods, or prime-field index calculus.
