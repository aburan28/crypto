# Resume: PKM Kummer complete-solve batched-row study

## Goal

Establish or falsify a reproducible cold end-to-end speed improvement for the
PKM Kummer-base pipeline on authorized public toy curves. Both arms must solve
the same targets, include every pipeline phase, and independently verify the
recovered scalar with `[k]G = Q`.

## Lead / hypothesis

The committed 2026-10-13 PKM cohort uses `rootfind-mitm:m=3`, whose row points
are evaluated with scalar affine additions. The already-integrated
`rootfind-mitm-prime-batch:m=3` evaluates the exact same rows in blocks sharing
one inversion. Plain prime-abscissa evidence reports identical witnesses and
charged additions with fewer inversions and lower wall time. The frozen study
tests whether that mechanism reduces the complete PKM Kummer-base solve.

## Spec

- Branch: `codex/pkm-e2e-speedup-20261204`
- Draft PR: #6839 (tracking PR #6816 and protocol PR #6836 merged)
- Protocol: `research/pkm_e2e_batch_20261204/PROTOCOL.md`
- Development spec: `research/pkm_e2e_batch_20261204/SPEC-p24.json`
- Held-out decision spec: `research/pkm_e2e_batch_20261204/SPEC-p28.json`
- Frozen commit at checkpoint creation: `e6102fa57a`
- Backend: native Iso Lab EKS Spot L2, 2 vCPU, 8 GiB, 30-minute deadline,
  USD 1.50 total ceiling, at most one reconciled retry.
- Research KB: wrapper and four queries returned `research-kb: no executable
  found; set RESEARCH_KB_BIN or put research-kb on PATH`; repository evidence
  and the PKM/Semaev primary sources are recorded in the protocol.
- Conductor and the `isolab-eks` skill are not installed in this runtime.

## State

The `/goal` is pinned in `docs/ACTIVE.md`; blocker follow-up draft PR #6839 is open. Prior art,
the current Rust code and the historical PKM harness were audited. The protocol
and two specs were committed and pushed before any build or run. No benchmark,
warmup or timing has started and no speed improvement is claimed.

The direct comparison is `rootfind-mitm:m=3` versus
`rootfind-mitm-prime-batch:m=3` on identical `prime-kummer` bases and target
streams. `scalar-aa` measures wall noise and `mitm-sanity` is a non-decision
historical comparator. The held-out p28 cell alone decides the claim.

After three consecutive goal turns returned the same missing checkpoint and
qualified-run access, the automated goal was stopped as blocked on 2026-12-04.
This is not a scientific stop or negative result; resume from this note without
changing the frozen inputs when the external access is restored.

## Checks completed before the run

- JSON syntax checks passed for both specs.
- `git diff --check` passed before the protocol commit.
- Repository pre-push research gate passed for commit `e6102fa57a`.
- No Rust compilation or ecbench plan has run yet because this environment
  initially had no Rust toolchain.
- The repository-wide benchmark gate has 158 inherited failures on unchanged
  `origin/main`; no historical record was edited.

## Next steps

1. Run `scripts/checkpoint.sh push` and `scripts/checkpoint.sh gate`. Stop if
   either fails.
2. Install a user-scoped Rust toolchain for development only; record versions.
3. Run the focused `rootfind-mitm-prime-batch` parity test and use `ecbench
   plan` to validate both frozen specs. These are development checks, not the
   experiment.
4. Initialize the required `bench.record/v1`; verify EKS caller, budget,
   native-L2 route, image/source identity and publication receipt.
5. Run p24 once under the frozen seven-round plan. If parity/correctness fails,
   stop. Otherwise run the held-out p28 plan unchanged.
6. Download and hash-verify payloads, replay every record, independently verify
   every scalar, compute paired bootstrap and A/A intervals, and publish the
   measured result or negative with a graph and inspected PDF.

## Runs in flight

None. No scientific run, warmup, benchmark process, EKS job or background
process has started.

## Stop and success conditions

Stop on any checkpoint, publication, budget, image, native-L2, replay, custody,
scalar-verification or equal-charged-work failure. Do not run a local timing
substitute. The narrow result succeeds only if every held-out p28 paired solve
completes and verifies, charged additions are exactly equal, the candidate's
paired total-wall median and 95% upper bound are below 1, and the reciprocal
gain clears the scalar/scalar A/A noise band. Otherwise publish an
inconclusive result or measured negative without changing the frozen inputs.
