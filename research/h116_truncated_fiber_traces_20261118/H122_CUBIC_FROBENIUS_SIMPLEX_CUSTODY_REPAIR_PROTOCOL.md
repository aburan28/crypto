# H122 cubic Frobenius simplex custody-repair protocol

Custody protocol ID: `H122-CUBIC-FROBENIUS-SIMPLEX-CUSTODY-REPAIR-002`

Scientific protocol: `H122-CUBIC-TRACE-TORSOR-FROBENIUS-SIMPLEX-001`

Status: frozen after qualified run `49087268497` failed before scientific
execution and before any H122 candidate or control statistic existed.
[pcc:unverified]

## Purpose and immutable boundary

This successor repairs only the hosted checkout dependency closure.  It does
not change the scientific protocol, panel, seeds, producer, verifier, mutator,
Lean theorem, scorer, null schedule, controls, decision gate, or source gate.
The eight scientific source blobs and source-gate SHA-256 must remain exactly
those accepted by the original contract.

The new dependency is the already-existing repository file
`src/hash/sha256.rs`, imported by the three frozen Rust sources.  Bind it as:

```text
git blob  9566e3de448e21ff98811cfc4c6992ff3448962e
sha256    2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf
```

## Repair

Add `/src/hash/sha256.rs` to the contract and build sparse-checkout lists.
The contract must verify its SHA-256 and Git blob before the build job.  The
build job must also verify the checked-out dependency before compiling.

No vendored copy, changed import, alternate hash implementation, changed Rust
source, or fallback checkout is allowed.

## Pre-launch qualification

Before merge, reconstruct the declared sparse checkout in a fresh temporary
worktree and require:

1. every path named by the workflow exists;
2. the source gate and dependency hashes pass;
3. all three frozen Rust programs compile with Rust `1.100.0` when available;
4. all three `--self-test` invocations pass; and
5. the frozen scientific paths have the same Git blobs as run `49087268497`.

If the local environment lacks the pinned compiler, hosted PR checks may
satisfy items 3--4 only if the exact sparse list is exercised.  Items 1, 2,
and 5 remain mandatory locally.

## Launch and decision rule

Merge the custody result and repair first.  Confirm that no run under custody
protocol 002 exists.  Dispatch the workflow exactly once with `--ref main` and
record the new run ID, attempt, event, branch, and head SHA immediately.  Do
not rerun run `49087268497`, and do not use GitHub's rerun action.

The new run is qualified only if its contract sees the frozen scientific
source gate plus the dependency binding above.  Audit every job and artifact,
validate all internal manifests and mutations, and report the frozen candidate
and all controls without fitting a replacement.  Any further infrastructure,
field, trace, replay, verifier, planted-control, or mutation failure invalidates
that run and is retained as evidence.

This repair does not alter the scientific claim boundary in H122-001.
