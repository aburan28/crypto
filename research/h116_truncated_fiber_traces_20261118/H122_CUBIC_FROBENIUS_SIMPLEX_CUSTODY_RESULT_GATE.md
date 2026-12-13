# H122 cubic Frobenius simplex custody result gate

Scientific protocol: `H122-CUBIC-TRACE-TORSOR-FROBENIUS-SIMPLEX-001`

Qualified GitHub Actions run: `49087268497`, attempt `1`, workflow run number
`1`, at merged-main revision
`7c0d44e7f57f504fe54f7e41394d4394be78155d`.

Outcome: **`INFRASTRUCTURE_FAILURE_BEFORE_SCIENTIFIC_EXECUTION`**

Evidence status: `[pcc:unverified]`

## Requested scope and actual execution

| requirement | status | evidence |
|---|---|---|
| dispatch the frozen workflow exactly once from `main` | complete | zero earlier H122 runs; run `49087268497`, event `workflow_dispatch`, attempt 1 |
| bind the merged frozen source | complete | contract job `150995576681` passed the source gate at the exact merge SHA |
| compile and self-test the three frozen Rust programs | failed | build job `150995636301` could not resolve the shared SHA-256 source |
| execute two producers and compare retained output | not attempted | build failed first; run job `150995719418` was skipped |
| execute two independent verifier runs | not attempted | no producer output exists |
| reject five semantic mutations | not attempted | no producer output exists |
| report the candidate and all frozen controls | blocked | no scientific execution or result file exists |
| retain and audit every hosted artifact | complete | GitHub artifact API reports `total_count=0`; upload and run jobs were skipped |
| fit no replacement after inspection | complete | no candidate or control was evaluated and no replacement was fit |

## Exact failure

The contract job passed.  The pinned Rust `1.100.0` installation also passed.
The first `rustc` command then stopped with exit code 1:

```text
error: couldn't find file `research/h116_truncated_fiber_traces_20261118/../../src/hash/sha256.rs`
 --> research/h116_truncated_fiber_traces_20261118/h122_cubic_frobenius_simplex.rs:3:1
3 | mod sha256_impl;
```

All three frozen programs import `../../src/hash/sha256.rs`.  The file exists
in the exact run commit as Git blob
`9566e3de448e21ff98811cfc4c6992ff3448962e` with SHA-256
`2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf`,
but the build job's sparse-checkout list did not include it.  This explains
the compiler failure without modifying or interpreting scientific output.

## Complete hosted custody

| job | job ID | conclusion | scientific output |
|---|---:|---|---|
| `contract` | `150995576681` | success | none; source contract only |
| `build` | `150995636301` | failure | none; stopped at first compile |
| `run` | `150995719418` | skipped | none |

The build artifact upload was skipped.  GitHub reports no retained artifacts,
so there are no internal manifests, mutations, ledgers, results, or custody
JSON to validate.  The exact API-derived run and job receipt is retained in
`H122_CUBIC_FROBENIUS_SIMPLEX_CUSTODY_FAILURE_49087268497.json`.

## Scientific boundary

Run `49087268497` provides no candidate matches, control matches,
exceedances, empirical p-value, operation costs, replay comparison, verifier
receipt, or mutation result.  It is neither a positive nor a negative test of
the cubic Frobenius-simplex hypothesis.  It establishes no scalar recovery,
ECDLP algorithm, generic applicability, subexponential runtime, or speed
improvement.  The H122 scientific requirement remains open. [pcc:unverified]

No rerun of attempt 1 and no replacement candidate is admitted.  A successor
must have a new custody protocol identity, bind the missing dependency, test
the sparse-checkout dependency closure before launch, retain the frozen
scientific source bytes, and dispatch exactly once after merge.
