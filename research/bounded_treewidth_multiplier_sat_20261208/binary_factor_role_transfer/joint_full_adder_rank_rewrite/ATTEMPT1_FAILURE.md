# Joint full-adder rank rewrite attempt 1: proof-control-invalid stop

Status: **INVALID_CONTROL**. No SAT/native census or multiplier score was
admitted. `[pcc:unverified]`

The exact pre-call receipt in PR #7378 was merged at
`31f48f1ae73a667cc6be1cdd67ddb5d64ed21d5d`. Every bound source, tool and
runner hash was rechecked and every authorized output path was absent before
execution. The two authorized local calls then completed with runner exit 0:

| call | start UTC | finish UTC | capture wall | terminal result |
|---|---|---|---:|---|
| first | 2026-12-08T18:59:45.369467896Z | 2026-12-08T18:59:45.734845577Z | 364,332,026 ns | `INVALID` |
| repeat | 2026-12-08T19:00:13.475532432Z | 2026-12-08T19:00:13.864892568Z | 388,679,969 ns | `INVALID` |

The wall readings describe only capture practicality and are not performance
evidence. Before the first call, one shell wrapper attempt failed while opening
`results/first.stdout` because the parent `results/` directory did not yet
exist. Shell redirection failed before the runner could start, so this was not
an experiment invocation and created no authorized output. The parent
directory was created, path absence was rechecked, and only then were the two
receipt-bound commands invoked.

## Exact stop

At exact gate count `K=1`, the emitted formula has 41 variables, 213 clauses
and SHA-256
`9cb481437cd5c4b90d0204da5a01ed86f69be049148e9801b2ad99fb41020026`.
CaDiCaL returned UNSAT (exit 20) and emitted a 23-line, 152-byte textual DRAT
proof with SHA-256
`6cb5c9be77ea61f17c06493872ae6b6789ae4db10303d1fcb6759ef8f0949cc2`.

The frozen proof control checked both the complete proof and the zero-byte
proof. `drat-trim` accepted both. Its zero-byte transcript states:

```text
c UNSAT via unit propagation on the input instance
s VERIFIED
```

This is a valid checker outcome: the input CNF is already contradictory by
unit propagation and therefore needs no added DRAT lemma. The implementation,
however, required `empty_rejected == true` before it could locate an accepted
proof prefix and its rejected immediate predecessor. It consequently returned
the terminal reason `JFA5 proof boundary control` before completing the first
census cell.

This is a frozen-protocol/implementation mismatch, not a SAT, native-census,
gadget, rank or multiplier result. In particular, attempt 1 establishes no
admitted per-`K` count, no SAT/native corpus equality, no blocker-completeness
result, no candidate network, no w3/w4 score, and no family or complete
index-calculus conclusion. It neither supports nor disfavors the SAT lead.

## Determinism and custody

The complete `first/` and `repeat/` trees are byte-identical, as are the outer
stdout and empty stderr captures. Key hashes are:

- artifact manifest:
  `38188529580a40fc6630ccf3e36bee4170539cc1b6e2b1f68f2367d81413c501`;
- terminal report and summary:
  `fb84ffe89fd25d9b517dbbaf354a263eafc9f48df2007e1f70883d926b41222e`;
- outer stdout:
  `692241322e84f38581d310a1c4d8b52247db6bd33d82cd8d64f83212013a673e`;
- empty stderr:
  `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855`.

All raw artifacts are stored under `results/` in Git. No object storage was
used. The attempt-1 runner and receipt are exhausted and will not be invoked
again.

## Repair boundary

A separate, outcome-free repair protocol must be merged before any source
change or new call. The narrow candidate repair is to distinguish a
self-certifying input CNF (the empty proof is correctly accepted) from a
proof-dependent CNF (the empty proof must be rejected), while retaining
complete-proof acceptance in both cases. Checker-boundary sensitivity should
be tested independently against the already committed BTMS1 w1/k1 sentinel:
its empty proof is rejected, line 182 is rejected and line 183 is accepted by
the same frozen checker. No census threshold, gadget grammar, blocker,
mutation, score, resource ceiling, rank ceiling or width boundary needs to
change.
