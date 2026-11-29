# B2 grader preflight failure

The first frozen B2 grader attempt exited before producing any panel record.
`planted-00` sums to the identity, while `prime31.selector-relation/v1`
requires a finite affine target. The release grader returned
`"planted word sums to infinity"` in 0.00 seconds at 940 KiB peak RSS.

No natural or planted label, candidate relation, Kummer formula, or solver row
was produced. This is an input-family precondition failure, not evidence for or
against SAT, the Kummer quotient, or index calculus. The empty raw record,
stderr, command, resource record, and synthetic summary are retained in
`b2-grader/`.

Continuation requires a prospective, validity-only amendment. The admissible
rule is to scan the already frozen planted indices in ascending order and use
the first whose exact affine sum is finite. Selection may not use relation
multiplicity, formula shape, or solver outcome. The failed `00` attempt remains
part of the evidence trail. All standing is `[pcc:unverified]`.
