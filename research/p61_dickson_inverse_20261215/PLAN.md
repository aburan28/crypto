# Inverse certificates on a Dickson grid

15 December 2026 · [PR #8389](https://github.com/isogeny-labs/crypto/pull/8389) · Frozen before running the new checks

Start from the public [geometric zero test](../p61_dickson_implicit_20261215/REPORT.md) and the [fixed panel](../p61_dickson_coefficients_20261215/panel.csv). Test algebraic ways to certify a miss. Use ordinary rank over a three versus four coordinate split. Distinguish exact separated inverses from structured calculations and from interactive verification. No DLP software, performance measurement, S3 access or new target. [pcc:unverified]

## Questions and falsifiers

- For a fixed anchor, let the two remaining triples range over unordered triples, omitting three copies of the anchor. At the anchor abscissa predict twice the root multiplicity of each seven-term form is the inner product of the two signed four-letter frequency vectors obtained by appending the anchor. Test every entry. Check for equal vectors and test strict diagonal inequalities exactly where vectors differ. A single mismatch rejects the proposed generic rank proof. [pcc:unverified]
- For every prime from 31 through 1023 congruent to minus one modulo 16, use the four roots of the fourth Dickson polynomial in increasing order. On the family with linear coefficient minus three, take the first positive constant less than the characteristic with nonsingular cubic having no field root, separately for two and four lifting coordinates. Omit an empty class. Use all four anchors. Include repetitions and all rational affine endpoint abscissae. Compare two independent calculations of root orders and ranks. Count all ordered tuples except constants for the zero test, allowing symmetry reduction. Keep exceptional ranks and failed hypotheses. The small family tests the algebra independently of any P-61 assumption. [pcc:unverified]
- For the named miss on P-61 test a deterministic bound via the Cauchy matrix on marked partial sums. For typical misses bound total rank loss by the degree of a cleared determinant. Use integer arithmetic with the original order and the pinned finite counts, without constructing a P-61 matrix. [pcc:unverified]
- Contrast separated rank with a compact verification procedure. Check a positive alternative and deliberate invalid claims on small controls. Charge all required inputs, challenges, witness work, unsuccessful cases and remaining stages separately. A verification bound alone cannot supply a fast search. [pcc:unverified]

Pin the inherited files by digest. Use standalone Rust and C++ with deterministic offline replay and checked builds. Keep executable address space below 4 GiB and stop a check at 600 seconds. No formal certification or end-to-end timing. [pcc:unverified]
