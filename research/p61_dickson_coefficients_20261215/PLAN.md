# Fixed coefficient checks for the public P-61 alphabet

15 December 2026 · [PR #8385](https://github.com/isogeny-labs/crypto/pull/8385) · plan before outcomes

Use the exact [fixture of #5289](../p61_dickson_m7_20261127/PROOF_NOTE.md) and [ordinary weights of #8383](../p61_dickson_poles_20261215/REPORT.md). Freeze the 486 lifting abscissae sorted by increasing x, numbered from 0. Orient each by the smaller positive y. Include both signs. The four public coefficients below are fixed independently of their values. This is deterministic arithmetic. No sampled inputs, seeds, tuning, discretionary extension, solve, clock measurement, comparison of performance or external services.

| Case | Group algebra coefficient of the seventh power |
|---|---|
| 0 | Identity |
| 1 | First affine point from x = 20261215 upwards, smaller y |
| 2 | Axes 0 through 6, respective signs ++--+-+ |
| 3 | Seven copies of positive axis 0 |

Require exact agreement on the points, the signed multiset count, the ordered count, the ordered count after removing pure words, and all seven raw field coefficients at z = 1 through 7. The raw z = 0 value is the integer ordered count. Case 2 must contribute at least 5040 and case 3 at least one before removal. Keep every other contribution, including a supported date point. No distribution inference. [pcc:unverified]

### Cross-checks and limits

- Use two native implementations. Compare different lift constructions, local sign conventions, canonical splits and indexing methods. Independently enumerate the ordered words on a four-axis restriction, including cancellations, repeated letters and a pure case. Check exact loop cardinalities against binomial coefficients. The report must retain mismatches and failed controls. [pcc:unverified]
- Check the two full finite identities in sequence. Per executable use at most four workers, 12 GiB of address space and a 1,200 second safety timeout. Stop on failed assertions. Full results require both unabridged traversals. Emit aggregates only. Keep the fixed outputs small enough for ordinary Git and provide a replay without S3.
- Include every translated triple, the common quadruple scan, all tag matches and the exact final comparisons in the account. Distinguish input-independent algebra, endpoint-dependent setup, the shared scan and postprocessing. This check does not establish a fast evaluator. No benchmark records, release gate promotion or end-to-end timing. [pcc:unverified]
