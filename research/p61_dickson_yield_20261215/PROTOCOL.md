# Sampling the image of the signed seven-sums

15 December 2026 · [#8391](https://github.com/isogeny-labs/crypto/pull/8391) · Plan before outcomes · isogeny-labs/experiment-seeds/v1

## Question and decision rule

On the public synthetic curve icv1-fp61-tm813574577-a3b71255 of [#5289](../p61_dickson_m7_20261127/REPORT.md), how many independent uniform nonidentity draws would be needed **in expectation** to obtain 487 hits if every mixed hit were recognized and credited once? Test whether the 99% interval below puts the mean below 10,000. Report the result either way, including an inconclusive interval. No inference about matrix rank or elapsed time. [pcc:unverified]

Use the smaller-y lifts of [#8385](../p61_dickson_coefficients_20261215/REPORT.md) in increasing x order, then their negatives, with IDs 0 through 971. Take **all** nondecreasing seven-letter words, allowing repetition and opposites, including pure words. Let N be binomial(978,7). The [prior count](../p61_dickson_coefficients_20261215/panel.csv) rules out an identity sum. A pure word is seven copies of one letter. Drop at most 972 endpoints from the lower support bound to allow for pure-only points. Cap the upper bound by the previously established number of legal vectors. The mixed-word equivalence allows replacement. [pcc:unverified]

## Frozen classification

Split each word into a sorted signed triple and four same-sign letters. Sort triple keys by number of negatives in the order **0, 3, 1, 2**, then lexicographically by signed IDs. Among splits of that word take the earliest triple. A remaining tie of positions within that word gives the same quadruple. At its point Q, count all indexed matches of **strictly earlier** triples and all indexed matches at this one triple. Each indexed match is one triple and one nondecreasing positive quadruple with equal abscissae after subtracting the triple from Q, as in [#8390](../p61_dickson_batch_20261215/REPORT.md). Retain multiplicities. A planted triple must have at least one match. [pcc:unverified]

Imagine breaking ties at the first matching triple by lexicographic positive quadruple IDs. Exactly one word per point then wins. The lower success indicator requires zero earlier matches and exactly one at the planted triple. The upper requires only zero earlier matches. This brackets the true indicator for each sample even if two different quadruples at that triple have the same abscissa. No extrapolation from counts of orderings. [pcc:unverified]

## Public seed manifest

- Study **yield/v1**. Only stream **yield/v1/P61/panel/i** for each replicate i = 0 through 127. Take the first public 2,048 bytes from **openssl rand -hex 2048** using OpenSSL 3.5.7. Save the 16,384-bit master as 4,096 lowercase hex digits in master.hex. Treat its bytes as independent and uniform for statistical inference. This assumption cannot be verified by replay.
- Stream splitting is direct by immutable offset, with no expansion. Stream i gets the 16 bytes at offset 16i in big-endian order. No two streams share bytes. Reject the panel without replacement on any duplicate child seed or on any child outside the largest initial interval of length divisible by N in [0,2^128). Use residue modulo N as rank in lex order starting at zero. Retain repeated ranks and points. Per-row bytes and ranks appear in seeds.csv and the identical rank stream goes to both implementations. All other phases are deterministic. The panel, program hashes, resource limits and source revision precede observations. No rerolls, adaptation, selected subsets or optional stopping.
- Conditional only on the range check, the ranks are independent uniform. The separate duplicate abort can only remove outcomes from the joint event of completing and asserting an incorrect interval. No assertion after abort. Store timeouts, failures, mismatches and changes. An interrupted check may restart from zero with the same public panel. Neither rerunning nor changing the checker adds samples.

## Inference and controls

Use exact Clopper–Pearson inversion at tail probability 1/200 for each side, rounding success probabilities outwards to a grid of 10^−9. Use the lower successes at the lower end, upper successes at the upper end. Multiply by N, adjust to mixed support as above, divide by the supplied group order minus one, then invert the limits for the mean. Separately report a one-sided lower support limit at tail 2^−32. These are separate coverage statements. Use the full 128 rows only. [pcc:unverified]

Test both programs on all 3,432 sorted words on the first four axes, compare to direct enumeration by endpoint and force artificial ties separately. Require equal per-row CSVs from independently implemented counts on the full panel. Rust uses a norm-one torus. C++ uses an inverse tree. Keep all trials, the manifest, hashes, compiler settings and controls. Use at most four workers and 14 GiB address space, one large program at a time with a 2,400 second timeout per executable. Exact equality is required. Only public fixed data, no external points, solver inputs, benchmark or S3. [pcc:unverified]
