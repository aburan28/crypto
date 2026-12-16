# Which geometric zeros can occur in a sampled model?

15 December 2026 · [PR #8402](https://github.com/isogeny-labs/crypto/pull/8402) · [pcc:unverified]

[The degree argument](../p61_dickson_m7_20261127/PROOF_NOTE.md#count-the-signs-together) counts all zeros on moving components. The parameter sampled by [the interval argument](../p61_interval_m7_20261215/REPORT.md) omits zero and infinity. Account for those contributions, including constant components, repeated labels and disjoint branch counts. Test the bound where a naive subtraction is false. [pcc:unverified]

Use a weighted leaf per distinct label within each opposite-free word. The two words retain separate signs. Sum the corrected degree over equality patterns and reconcile independent finite computations with the required first pair of distinct labels. Recheck the upper certificates in [#8400](../p61_interval_moments_20261215/REPORT.md) and show what changes in the expected counts. Preserve all other phases. No solver, new PCC claim, timing claim or S3 access. [pcc:unverified]
