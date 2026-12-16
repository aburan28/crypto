# Can first moments suffice for setup?

15 December 2026 · [PR #8400](https://github.com/isogeny-labs/crypto/pull/8400) · [pcc:unverified]

The [earlier accounting](../p61_interval_expectation_20261215/REPORT.md) takes a lower mean weight and an upper row scale as inputs. Derive both from a much weaker hypothesis than a variance estimate. Start from the signed lift mean, using the usual trace formula on two smooth cubics. Prove an affine lower bound on the clipped weight, sum it, and apply the existing cold-work theorem. Keep the energy and cost assumptions explicit. [pcc:unverified]

For the P-61 constants retain the earlier second moment. Test a quadratic lower bound on all 421 allowed values, find a feasible law meeting it and exhibit a failure if parity is dropped. Check what remains sharp when the first moment is refined, then propagate the guarantees to the reported finite costs. Use exact arithmetic, a standalone formal replay and a separate numerical check. No curve search, PCC claim, new benchmark or S3. [pcc:unverified]
