# From finite trial charges to expected time

15 December 2026 · [PR #8404](https://github.com/isogeny-labs/crypto/pull/8404) · [pcc:unverified]

[The finite argument](../p61_interval_expectation_20261215/REPORT.md#applying-a-finite-result-to-retries) gives a common cost bound for complete trial books. It leaves open how to apply them to a process without a fixed stopping time. The [round audit](https://github.com/isogeny-labs/crypto/blob/0800def83e84bb3bbd27895a4a24b667a2ac1633/research/prime_cube_threshold_20261207/ROUND_COST_AUDIT.md) explains why success probabilities alone do not settle this. [pcc:unverified]

Use finite rational masses at each time. Conserve the initial mass and every subsequent split between stops and survivors. Assign each live state a fixed charge account. At each horizon require a finite book with the usual complete outcome masses and local upper prices for the actual work up to that horizon. The account check must fail for unassigned states and for an overdrawn account, even if other accounts have money left. [pcc:unverified]

Prove the truncated expectation identity including unfinished paths. Carry the uniform constant through all horizons and specialize the arithmetic conditions to P-61. Check the result against a distribution with unbounded support and one with missing eventual completion. Give an offline replay and state what remains outside Lean. No executable solver, PCC claim or timing estimate. [pcc:unverified]
