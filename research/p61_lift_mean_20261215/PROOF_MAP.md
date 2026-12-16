# First moment proof plan for PR #8418

**Instance.** The [two-trace calculation](../p61_interval_moments_20261215/REPORT.md) is a paper argument in #8400. Its Lean endpoint takes the lift mean as a premise. The [population record](../p61_interval_population_20261215/Population.lean#L222-L236) still needs that premise. The shared knowledge base executable was unavailable. The [prior inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) covers CryptoLean. The relevant finite-field tools are in Mathlib. [pcc:unverified]

| Step | Existing source | Obligation |
|---|---|---|
| 1. Lift definition | Mathlib quadraticChar and finite sets | Count the square roots of the scaled cubic literally. |
| 2. Square fibers | quadraticChar_card_sqrts and finite sum over fibers | Reindex the parameter sum at every nonzero label. |
| 3. Reciprocal | Equiv.divLeft₀ and quadraticChar_sq_one' | Substitute the reciprocal label and account for the two omitted zero entries. |
| 4. Trace | Mathlib pointEquiv, finite cardinalities | Connect the two character sums to actual point counts on the two models. |
| 5. Mean | Integer inequalities, finite sums, FirstMoment.weightFloor | Use the two squared Hasse inequalities as explicit inputs. Check the mean in rational arithmetic for a full list of models. |
| 6. Controls | Finite prime fields | Test small cases with both signs and a zero correction. Replay and audit the local theorems. |
| 7. Public curve | Lucas-Lehmer, literal coefficients and labels | Certify the field, nonsingularity and interval. Keep the integer trace limits before dividing by the number of scalings. |

The [earlier cubic point-count proof](https://github.com/isogeny-labs/crypto/blob/60ad732a386f0f826ab32bbbf911c40adf1870f5/research/quadratic_twist_count_audit_20261114/lean/CubicTwistCount.lean) works through an equation-count library and separate small-characteristic certificates. Here the specialization uses Mathlib's elliptic point equivalence for these two cubics. Hasse's theorem itself is a named external input. No counting algorithm or cost measurement is involved. [pcc:unverified]
