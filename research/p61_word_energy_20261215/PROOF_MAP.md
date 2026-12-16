# Proof map for the finite word model

The [interval argument](../p61_interval_m7_20261215/REPORT.md) uses a restricted language to give a lower bound on the full target support. The [energy model](../p61_interval_expectation_20261215/Interval.lean#L309-L329) had both inequalities as fields. The [lift proof](../p61_lift_mean_20261215/REPORT.md) only addressed the mean. The [projective study](../p61_projective_degree_20261215/REPORT.md) gives a numerical degree implication. This study separates the finite counting steps from the correspondence with the true curve and the geometric proof of the local ceiling. [pcc:unverified]

| Step | Modules | Input or tool |
|---|---|---|
| Ordered pairs and support | Words, Coverage | Mathlib fiber counts and Cauchy-Schwarz on natural numbers |
| Matching | Pairing, Energy | Involution, cleanliness, permutation count |
| Prefix counts | Growth, Rule | Finite dependent sum and injectivity of appending a letter |
| Model | Weights, Model | Clipping theorem from the interval study |
| Signed alphabet | Lifts, Assemble | Actual roots from the lift study and no zero root |
| Population | Residual, Joint | Fiber partition, earlier projective bound and two Hasse estimates |
| Projection | Two, Projection | Normalized signed coordinates and at most two keys per image |
| Scope check | Certificate | Projective arithmetic data with free local parameters |
| Controls | Examples, word_control.rs | Finite reductions and independent enumeration |

The shared knowledge base executable was unavailable. The [earlier inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) records the CryptoLean comparison. The [pinned sources](sources.sha256) include the prior proofs. The new scripts use the public Mathlib package only. [pcc:unverified]
