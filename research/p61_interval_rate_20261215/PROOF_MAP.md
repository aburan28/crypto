# Proof plan for the counting rate in PR #8415

**Instance.** The [population estimate](../p61_interval_population_20261215/Charges.lean) consumes a clock on symbol lengths and a bound at divisor 42. The object to supply is a Mathlib timed machine for the seven-letter counting specification. The study uses the [published solution](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Final.lean#L132-L138) and audits dependencies because its [challenge](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L109_CountChallenge.lean#L65-L72) contains an admission. The [earlier inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) covers CryptoLean. The shared knowledge base executable was unavailable. [pcc:unverified]

| Order | Reused definitions and theorems | New obligation |
|---|---|---|
| 1. Wire | ECDLP109.enc, IntervalLength.width and Population.Frame | Match the actual length at arbitrary reduced data and actual prefix contents, including empty fields. |
| 2. Machine | TM2ComputableInTime.outputsFun, EvalsToInTime and Population.totalTicks | Bound the sum of the lengths of the supplied correct runs by the costs of their frames. |
| 3. Rate | countingRate_ge2 and Population.family | Take the rate at 42 once for a single machine. Instantiate the conditional family result, including P-61. |
| 4. Controls | Published encoding and sample lengths | Test representative frame calculations at the kernel. Recheck transitive axioms and replay local modules. |

The source theorem supplies existence. The arithmetic conclusion still needs the population hypotheses and the local phase charges. The audit must reject dependencies on any admitted statement. [pcc:unverified]

## Review of the application

The machine is chosen before the rate constant and the family parameters. An independent read of the upstream definitions and the four study files checked this order, the meaning of the step projection and the lengths of the public inputs. The [inspection log](dependencies.log) records the different dependencies of the admitted challenge, published solution and final theorem. [pcc:unverified]

| Formal statement | Scope |
|---|---|
| [Wire](Wire.lean) | The prefix contents are preserved. The proof equates lengths without assuming the budget is monotone. |
| [MachineTime](MachineTime.lean) | Bounds a sum of correct-run steps and gives a sufficient condition for the existing fee hypotheses. It does not identify the lists with a sampler trace. |
| [FamilyRate](FamilyRate.lean) | The machine and the rate at divisor 42 are supplied by the upstream proof. The same family constant applies to P-61. The population and phase prices still require evidence. |
| [RateChecks](RateChecks.lean) | Exact, finite wire lengths and a rejected prefix length. No curve-membership or time measurement is inferred. |
