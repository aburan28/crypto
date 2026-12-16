# One counting machine for the interval cost bound

15 December 2026 · [PR #8415](https://github.com/isogeny-labs/crypto/pull/8415) · [Proof map](PROOF_MAP.md) · [Axiom audit](audit.log) · [pcc:unverified]

**The rate assumption in the interval estimate now has a checked witness.** [PR #8407](../p61_interval_population_20261215/REPORT.md) took a clock as input. The [new theorem](FamilyRate.lean) supplies one correct seven-letter counting machine and one constant $C$ that work across input sizes. The population model and the cost of each phase remain assumptions. [pcc:unverified]

![Upper-bound multipliers for encoded lengths 294 through 380.](clock.png)

[Figure source](clock.svg) · [Input lengths](Wire.lean) · [Machine steps](MachineTime.lean) · [Controls](RateChecks.lean)

**At P-61**, a reduced frame needs at most 380 symbols. The counting machine therefore returns its answer within $512C$ transitions. The public point uses 307 symbols at the root and 377 with a full prefix. These give smaller ceilings of $128C$ and $256C$. The theorem gives no numerical value for $C$. [pcc:unverified]

**Why a zero answer matters.** The machine's specification covers every input. The proof charges the complete run whether the encoded count is positive or zero. There is no conditioning on successful relation collection. [pcc:unverified]

## From a correct output to a price

**The clock.** The [published solution](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Final.lean#L132-L138) gives one finite-alphabet machine $M$ at arity seven. The rate at divisor 42 supplies a constant $C$ such that for every input length $n$
$$
  M.\mathrm{time}(n)\le C\,2^{\lfloor n/42\rfloor}.
$$
The time function is a budget. The [timed output](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/Computability/TuringMachine/Computable.lean#L159-L170) includes a [step count and proof of arrival](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/Computability/StateTransition.lean#L256-L270) at the specified result within that budget. The argument uses this certified count of transitions. [pcc:unverified]

**Exact length.** A query contains a [frame](../p61_interval_population_20261215/Charges.lean#L5-L18) and a prefix of the stated length. The [encoding](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L109_CountChallenge.lean#L13-L19) uses the binary widths of $p,a,b,x,y$, five separators and all supplied prefix bits. Zero has width zero. [Wire](Wire.lean) proves equality of the actual length and the model length. An upper bound on length alone would not justify substituting into an arbitrary clock. [pcc:unverified]

**A sequence of calls.** For $h\ge1$ and $h^7\le p<(h+1)^7$, the supplied coefficients and coordinates lie below $p$. Each prefix fits in seven copies of the width of $h+1$ plus one sign bit per copy. For any list of $s$ such queries, [listBound](MachineTime.lean) and the [length calculation](../p61_interval_population_20261215/Charges.lean#L21-L35) give
$$
  \sum_i \mathrm{steps}_M(q_i)
  \le \sum_i M.\mathrm{time}(|\mathrm{enc}(q_i)|)
  \le s\,2C(h+1).
$$
This also permits repeated inputs and an empty list. The P-61 envelope improves the resulting per-query ceiling from $842C$ to $512C$. [pcc:unverified]

**What still requires a price.** The [asCosts lemma](MachineTime.lean) accepts two lists whose step counts dominate the draw and witness charges after an assumed simulation allowance. At P-61 each such list may contain at most 71 calls. This restriction is local to each charge. It imposes no cap on the total calls in a run. An implementation must justify those prices and show that the lists account for its work. [pcc:unverified]

## What follows for the family

The [joint theorem](FamilyRate.lean) fixes $M,C$ first. For every fixed pair $k,A$ controlling the polynomial and constant overheads, it then gives one $K$ for all eligible sizes. The same $K$ appears in the P-61 specialization with $p=2^{61}-1$, $h=420$, order parameter $2305843010027268529$ and zero-label parameter one. These are supplied parameters. [pcc:unverified]

**Conditional conclusion.** The [ceiling](../p61_interval_population_20261215/Population.lean#L303-L310) gives a natural $U$ with $U^3\le Kp$. It bounds the fixed-rate model's mean cost plus one-time work and all allowed finite expected charges in the variable-rate model. It makes no claim about the duration of any individual run. [pcc:unverified]

| Obligation | Evidence or remaining condition |
|:---|:---|
| Counting rate and exact wire length | Checked for one fixed machine at all sizes. |
| [Population](../p61_interval_population_20261215/Population.lean#L222-L236) | Requires the moment, support and acceptance conditions to hold for the actual model distribution. |
| Setup and online work | [Costs](../p61_interval_population_20261215/Charges.lean#L67-L73) requires bounds for construction, setup trials, draw and witness work, matrix trials and verification. |
| Correct complete run | Needs a connection to the actual sampler, retry law, algebra, recovery and verification. |

**Where the other results apply.** [PR #8412](https://github.com/isogeny-labs/crypto/pull/8412) analyzes the transitions of one explicit program. [PR #8414](https://github.com/isogeny-labs/crypto/pull/8414) counts the labels in its flat description. The existence proof here does not identify its witness with that concrete machine. Their lower bounds therefore cannot be used here to assign a value to $C$. [pcc:unverified]

The [interval proposal](../p61_interval_m7_20261215/REPORT.md) and the [Dickson alphabet in #5289](../p61_dickson_m7_20261127/REPORT.md) use different counting problems. The proved rate concerns the interval definition. The one-target P-61 benchmark and matched Pollard rho comparison remain unmeasured. [pcc:unverified]

## Controls and independent replay

The [controls](RateChecks.lean) reduce the actual encodings in the Lean kernel. The public input is the [P-61 fixture](../p61_dickson_m7_20261127/REPORT.md). The four data fields other than $p$ have widths 61, 59, 61 and 60. Two different 70-bit prefixes produce different wires of equal length. [pcc:unverified]

| Data fields | Prefix bits | Symbols | Factor multiplying $C$ |
|:---|---:|---:|---:|
| All zero | 0 | 66 | 2 |
| Public input | 0 | 307 | 128 |
| Public input | 70 | 377 | 256 |
| Public input | 71 | 378 | Outside frame |
| All $p-1$ | 70 | 380 | 512 |

The encoder accepts an arbitrary prefix, but the model excludes the 71-bit case. The longest example shows the length envelope is sharp for reduced integers. A frame imposes no point or discriminant test. The example makes no assertion of curve membership or a tight running time. [pcc:unverified]

**Trust.** The [challenge](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L109_CountChallenge.lean#L65-L72) is admitted. The [diagnostic](dependencies.log) detects the additional axiom in that statement. The independently proved solution and the joint theorem depend only on standard Lean axioms. The [audit](audit.log) checks transitive dependencies of local results. [pcc:unverified]

**Reproduction.** With Git, Lean 4.35.0 and GNU/Linux, keep the included sibling directories together. Run these commands in the study directory. The first prepares the pinned public packages and Mathlib cache. No S3 is needed. [pcc:unverified]

```sh
lake exe cache get
./replay.sh
```

The [script](replay.sh) verifies input hashes and the upstream revision, builds the four modules, compares the diagnostic and audit, then replays the local modules with the kernel checker. The option `--build` stops after compilation. The earlier population and counting diagrams remain unchanged. This study records no new timing. [pcc:unverified]
