# Proof map for PR #8441

Read the [three-page report](REPORT.pdf) or its [Markdown source](REPORT.md). The theorem names below are in the `CounterFloor` namespace. The test curve is **icv1-fp61-tm813574577-a3b71255** in the [public record](https://github.com/isogeny-labs/crypto/blob/9d0a20851c505a849f9aa4d7b7fb0bd2ce7782d6/docs/curves/testbed/testbed.json). The input is a six-tuple of five natural numbers and a bit prefix. Only the prefix is a bit list. [pcc:unverified]

## The statements to check

| Declaration | Inputs and conclusion |
|---|---|
| [publishedRate](LiteralRate.lean) | One subexponential clock for the concrete machine returning the specified count on every encoded instance. |
| [lower](ConcreteFloor.lean) | At the public modulus, validity and the prefix length bound imply the lower bound on every halt with any answer. |
| [certified](Certified.lean) | For any clock meeting the specification, the same execution returns the correct count and satisfies both inequalities. |
| [joint](Certified.lean) | One such clock exists and covers all nonzero scales and original affine targets. |
| [positives](Certified.lean) | Couples the prior support theorem to the cost of the identical queries at each qualifying scale. |
| [miss and zeroAnswer](Calibration.lean) | Three leading ones force zero on valid inputs of up to 70 prefix bits. The public seed with 70 ones gives a concrete halt with empty output. |
| [calibration](Calibration.lean) | For every such clock, the rate at divisor 42 needs a multiplier at least the stated 85-digit integer. |

**Machine identity.** The [upstream proof at $r=6$](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Final.lean#L132-L138) chooses the gate, the nested counter and the output register. [Published.lean](Published.lean) explicitly names that source as `command`. The [compiler](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L109_Source.lean#L21-L111) wraps the source at output 2, prepends the recoder to the simulator and uses two extra stacks. [CostBridge.machine](../p61_compiler_20261215/Recoding.lean#L26-L33) names that construction. The [Stops](Published.lean) predicate iterates its actual step function from the original input to the halt configuration. [pcc:unverified]

The existential rate statement permits other machines. This proof reconstructs the named machine from those definitions, then builds its own upper envelope. It makes no equality claim about an arbitrary witness chosen from an existential theorem. [pcc:unverified]

## Lower and upper bounds

1. [LookupMatch.lean](LookupMatch.lean) proves equality of the two shifts by induction on commands and the two dispatchers by induction on the index. It identifies the [short and long branch](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Eng.lean) including the threshold, shifted decision trees and output handling. `programEq` lifts that equality to the entire wrapped program. No table entries are evaluated. [pcc:unverified]
2. [ConcreteGate.lean](ConcreteGate.lean) applies the gate specification and parser to the original instance. [FrameLength.lean](FrameLength.lean) proves the cutoff is 421, uses the successful length test and extracts the frame register. These give the two nonzero flags and exact register value needed by [onWire](../p61_compiler_20261215/Frames.lean#L40-L55). [pcc:unverified]
3. [ConcreteFloor.lean](ConcreteFloor.lean) composes the observations before specializing the large commands. [CostBridge.guarded](../p61_compiler_20261215/Selector.lean) counts the executed literals, [Simulation.lean](../p61_compiler_20261215/Simulation.lean) bounds the stack cost and [elapsed](../p61_compiler_20261215/Recoding.lean#L72) accounts for the outer recoder. [pcc:unverified]
4. [Published.lean](Published.lean) combines the gate and [counter specification](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Cc.lean) with [cntTop_out](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L115_Top.lean) to obtain correctness and a source cost bound. [LiteralRate.lean](LiteralRate.lean) takes a monotone majorant before replacing the inner length by $2L+1$. [SmallClock.lean](SmallClock.lean) handles the polynomial overheads. The proof uses the compiler's quadratic bound, the simulator's cubic bound and the recoding identity. The number of literals enters the upper constant. [pcc:unverified]
5. [ValidFrame.lean](ValidFrame.lean) verifies the discriminant and affine equation with canonical representatives for [each query](../p61_interval_targets_20261215/TargetTable.lean#L11-L16). [The support theorem](../p61_interval_density_20261216/P61Density.lean) counts original affine targets with positive count on the scaled model. A positive target can have multiple words. [pcc:unverified]

## Reproduction and limits

The seed in [the verified inputs](../p61_signed_extensions_20261216/P61Bound.lean) has $x=0$. Its binary encoding of zero has length zero. For an empty prefix and 70 ones, respectively, the outer lengths are 247 and 317, the inner lengths are 490 and 630, and the frame lengths are 243 and 313. The uniform floor uses the larger frame bound of 376 for both cases. The [impossibility proof](EmptyExample.lean) reads just three bits. It establishes an empty set of words without executing the enormous machine. This witness is a prefix miss. It gives no estimate of the miss rate for the empty prefix. [pcc:unverified]

[controls.rs](controls.rs) supplies two flags and a length, independently enumerates literal writes, pushes and transfers, and compares them with finite sums. Of the 5,280 cases, 3,960 fail a gate, 1,176 enter the short branch, 48 meet the threshold and 96 exceed it. The [CSV](controls.csv) records two mutations. Charging every literal changes 1,272 traces and 1,222 charges. Using inclusive comparisons changes 1,176 traces and 1,128 charges. A visit to index zero adds no charge. These checks cover just the selector. They do not run the P-61 machine. [pcc:unverified]

Use [replay.sh](replay.sh) after the public package setup in the report. The two SHA-256 manifests cover the local files and their sibling sources. The script checks the ECDLP and Mathlib revisions, rebuilds the eleven modules, compares the [axiom report](audit.log) and replays the modules with [leanchecker](kernel.log). The upstream challenge statement `ECDLP109.countingRate` has an [admitted proof](../p61_interval_rate_20261215/dependencies.log). The new proofs depend only on standard axioms. The optional [render script](render.sh) needs Inkscape, ImageMagick, Pandoc and TeX Live. [pcc:unverified]

The result gives a per-call transition bound for this proof construction. It supplies no table construction cost, hardware time, distribution of query outcomes or bound for other counters. The [fixed seven-sum problem](https://github.com/isogeny-labs/crypto/pull/5289), witness extraction costs, relation rank and a matched cold P-61 comparison remain open. [pcc:unverified]
