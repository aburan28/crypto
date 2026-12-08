# Whole-function carry-alias result

Status: **WIDTH_TWO_ONLY_STOP**.

The exact committed audit reproduced the width-two seven-gate positive control
and then found zero nonconstant aliases at width three. Under the frozen gate,
widths four and five were not opened. No SAT or proof-checker call occurred.
`[pcc:unverified]`

## Width two

The complete truth vector of normalized control slot 7, the final `AND2`, is
identical to earlier carry slot 5. Replacing it recovers the models-5/7 core:

| quantity | normalized control | alias-elided |
|---|---:|---:|
| strict width | 4 | 4 |
| exact operations | 558 | 500 |
| strict edges | 32 | 30 |
| live gates | 8 | 7 |

This exactly reproduces the 10.3943% operation-only observation.

## Width three

All 64 input assignments were evaluated for every signal in the locally
normalized registered control. No nonconstant gate truth vector equals any
earlier constant, input or gate truth vector. The transform is therefore
byte-identical in structure and score to the baseline:

| quantity | baseline | alias audit |
|---|---:|---:|
| nonconstant aliases | — | 0 |
| strict width | 8 | 8 |
| strict lower bound | 6 | 6 |
| exact operations | 6,482 | 6,482 |
| strict edges | 87 | 87 |
| live gates | 21 | 21 |

The complete command was repeated at both widths with byte-identical
candidates and reports. The pre-alias replay runner independently reproduced
both transformed strict reports and multiplication; every stderr is empty.

## Decision

The direct carry alias is a width-two boundary identity, not a recurring
schoolbook multiplier topology. This exhausts the seven-gate alias lane.
Widths four and five remain unconsumed holdouts because the width-three gate
failed. A different constrained factorization of the high carry may still be
tested as a separate lead, but it cannot inherit the seven-gate family claim.
No index-calculus or complete-cost conclusion follows. `[pcc:unverified]`
