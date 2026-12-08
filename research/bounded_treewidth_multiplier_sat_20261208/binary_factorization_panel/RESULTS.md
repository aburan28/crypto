# Canonical binary-factorization panel result

Status: **BETTER_DISCOVERY**. One exact XOR association lowers the frozen
width-three strict cost, but no heldout, family or index-calculus claim is
admitted. `[pcc:unverified]`

![Binary-factorization panel decision](binary-factor-result.png)

## Result

All 163 labeled configurations are distinct, exact on all 64 multiplier
inputs, and remain at strict width 8 with lower bound 6. Nineteen improve the
frozen lexicographic score, one is the baseline, and 143 are worse.

The unique best is configuration 48, `X0=BC_A`. At the first live ternary sum
it changes

```text
accumulated XOR partial XOR incoming_carry
```

to

```text
accumulated XOR (partial XOR incoming_carry)
```

The network adds one live gate but lowers exact table work by 214 operations,
from 6,482 to 6,268 (3.301450170%), while strict width, lower bound, edge count
and maximum degree stay unchanged.

| network | shared width | shared edges | strict vertices | strict width | lower | exact operations | strict edges | degree | live gates |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| baseline | 7 | 69 | 72 | 8 | 6 | 6,482 | 87 | 4 | 21 |
| `X0=BC_A` | 7 | 71 | 71 | 8 | 6 | 6,268 | 87 | 4 | 22 |
| delta | 0 | +2 | -1 | 0 | 0 | **-214** | 0 | 0 | +1 |

The result is specifically an elimination-work improvement, not a width
improvement. The extra binary factor changes separator evolution enough to
reduce the exact sum of initial and elimination tables under the frozen order
search.

## Exhausted templates within this panel

The 64 X-only configurations contain all 19 improvements. None of the 90
mux-form majority configurations improves the baseline; their best costs 6,498
operations. None of the nine sum-of-products majority configurations improves;
their best costs 7,178. Thus the two declared binary-MAJ topologies are stopped
under this width-three schema and four-slot budget. This does not close every
Boolean majority circuit.

## Controls and custody

The first bound runner stopped at its baseline byte guard before enumeration or
strict lowering because panel rebuilding used MinFill-only shared order. Its
empty stdout and 62-byte stderr are preserved, its score count is zero, and its
runner is retired. Repair 1 was frozen before source change and added one shared
MinFill/MinDegree selector plus a configuration-0 byte regression.

The repaired primary and repeat have byte-identical reports, stdout, baseline,
best candidate, 163-file candidate corpus and three mutation artifacts. All
local truth tables pass; all 163 networks replay multiplication; all three
mutants are detected. The candidate-corpus aggregate hash is
`f3e4eab2...d9ff`. The preserved pre-panel runner independently reproduces the
baseline and best strict reports, explicit orders and canonical digests. Every
repaired stderr file is empty.

## Decision

The winner advances only as a finite discovery. Widths four and five remain
unopened. Before promotion, a successor protocol must freeze the semantic-role
transfer—rather than the width-three slot number—strengthen elimination-order
controls, and measure held-out exact work, cut rank, precision growth and peak
memory. Only a held-out scaling gain may advance to a family proof and complete
relation-collection/linear-algebra accounting.

The machine summary is [`SUMMARY.json`](SUMMARY.json), the original and repair
receipts are [`PRECALL.json`](PRECALL.json) and
[`REPAIR1_PRECALL.json`](REPAIR1_PRECALL.json), and raw evidence is under
[`results/`](results/).
