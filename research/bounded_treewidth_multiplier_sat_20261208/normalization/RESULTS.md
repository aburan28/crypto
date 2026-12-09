# Semantic-normalization result

Status: **NORMALIZATION STOP** for terminal model 14; a separate seven-gate
width-two circuit remains **OPERATION-ONLY**.

The exact committed normalizer processed the registered control and all 16
retained candidates without a solver or proof-checker call. All 17 transforms
passed exhaustive source-versus-normalized comparison on all 16 assignments.
Fresh replay with both the normalizer binary and the older pre-normalizer
runner reproduced every strict report; all stderr files are empty.
`[pcc:unverified]`

## Primary verdict

Local semantic normalization removes constant and alias degeneracies from the
registered control itself. In particular, `XOR3(0,x,y)` becomes `XOR2(x,y)`
and `MAJ3(0,x,y)` becomes `AND2(x,y)`. That changes the fair comparison:

| circuit | strict width | exact operations | edges | max degree | live gates |
|---|---:|---:|---:|---:|---:|
| control, source | 5 | 1,002 | 38 | 4 | 8 |
| control, normalized | 4 | 558 | 32 | 3 | 8 |
| model 14, source | 4 | 826 | 40 | 4 | 10 |
| model 14, normalized | 4 | 566 | 32 | 3 | 8 |

After the frozen transform, model 14 no longer has a width advantage and costs
eight more exact table operations than the control. Its apparent width 4
breakthrough came from comparing an already low-arity representation against
an unnormalized control. Under the preregistered rule, the model-14 topology
lane stops.

## Secondary finite observation

Models 5 and 7 normalize to the same seven-equation arithmetic core in
different gate orders:

```text
u = a0 & b1       v = a1 & b0       c = u & v
p0 = a0 & b0      p1 = u ^ v
p2 = (a1 & b1) ^ c                   p3 = c
```

Each lowers at certified width 4 (lower bound 4), 500 exact operations, 30
edges, maximum degree 3 and seven live gates. This is 58/558 = 10.3943% less
table work than the normalized control, with two fewer edges and one fewer
gate, but no width improvement.

The saved gate is the control's final `p3 = (a1&b1) & c`: because
`c = (a0&b1)&(a1&b0)` already implies `a1&b1`, `p3 = c`. This is an exact
width-two carry-elision identity. It is not yet a recurring multiplier family;
its next valid test is a precommitted implication/carry audit on canonical
controls, followed by untouched larger widths only if a recurring rule exists.

## Boundary

This experiment measures local strict width, exact table operations, edges,
degree and gate count. It does not yet measure separator flattening ranks,
precision growth, peak contraction memory or composition into the full prime-
field relation network. No family, scaling, index-calculus or complete-cost
claim follows. The original censored `w=2,k=2` SAT endpoint still does not open
`w=3` or held-out `w=4`. `[pcc:unverified]`
