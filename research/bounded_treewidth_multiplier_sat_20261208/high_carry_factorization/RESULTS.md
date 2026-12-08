# Constrained high-carry factorization result

Status: **REGRESSION_STOP**.

The guarded final-column identity is exact on the tested schoolbook family,
but its binary factorization does not improve the strict tensor network. At
width three it keeps width, lower bound, edges and degree unchanged, adds one
live gate, and raises exact table work from 6,482 to 6,484. Widths four and
five were therefore not opened. `[pcc:unverified]`

![High-carry factorization decision](high-carry-result.png)

## Identity and controls

For each row's final column, exhaustive signal evaluation supports the written
invariant `x AND d => h`: the accumulated high bit implies the top
multiplicand bit, and the incoming carry implies the active multiplier bit.
This makes

```text
MAJ(x,h,d) = h AND (x OR d)
```

on every reachable final-column state. All seven guarded Boolean triples pass;
the forbidden triple `(1,0,1)` distinguishes the two functions. At width
three, applying the rewrite at unguarded row 2, column 1 changes packed input
61 from product 35 to 19, so the mutation control is load-bearing.
`[pcc:unverified]`

## Strict scores

| width | arm | strict width | lower | exact operations | strict edges | degree | live gates | verdict |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 2 | baseline | 4 | 3 | 558 | 32 | 3 | 8 | control |
| 2 | factorized | 4 | 3 | 558 | 32 | 3 | 8 | EQUAL |
| 3 | baseline | 8 | 6 | 6,482 | 87 | 4 | 21 | reference |
| 3 | factorized | 8 | 6 | 6,484 | 87 | 4 | 22 | WORSE |

At width three the candidate has one fewer strict vertex (71 versus 72), but
its shared graph has two more edges (71 versus 69), and the best checked
elimination order costs two more exact table operations. Reducing one local
factor's arity did not remove the global separator burden.

Both commands repeated with byte-identical raw candidates, normalized
candidates and reports. The preserved pre-factorization runner independently
replayed baseline and candidate at both widths; canonical digests, strict
orders and all reported structural fields match, and every stderr is empty.

## Decision

The rewrite is a valid family-level implementation identity, not a tensor-cost
improvement. Under the frozen gate, equal width plus greater exact work is
`REGRESSION_STOP`; no heldout was consumed. This closes the two local carry
routes tested here—whole-function aliasing and guarded high-column
factorization—and points the search back to globally different multiplier
representations and elimination-order-aware rewrite panels. Cut rank,
precision, peak memory and complete relation composition remain unmeasured
because the strict finite gate failed. `[pcc:unverified]`

The frozen design is [`PROTOCOL.md`](PROTOCOL.md), the pre-call binding is
[`PRECALL.json`](PRECALL.json), the compact machine summary is
[`SUMMARY.json`](SUMMARY.json), and raw/replay evidence is under
[`results/`](results/).
