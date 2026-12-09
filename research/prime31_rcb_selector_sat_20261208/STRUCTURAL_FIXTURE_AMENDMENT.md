# Structural-fixture amendment: freeze complete public relations

Status: prospective and outcome-free for structural selection. This add-only
amendment was frozen on 2026-12-09 after the already pinned Prime31 B4
sequential-RCB size sub-gate, but before any small-field topology score,
contraction order, holdout score or candidate solver call. All claims remain
`[pcc:unverified]`.

## Ambiguity found

The protocol froze field widths and curves for the structural development and
holdout suites, but did not freeze the base size, public slot domains or public
target at widths 5, 7, 13, 17 and 19. Those values affect constant folding and
therefore the Boolean graph. A source implementation cannot choose them after
seeing topology scores without violating the outcome-independent selection
boundary.

This is a fixture-completeness defect, not evidence for or against RCB, SAT or
index calculus. The width-31 Prime31 planted-00 and natural-00 rows were already
fully pinned and are unchanged.

## Deterministic completion

Every small-width structural row now uses B4. On each amended prime-order
curve, scan x in canonical order, choose `min(y,p-y)` for each nonzero square
root, skip `y=0`, and retain the first four points. Slot j is the frozen odd
weight j times that ordered base. The public target is the independent affine
sum of the historical `planted_word(4,0)`:

```text
indices = [0,0,2,2,0,0,2,2]
negated = [false,true,true,false,false,true,true,false]
```

The word is used only to construct and certify a public target. Candidate and
baseline generators receive the same resulting
`prime31.selector-relation/v1` object; they do not receive the word.

| split | q | p | canonical B4 base | target | relation SHA-256 |
|---|---:|---:|---|---|---|
| development | 5 | 31 | `(1,6),(3,8),(4,3),(5,3)` | `(5,28)` | `4962251c2fe7069518c9c2f490ebe926eb5a2d4df6d2553521291691b877877a` |
| development | 7 | 127 | `(1,3),(2,12),(3,52),(7,22)` | `(21,79)` | `b972e3ed16a8816f7dc60eb762ad6f13edab28bbacd5e343f2cdc883b66c7624` |
| development | 13 | 8,191 | `(0,789),(7,1544),(8,1609),(11,529)` | `(4765,170)` | `5836c08c0746affc17c94633771eab7b9336d26938f12a8bdb4ad41637c6f09e` |
| holdout | 17 | 131,071 | `(0,5),(2,44072),(3,61061),(5,64935)` | `(127151,125392)` | `93a61a2341d1172c5adaa00f0adf5c43b2b0543feac6f5d6d15d3f608dae4a04` |
| holdout | 19 | 524,287 | `(0,3),(4,128570),(8,23),(10,249925)` | `(81704,442562)` | `6e1a7939e741d6cc08b554d3f75c7aecaf271d55feaec2c663fb0e2a1905ce3b` |

`structural-fixture-amendment.json` freezes case IDs, byte lengths and the
complete machine construction. `verify_structural_fixtures.rs` independently
derives bases, slots and targets, checks on-curve/order certificates, emits the
canonical compact relation serialization and verifies every digest. It has no
candidate-crate or solver dependency.

## Exact protocol effect

This amendment fills only the previously omitted small-width relation fields.
It does not change curves, visible/holdout splits, Prime31 rows, formulae,
topologies, contraction orders, seeds, static gates, mutations, solver limits,
forbidden counters or PR boundaries. It authorizes no candidate source
execution and no solver call.
