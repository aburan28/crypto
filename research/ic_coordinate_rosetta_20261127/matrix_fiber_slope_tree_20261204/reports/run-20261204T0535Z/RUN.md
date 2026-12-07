# Run report: matrix-fibre and slope-tree qualifier

**Run ID:** `matrix-fiber-slope-tree-20261204T0535Z`

**Outcome:** all frozen exact and mutation controls passed. The balanced and
left-deep four-leaf systems had equal degree, support, and min-fill width fields;
the strict balanced-width criterion was not met. `[pcc:unverified]`

![Recorded structural comparison](../../figures/structure_comparison.pdf)

Editable vector: [structure_comparison.svg](../../figures/structure_comparison.svg).

## Invocation

```text
rustc --edition 2021 src/bin/ic_matrix_fiber_slope_tree.rs \
  -o /workspace/isogeny-labs-workspace/run-bin/ic_matrix_fiber_slope_tree
/workspace/isogeny-labs-workspace/run-bin/ic_matrix_fiber_slope_tree \
  --output research/ic_coordinate_rosetta_20261127/\
matrix_fiber_slope_tree_20261204/result.json
```

The source commit and binary SHA-256 were:

```text
9f6a04188795984780fcfc105bc11e1861abd0b6
7548ded64f7cb17942c407dc0f101f6ec3c9bf11c85e7839b8e66a650e0f62ff
```

Execution used the cloud development workspace; no isolation or timing status
was requested or earned, and no wall-clock value is reported.

## Inputs, workload, and controls

- Public `F_1019` curve `v^2=u^3+5u^2+u`, order-251 subgroup.
- Fixed factor points `[9]G` and `[27]G`; 250 nonzero subgroup targets.
- No randomness and therefore no seed stream.
- 1,018 nonzero-field characteristic checks.
- 1,000 tensor determinant/direct-lift/quotient comparisons.
- Two planted zero checks, four negative-target checks, and two mutation
  refusals.
- One balanced and one left-deep system on the same deterministic leaf tuple
  `(9,27,9,-27)` and target `(220,672)`.

All requested work completed. There were no censored, failed, or timed-out
cases. The raw record is [result.json](../../result.json), SHA-256
`048541d4605d05223f1020a22b55fc638b344d4e6628f41bbe25231e4ddd3217`.
A second producer call was byte-identical. Three strict standalone Rust tests
passed, and the crate-level library/binary check completed with only two
inherited dead-code warnings from unchanged `hashed-ecdl-tensor` code.

## Recorded values

| arm | vars | equations | terms | max input degree | width upper bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| `u` Semaev | 2 | 3 | 15 | 4 | 1 |
| square-free `w` | 2 | 3 | 15 | 4 | 1 |
| balanced slope | 15 | 19 | 74 | 3 | 4 |
| left-deep slope | 15 | 19 | 74 | 3 | 4 |

The values are exact counts from the emitted polynomial supports. The width is
the producer's deterministic min-fill primal elimination-width upper bound; it
has no uncertainty interval and is not solver output.

## Scope

The run is solver-free and records no performance. It does not update a
benchmark, leaderboard, or canonical performance graph. Its interpretation is
in [REPORT.md](../../REPORT.md).
