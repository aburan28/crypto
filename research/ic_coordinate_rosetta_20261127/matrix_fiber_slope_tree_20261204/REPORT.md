# Matrix-fibre and slope-tree result

The tensor-fibre construction preserved all registered relation semantics, but
the balanced four-leaf slope tree did not improve the measured structural width
over its paired left-deep chain. `[pcc:unverified]`

The retained deterministic run checked all 1,018 nonzero `u` values for the
quadratic-fibre matrix relation and 1,000 factor-pair/target triples. On each
triple, the 8-by-8 operator determinant agreed with the direct product over all
eight scalar lifts and with the fourth power of the square-free quotient value.
Both planted zero checks passed, all four registered `[37]G` negative cases
were nonzero, and the matrix and tree mutation controls were rejected.

![Input degree and width comparison](figures/structure_comparison.pdf)

Editable vector: [structure_comparison.svg](figures/structure_comparison.svg).
Its only quantitative source is [result.json](result.json), SHA-256
`048541d4605d05223f1020a22b55fc638b344d4e6628f41bbe25231e4ddd3217`.

## Structural comparison

| presentation | variables | equations | terms | max input degree | min-fill width upper bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| Montgomery `u` Semaev | 2 | 3 | 15 | 4 | 1 |
| square-free quotient `w` | 2 | 3 | 15 | 4 | 1 |
| balanced four-leaf slopes | 15 | 19 | 74 | 3 | 4 |
| left-deep four-leaf slopes | 15 | 19 | 74 | 3 | 4 |

The square-free quotient again had the same input profile as the source
coordinate. The explicit slope presentations kept every local equation at
degree three or below while adding variables and equations. Their topology did
not change term count or the deterministic min-fill width on this four-leaf
fixture, so the registered strict balanced-width criterion was not met.
`[pcc:unverified]`

The matrix construction is not another polynomial-system row in the table. It
is an evaluated regular representation of the three quadratic fibres: its
dimension is `2^3 = 8`, making the lift multiplicity explicit without claiming
that the resulting determinant is a lower-degree eliminated system.

## Method and custody

- Protocol: [PROTOCOL.md](PROTOCOL.md), committed before retained output.
- Source commit:

  ```text
  9f6a04188795984780fcfc105bc11e1861abd0b6
  ```

- Rust: `rustc 1.100.0 (0ef1bc386 2026-11-09)`.
- Native source SHA-256 and producer binary SHA-256:

  ```text
  53e1f65f535107fd8370b7c1e2c08e210a0d4e127741e85df8e68a48e6c5ee6f
  7548ded64f7cb17942c407dc0f101f6ec3c9bf11c85e7839b8e66a650e0f62ff
  ```

- Semantic receipt fields: `characteristic=1018`, `norm=1000`, `planted=2`,
  `negative=4`, `matrix_mutation=true`, and `tree_mutation=true`.
- Run report: [run-20261204T0535Z](reports/run-20261204T0535Z/RUN.md).

Validation completed with three strict standalone Rust tests, a crate-level
check, and a second producer call whose JSON was byte-identical to the retained
record. The crate command was:

```text
cargo check --lib --bin ic_matrix_fiber_slope_tree
```

It emitted two inherited dead-code warnings from unchanged
`crates/hashed-ecdl-tensor`; the new target emitted none.

The run was executed in the cloud development workspace with no performance
isolation claim. It recorded no wall-clock value and had no random stream.

## Evidence boundary and next test

These are exhaustive observations on the registered `F_1019` domain, not a
symbolic general-field certificate. The run did not invoke the frozen F4 degree
study, external CAS replay, Curve25519-scale arithmetic, relation collection,
or recovery. In particular, the width value is a deterministic heuristic upper
bound and is not a degree of regularity or total solving degree.

The next discriminating structural test is an eight-leaf paired topology with
the same local equations: a strict width separation can only become visible
once the balanced tree has more than two internal levels. That is a new run and
requires its own preregistration; it is not inferred here.

## Sources and canonical graphs

The KB wrapper was unavailable. The bounded source review is recorded in the
protocol and includes the existing coordinate-degree protocol, CAS replay
boundary, CKM19 lead, and native Semaev sources. No absence or novelty claim is
made.

The index-calculus scoreboard, progress timeline, curve diagrams, and
performance-gain graphs were checked conceptually and left unchanged: this run
adds neither a complete-cost result, a validated solver row, a new curve, nor a
performance measurement.
