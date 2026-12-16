# Complete-RCB selector SAT discriminator

Status: solver-free structural study with outcome-independent fixture
corrections in `CONTROL_CURVE_AMENDMENT.md` and
`STRUCTURAL_FIXTURE_AMENDMENT.md`. The frozen representative runner reproduced
F5 and F7, then reached the 900-second static/toy ceiling at F13 without a
report. This closes the frozen implementation as `STATIC_GATE_REJECTED`; no
structural holdout or candidate solver has been run under this protocol.

This study tests one materially different continuation of the Prime31 weighted
selector campaign: retain the exact selector/sign predicate and its Mersenne
field backend, but replace the branch-complete Jacobian addition chain with the
pinned complete Renes--Costello--Batina homogeneous-projective formulas and
search every leaf-order-preserving eight-input addition topology before solver
outcomes exist. Any gain described here is a hypothesis. [pcc:unverified]

Files:

- `PROTOCOL.md` freezes the typed predicate, candidate corpus, automatic
  topology and contraction-order search, controls, solver ladder, resource
  caps, holdouts and full-cost promotion gate.
- `protocol.json` carries the machine-readable constants and stop gates that a
  future Rust runner must consume without reinterpretation.
- `CONTROL_CURVE_AMENDMENT.md`, `control-curve-amendment.json` and
  `control-curve-audit.tsv` replace the original even-order toy fixtures before
  source execution and preserve the exact rejecting counterexample.
- `verify_control_curve_audit.rs` is a dependency-free point-count,
  factorization and first-prime-selection replay; it is not candidate source.
- `STRUCTURAL_FIXTURE_AMENDMENT.md` and
  `structural-fixture-amendment.json` freeze the previously omitted complete B4
  public relations at small structural widths before topology scoring.
- `verify_structural_fixtures.rs` independently derives every canonical base,
  weighted slot, planted public target and compact relation digest.
- `seed-manifest.json` freezes every new random stream. The historical Prime31
  panel keeps its older source-defined SplitMix64 schedule unchanged.
- `REPORT.md` is the source-linked prior-evidence review and lead nomination.
- `native/src/census.rs` regenerates every one of the 429 ordered full binary
  tree candidates on the frozen F5, F7, F13 and Prime31 structural fixtures.
- `native/artifacts/static-topology-census-small-20261209.json` is the compact,
  source-bound census result; its adjacent receipt records the exact commit,
  binary, lockfile, controls and run metadata.
- `native/artifacts/static-topology-census-prime31-20261209.json` records the
  planted-00 and natural-00 Prime31 censuses; its receipt binds two clean,
  byte-identical release builds.
- `native/artifacts/factor-graph-smoke-20261209.json` records typed-factor and
  primal-graph counts for balanced and sequential representatives at F5, F13
  and Prime31; its adjacent receipt binds the source and deterministic replay.
- `figures/decision-flow.dot` is the editable source for
  `figures/decision-flow.svg` and `figures/decision-flow.png`; the same figure
  appears in `REPORT.pdf`.

The RR9 remainder tower remains an archived, type-separated common-support
control. It is not an alternative lowering of the weighted slot-specific
predicate. The explicit Kummer tensor and Kummer/S3 SAT records remain negative
engineering controls; this protocol does not rerun them.

## Current static evidence

The solver-free census evaluated 2,145 independently replayed candidate
encodings and found 33 static profiles in every tested case. All gate replay,
independent elliptic-curve replay, semantic-input, precision-growth and
forbidden-counter controls passed. No candidate solver was invoked.
[pcc:unverified]

| width | historical variables / clauses | best RCB variables / clauses | sequential RCB variables / clauses |
|---|---:|---:|---:|
| F5 | 31,222 / 105,575 | 19,303 / 65,348 | 19,343 / 65,489 |
| F7 | 55,528 / 189,139 | 33,742 / 115,075 | 33,976 / 115,988 |
| F13 | 166,749 / 573,964 | 96,859 / 333,807 | 98,538 / 339,926 |
| F31 planted-00 | 860,856 / 2,991,530 | 531,250 / 1,854,818 | 550,674 / 1,928,167 |
| F31 natural-00 | 860,323 / 2,989,618 | 530,650 / 1,852,671 | 550,074 / 1,926,020 |

At F13, topology search saves 1,679 variables (1.70%) and 6,119 clauses
(1.80%) relative to the sequential candidate. This is evidence that topology
is load-bearing for the encoding, but it is not solver-runtime evidence and
does not pass the protocol's structural or solver promotion gates by itself.

The exact representative width runner subsequently reproduced F5 and F7 twice
with byte-identical reports. Minimum-fill induced widths for the historical
baseline, tree 148 and tree 428 were respectively 60/44/49 at F5 and 89/65/68
at F7. F13 run A consumed 900.038 wall seconds and 898.462 core-seconds, peaked
at 615,669,760 bytes RSS, and was terminated by the frozen watchdog before it
emitted a report. The empty report and stderr, process metrics, binary/source
provenance and no-retry decision are bound by
`native/artifacts/structural-width-f13-censor-20261210.json`.
[pcc:unverified]

At Prime31, the same five trees (`RCB-TREE-148`, `157`, `214`, `271` and
`280`) minimize both variables and clauses for planted-00 and natural-00. On
planted-00 they save 19,424 variables (3.53%) and 73,349 clauses (3.80%) versus
the sequential tree, and use 61.71% of baseline variables and 62.00% of
baseline clauses. The semantic/forbidden, size and two-clean-build components
of the static gate pass, but the required F13 development report did not finish
under the frozen cap. The protocol verdict for this implementation is therefore
`STATIC_GATE_REJECTED`; all-429 width selection, both structural holdouts and
every candidate solver rung remain closed. This is an implementation-scoped
negative result, not a lower bound on RCB, SAT or index calculus.
[pcc:unverified]

The typed Boolean factor-hypergraph smoke matches every circuit variable,
functional wire, AND/XOR gate and assertion count on six representative
networks. At F5 and F13, `RCB-TREE-148` has lower maximum primal degree than
the sequential tree (34 versus 43, and 80 versus 110); both have degree 314 at
Prime31. These are emitter checks and raw graph diagnostics, not induced-width
or contraction-cost results. [pcc:unverified]

Execution boundaries are strict: protocol merge, separate source merge,
pre-call receipt merge, then a separate result PR. This directory contains no
authorization to cross those boundaries.

Render the checked visual and PDF from their tracked sources:

```sh
dot -Tsvg figures/decision-flow.dot -o figures/decision-flow.svg
inkscape figures/decision-flow.svg --export-type=png \
  --export-filename=figures/decision-flow.png --export-width=1600
SOURCE_DATE_EPOCH=1796688000 pandoc REPORT.md --resource-path=. \
  --pdf-engine=xelatex -V geometry:margin=0.75in -V fontsize=10pt \
  -o REPORT.pdf
sha256sum -c SHA256SUMS
```

Replay the bounded control-curve certificate without the candidate crate:

```sh
rustc --edition=2021 -D warnings verify_control_curve_audit.rs \
  -o /tmp/verify-control-curve-audit
/tmp/verify-control-curve-audit control-curve-audit.tsv

rustc --edition=2021 -D warnings verify_structural_fixtures.rs \
  -o /tmp/verify-structural-fixtures
/tmp/verify-structural-fixtures
```

The committed PDF has three letter-sized pages. All three rendered pages and
the standalone PNG were visually inspected in this runtime; the diagram text
is legible and no content is clipped.
