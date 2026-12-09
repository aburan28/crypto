# Complete-RCB selector SAT discriminator

Status: prospective protocol with outcome-independent fixture corrections in
`CONTROL_CURVE_AMENDMENT.md` and `STRUCTURAL_FIXTURE_AMENDMENT.md`. A
parser/topology/native-control source checkpoint has merged; no candidate solver
has been run under this protocol.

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
  tree candidates on the frozen F5, F7 and F13 structural fixtures.
- `native/artifacts/static-topology-census-small-20261209.json` is the compact,
  source-bound census result; its adjacent receipt records the exact commit,
  binary, lockfile, controls and run metadata.
- `figures/decision-flow.dot` is the editable source for
  `figures/decision-flow.svg` and `figures/decision-flow.png`; the same figure
  appears in `REPORT.pdf`.

The RR9 remainder tower remains an archived, type-separated common-support
control. It is not an alternative lowering of the weighted slot-specific
predicate. The explicit Kummer tensor and Kummer/S3 SAT records remain negative
engineering controls; this protocol does not rerun them.

## Current static evidence

The solver-free census evaluated 1,287 independently replayed candidate
encodings and found 33 static profiles at every tested width. All gate replay,
independent elliptic-curve replay, semantic-input, precision-growth and
forbidden-counter controls passed. No candidate solver was invoked.
[pcc:unverified]

| width | historical variables / clauses | best RCB variables / clauses | sequential RCB variables / clauses |
|---|---:|---:|---:|
| F5 | 31,222 / 105,575 | 19,303 / 65,348 | 19,343 / 65,489 |
| F7 | 55,528 / 189,139 | 33,742 / 115,075 | 33,976 / 115,988 |
| F13 | 166,749 / 573,964 | 96,859 / 333,807 | 98,538 / 339,926 |

At F13, topology search saves 1,679 variables (1.70%) and 6,119 clauses
(1.80%) relative to the sequential candidate. This is evidence that topology
is load-bearing for the encoding, but it is not solver-runtime evidence and
does not pass the protocol's structural or solver promotion gates by itself.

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
