# CM19 cubic transfer on the order-11 curve

[Results PDF](results.pdf) · [Written argument](../ACTUAL_CUBIC_MAP_PROOF_E.md) · [Formal coverage](../FORMAL_PROOF_MAP_E.md) · [Queue](../QUEUE.md)

On the fixed panel, constructing the image by a cubic fibre used fewer field products in all 40 pairs than the earlier construction of the same class. The subsequent Jacobian walks agreed. Direct elliptic rho used fewer field products than either transferred arm across the entire recorded range. The two conclusions answer different questions about construction and the whole cold solve. [pcc:unverified]

![Observed field products per cold solve with ranges and two middle ranks](products.svg)

The [120 original records](../first-C-native/data/cold_operation_controls.csv) cover ten nonzero targets, four fixed seeds and three arms. [Rust](../analysis_e.rs) checked the rows and emitted the [summary](../first-E-native/data/counter_summary.csv) and [all paired differences](../first-E-native/data/paired_map_deltas.csv). Inversions already contribute to products. Setup, maps, tables, walks, restarts and final source verification are charged within the recorded counters. No wall time, full machine cost, stronger external comparison, asymptotic improvement or prime-field descent follows. No new measurement or benchmark admission is requested. [pcc:unverified]

## What preserves the relation

The coordinate-only [evaluator](../cubic.rs) takes the specified curve, generator and target. The proposed global proof identifies the cubic pullback with the earlier embedding and gives a left inverse via the first elliptic projection. The [eleven target checks](../first-C-native/data/target_controls.csv) include the identity and both repeated fibres. The [121 push checks](../first-C-native/data/class_pushes.csv) use prior divisor inputs. Rational points alone missed a false Frobenius substitution caught in the function field. [pcc:unverified]

## Original runs and new renderings

| UTC start | PDF | Retained record |
|---|---|---|
| Nov 27 22:07 | [B](run-20261127T2207Z/B.pdf) | [Git metadata failure](../first-B-initialization/failed-metadata-command-0.json) |
| Nov 27 22:11 | [C](run-20261127T2211Z/C.pdf) | [Coordinate controls](../first-C-native/actual-cubic-coordinate.stdout) |
| Nov 27 23:00 | [E](run-20261127T2300Z/E.pdf) | [Row mutations and pairing](../first-E-native/actual-counter-analysis.stdout) |
| Nov 27 23:27 | [G](run-20261127T2327Z/G.pdf) | [Portable replay](../first-G-portable/) |
| Nov 27 23:40 | [H](run-20261127T2340Z/H.pdf) | [Compile failure](../first-H-native/compile.stderr) |
| Nov 27 23:44 | [I](run-20261127T2344Z/I.pdf) | [Clippy failure](../first-I-native/clippy.stderr) |
| Nov 27 23:51 | [J](run-20261127T2351Z/J.pdf) | [Integer lifts and mutation controls](../first-J-native/actual-integer-lift-identity.stdout) |
| Nov 28 00:01 | [K](run-20261128T0001Z/K.pdf) | [Portable identity replay](../first-K-portable/) |

All times are from the 2026 context records. A never ran. The evaluated identity record concerns two coefficient identities only. The [formal setup](../FORMAL_SETUP_E.json) stopped before theorem checking. Both PCC-20261127-758cbf and PCC-20261127-ae5f70 remain unverified. Their files exist at main dbe5280f but neither ID appears literally in its ledger. No new claim or ledger edit accompanies this report. [pcc:unverified]

## Reproduction and custody

From this directory run the following in a separate checkout to preserve the published renderings.

```sh
sh check-records.sh | diff - matches.sha256
python3 figures.py
sh build.sh /tmp/cm19-new-render
```

The byte comparison reads both copies of each of twelve payloads. The plotter reads recorded fields only. The PDF build needs pdfLaTeX and Poppler. The nine single-page reports were rendered and inspected on December 15. The former RAM drafts and executable originals are unavailable here. Source inventories remain in the parent directory. These reports document prior activity without rerunning it.

At dbe5280f a case-insensitive search for CM19 and EC1P3Ccm19hf49aa6b9d975 in the tracked Jacobian transfers JSON, IC progress timeline and index-calculus scoreboard HTML found no matching entries. No registry, benchmark or performance graph changes follow from republishing these unsigned fixed counts. External stores were outside this check.
