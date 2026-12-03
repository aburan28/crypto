# Packet-polynomial data artifact

Status: finite native/formal interface checkpoint. `[pcc:unverified]`

This artifact closes the serialized-data gap immediately below the packet
truth tables. It does not yet prove that an imported table value equals the
packet polynomial.

The native projection exports, without machine-word truncation:

- every packet weight matrix in packet/row/column/coordinate order;
- every mode header `(index, packet, source, target, weight, rows, columns)`;
- every nonzero mode-row extension-ring element keyed by `(mode, slot)`; and
- every nonzero mode-column scalar keyed by `(mode, slot)`.

Ring coordinates and scalars use exactly `ceil(precision/32)` little-endian
32-bit limbs. All output-size arithmetic is checked. The exporter rechecks
matrix shapes, coordinate degree and canonicality, mode bounds, unique row and
column slots, occupied packet slots, target/source group placement, and
nonzero retained coefficients. Its joint bundle prefixes the complete checked
packet-table value bundle, so inputs and claimed outputs share one explicit
wire object.

`lean/PacketPolynomialDataArtifact.lean` parses the four declared segments,
reconstructs arbitrary-precision natural values, checks limb and precision
bounds, derives the matrix-entry count from imported packet lengths, aligns
degree/precision/packet/mode counts, checks mode headers, recounts rows and
columns per mode, rejects duplicate `(mode,slot)` keys, and replays occupied
slot plus left-target/right-source placement through the imported layout and
group arrays.

The next proof target is an executable/formal packet-polynomial evaluator over
the selected extension ring, followed by equality of every imported
table/mask value with that evaluator. The native `expected_entry` loop, the
formal row-choice expansion, and formal extension-ring arithmetic already
supply the three sides of that comparison, but this checkpoint does not claim
their code-to-model composition. Complete child-tensor semantics, arbitrary
recursive histories, the external contraction theorem, and an unconditional
Curve25519 subexponential attack remain open. `[pcc:unverified]`
