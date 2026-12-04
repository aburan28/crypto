# Packet-polynomial data artifact

Status: finite native/formal interface checkpoint. `[pcc:unverified]`

This artifact closes the serialized-data gap immediately below the packet
truth tables. It does not yet prove that an imported table value equals the
packet polynomial. `[pcc:unverified]`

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

`PACKET_POLYNOMIAL_SEMANTICS.md` supplies the formal evaluator and names the
exact all-table/all-mask equality as `TableSemantics`. It also proves the
generic coefficient/source-monomial factorization and specializes it to the
imported row and mode fibers. `PacketTableCoordinateReplay.lean` now replays
the native finite loops and discharges that equality for the exact imported
conditional fixture. Complete child-tensor semantics, arbitrary recursive
histories, the external contraction theorem, and an unconditional Curve25519
subexponential attack remain open. `[pcc:unverified]`
