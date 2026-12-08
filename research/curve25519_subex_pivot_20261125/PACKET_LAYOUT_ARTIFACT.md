# Packet-slot layout artifact

The schema-1 packet-slot projection derives one native slot coordinate for
every parent edge and records every packet's padded length. Its header is
projection schema, packet count, parent-edge count, slot count, and packet-
length count, followed by the slot and packet-length arrays in canonical
order. `[pcc:unverified]`

The native exporter requires a nonempty packet family and exact edge coverage.
It rejects out-of-range edges, duplicate or missing slot assignments, and
checked output-length overflow. The focused conditional control reconstructs
the exact per-edge slots and packet lengths from live packet arrays and checks
both slices of the joint owner/slot projection. `[pcc:unverified]`

`lean/PacketLayoutArtifact.lean` mirrors the wire order. Its joint importer
aligns the slot artifact with `PacketAssignmentArtifact`, checks common packet
and edge counts, proves each slot is below the length of its selected packet,
and rejects duplicate `(packet, slot)` coordinates. Kernel proofs preserve the
exact typed slot value and show that the row and column incidences of one edge
inherit the same slot. `[pcc:unverified]`

This artifact supplies the concrete layout needed to authenticate the native
row-then-column packet truth-table order next. It does not yet import that
order, packet entry values, scalar/mode coefficients, child tensor values,
native execution semantics, or the external contraction theorem, and it is
not an unconditional subexponential result. `[pcc:unverified]`
