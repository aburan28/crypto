# Packet truth-table order artifact

The schema-1 packet-table-order projection serializes the incidence order used
to assemble every native packet truth-table mask. Its six-field header is the
projection schema, radix, packet count, parent-edge count, record count, and
record-field count. Exactly `2M` fixed-width records follow. Each record is
`(group, packet, local_position, incidence_code)`, where
`incidence_code = 2 * edge + side`, row side is zero, and column side is one.
`[pcc:unverified]`

The native exporter first revalidates the endpoint-group and complete
packet-layout projections. It then emits group-major, packet-major blocks,
with row incidences in increasing occupied slot order followed by column
incidences in increasing occupied slot order. This is the loop order used by
the independent certificate verifier when it constructs an expected packet
entry mask. Checked arithmetic covers record, field, incidence, and output
lengths. `[pcc:unverified]`

The joint projection prefixes the complete endpoint-group projection, complete
owner/slot-layout projection, and order projection with exact component
lengths. The focused native control independently reconstructs the records
from the live group arrays and packet slots and checks every component slice.
`[pcc:unverified]`

`lean/PacketTableOrderArtifact.lean` parses all three components and requires
common radix, packet, and edge dimensions. Its executable validity predicate
checks every record against the imported endpoint group and packet owner,
checks bounded incidence codes, checks canonical block transitions and local
positions, requires row-before-column and strict slot order inside each side,
and requires nonduplicated endpoint codes. Together with the fixed `2M` record
count and the bound below `2M`, this pins complete endpoint-incidence coverage
and order for accepted bundles. Canonical round trips, successful-parse
validity, and code nonduplication are kernel checked. `[pcc:unverified]`

This closes the packet-table index-order boundary. It does not import packet
entry bits or values, connect a coefficient tuple to a particular table key,
bind scalar/mode or child-tensor values, refine native execution semantics, or
prove the external contraction theorem. It is not an unconditional
subexponential result. `[pcc:unverified]`
