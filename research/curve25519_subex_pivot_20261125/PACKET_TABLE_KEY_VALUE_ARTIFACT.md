# Packet truth-table key and value artifacts

The schema-1 packet-table-key projection extends the authenticated incidence
order with the complete native coefficient-tuple array and one fixed-width
record per table. Each record is
`(tuple_index, group, packet, incidence_arity, value_count)`. The exporter
requires exact tuple widths, exact table coverage, and the producer's nested
tuple/group/packet order. It recomputes incidence arity from the imported
packet slots and endpoint groups and requires `value_count = 2^arity`.
`[pcc:unverified]`

`lean/PacketTableKeyArtifact.lean` aligns this projection with the complete
packet-table-order bundle. It recomputes arity by counting the accepted
group/packet incidence block, reconstructs the canonical table index into
tuple, group, and packet coordinates, and checks the exact Boolean-mask count.
Canonical round trips and successful-parse validity are kernel checked.
`[pcc:unverified]`

The schema-1 packet-table-value projection then serializes every certified
entry in table/mask/ring-coordinate order. Each coordinate uses exactly
`ceil(precision/32)` little-endian 32-bit limbs, so values above native word
width are not truncated. The native exporter requires the declared extension
degree, rejects noncanonical coordinates, and checks all value, coordinate,
limb, and output-length arithmetic. The joint value bundle contains the
complete key bundle under an exact prefix length. `[pcc:unverified]`

`lean/PacketTableValueArtifact.lean` reconstructs each natural coordinate from
its fixed-width limbs, checks every limb below `2^32`, every coordinate below
`2^precision`, exact degree multiplication, and equality between the flattened
value count and the sum of all checked `2^arity` table-mask counts. Canonical
round trips and successful-parse validity are kernel checked.
`[pcc:unverified]`

These artifacts bind the serialized tuple/key/mask/value layout. They do not
prove in Lean that a value equals the polynomial computed by native
`expected_entry` or `PacketTensor::entry`, bind mode and weight arrays to the
formal coefficient identity, refine Rust execution or serialization, prove
the external contraction theorem, or give an unconditional subexponential
Curve25519 algorithm. `[pcc:unverified]`
