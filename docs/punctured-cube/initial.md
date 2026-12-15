# Punctured cube mass charts

Use sites 000 through 110 in numerical order. Split by the high bit
and choose the two anchors a,b. For a point x in layer g, subtract
its own layer anchor's low two bits by binary XOR. These translated
bits are affine functions of the original three bits (the layer
chooses the translation), so both are even. The low layer fills all
four codes. The high layer misses exactly one nonzero code.

For fixed anchors choose any two distinct nonzero codes U,V as a
basis and pick leaders for both. If U and V are the two leaders in
the construction of #8257, they may have come from 10 and 11.
In that case one must retain the original basis in the polynomial,
since the second leader saturates the product t₁t₂. Enumerate both
leader types explicitly. Coordinate permutations permute the three
possible layer splits, so a fixed split still has the swap of the
two low bits available. Test all images of the anchor choices.

An alternative is to split by parity of all three bits. This has
the full S3 symmetry and still has layers of sizes four and three.
Each layer is a binary affine plane with at most one deletion.
