# Joint sum verifier · tests before implementation

The baseline is [G7](../cycle2/G7.md), with one projected output per block. The target is one connected witness for the whole signed sum. No party should require a complete normalized address of any block in the balanced power-of-two layout with at least two bits per block.

1. Reverse the index on negative choices. The signed sum should become a fixed offset plus a subset sum where each bit belongs to just one party. Enumerate every legal address and seed on tiny prime-order examples. Include zero steps, opposite points, infinity, arbitrary sign patterns and non-power-of-two padding. Compare to the original group equation with no dependence on the rewriting.
2. Join the parties by one common point code. A correct gadget gives exactly one witness per true row and none otherwise. Enumerate port assignments, partial pins and malformed point words. Try dropping the orientation bit, which should produce false positives.
3. Price wires, maximum degree, tensor access, precision, extraction and restarts. Challenge a linear-size graph by applying the contraction theorem's degree hypothesis. Try slicing and regrouping when the raw degree is too high. Compare with G7 using the same b and address totals.
4. Check whether smaller local supports, shorter equality fingerprints or exterior pinning can rescue this design. State which limitations are specific to an encoding or an analysis. Hold back the p=3329 public panel for the independent audit.
