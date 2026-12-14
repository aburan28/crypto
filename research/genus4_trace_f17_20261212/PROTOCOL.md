# Check the F17 genus four carrier

Reconstruct the recorded degree-ten curve from the two quadratic covers.
Work over F17 with K defined by z⁴ + 3z³ + 1. Use the fixed source point
encoded by (82412, 10457) in the base-17 power basis. The four recorded
pullback pairs are (11412, 67543), (2398, 25932), (50724, 7044) and
(64862, 50465). The target order to check is 20,897.

In a dependency-free Rust replay, check the field, smoothness, four maps
and their degrees, the counts in extensions one through four, the point
order and the Frobenius sum of pullbacks minus the origin fibres.
Check the dual composite, and try a direct Jacobian calculation as a
second test. Include damaged inputs and a missing conjugate. Explain what
the equivariance proposition says about the construction.

This is a deterministic check of one toy example. There is no sampling,
speed comparison or general density claim. Record any failures, the
prior-art comparison and replay commands alongside this protocol.
