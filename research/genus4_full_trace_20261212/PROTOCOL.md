# Check the two rational groups of the F11 genus four carrier

Fix the model and first projection in the F11 witness of PR #7936,
commit 47797bec97c42cd1ac715aa52b0dfd27df15d3d6. Work in the packed
power basis for z⁴ + 4z³ + 1. Include the origin and every affine point
of the elliptic curve over K = F(11⁴). The expected group size is 14,768.

For every input, classify the individual pullback and possible collisions
between conjugates. Add individual divisor classes even when conjugate
supports overlap. For exceptions use the identity P = (P + T) − T with
two independent admissible translations. Keep the original residue
calculation as a check on the common domain and reproduce its fixed
point (12413,9848) and compact image.

Construct the reverse map independently from points on the genus four
curve. Enumerate the rational Jacobian, check the two composites against
multiplication by four and check additivity on generating sets. Record
kernel elements, image sizes and fibre counts, including torsion and
exceptions. Include negative controls and a reproducible whole-table
digest or specify a concrete obstruction if coverage fails.

Use deterministic native Rust with no discrete-log computations,
random choices, timing measurements or extrapolation. Publish the
sources, records and a source-linked visual report in this directory.
