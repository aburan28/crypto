# Genus four pullbacks over polynomial residues

Start from the fixed odd quartic-extension cases q = 11 and 41. Use the
order-four parameter at 11 and the order-three parameter at 41. Check the
recorded source orders 14,768 and 2,828,996 and prime factors 71 and
707,249, the F11 curve and both sets of projective counts. Derive the
F41 model. Use the power-basis ordering from the earlier notes.

Scan packed abscissas in increasing order. Choose the lower packed ordinate
and multiply by the cofactor. Seek the first nonzero prime-order point
with a regular pullback containing a non-rational point over K = F(q⁴).
Require four distinct abscissas per fibre, disjoint conjugate fibres,
valid denominators and a degree-four finite compact representative for
the trace. Report any rejected cases and the selection scope. If the
first 256 abscissas provide no such example, retain a split control and
report the limitation or use an independently identified test fibre.

In native Rust, reconstruct both curves and the maps, compute pullbacks
in residue rings, correct the origin, reduce the trace, project both the
original and compact divisors and check the dual action. Include negative
controls, a source-linked report and replay instructions. This is a
deterministic verification of two examples, without timing or sampling
claims. The study is separate from PR #7932.
