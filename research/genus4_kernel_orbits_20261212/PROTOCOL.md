# Protocol for Frobenius on the F11 genus four kernels

Use the carrier, basis and rational checks of #7945 at
441926f4eee0a7f4c52243be99cb59902e6d646d. Work in a quadratic extension of
K = F(11^4). Construct halves of the elliptic branch points and check
their doubles. The four conjugate factors should give 16^4 distinct
points in A[4]. Compute pullbacks with the origin correction.

Determine the zero fibre of T on that finite product and write the
actual elliptic tuples. Independently record the image of A[4] in
Mumford form. The dual composite and degree identify that image with
the dual kernel. Test the Frobenius action on both sets against a
perfect pairing, including its action on the fourth roots of unity.

For each kernel record the orbits, exact fields of definition and
fixed counts split by order over degrees 1, 2, 4 and 8. Check both
binary maps, the geometric doubles, the rational kernels and all
smaller-field counts available in #7941 and #7945. Include negative
controls and a native replay. Give exact assumptions and disclose
any unresolved arithmetic. Use no discrete-log solving, randomness,
timing measurements or extrapolation.
