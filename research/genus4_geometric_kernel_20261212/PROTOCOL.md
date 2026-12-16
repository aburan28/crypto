# Protocol for geometric two-torsion on the F11 genus four carrier

Use the F11 curve and four conjugate maps in #7936. Compare with #7941,
commit 446120acb3d5e94f7150c0044a64b81b12e674f5. Freeze the field packing, origin,
Weierstrass chart and order of elliptic roots from those studies.

1. Enumerate all ten branch roots in the quartic field. Include the
   origin fibre in pullbacks, handle paired points with even multiplicity
   and compute pushforwards independently from individual branch values.
2. Compute the maps on both 256-element geometric two-torsion spaces.
   Check the Weil pairing adjunction exhaustively, including complement
   independence, compositions and compatibility with Frobenius.
3. Use the degree and dual composite of the isogenies to recover their
   elementary divisors. Test the fixed subspaces against the two explicit
   rational kernels in #7941. Check for fixed elements of exact order four
   separately. Two-torsion alone cannot rule them out.
4. Record exact counts and negative controls, give a reproducible native
   check and cite the assumptions behind the geometric argument. Report
   any unresolved steps. Use no timing, sampling or discrete-log solving.
