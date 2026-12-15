# Protocol for comparing the two F11 kernel modules

Freeze the coordinate conventions of PR #7952 at
43040f7d74cd934a6c050abdfe2829728da57c9a. Use both 256-row tables
and the product of three cyclic groups of order four and two of
order two. Frobenius acts by power 11 on the fourth roots of unity.

Derive the full set of equivariant homomorphisms by choosing the images
of the two module generators and testing their relations. Compare
the resulting parameter formula with a finite scan, using an independent
invertibility test. Look for an explicit map and inverse and determine
whether a perfect symmetric or alternating pairing can result. Test
symmetry, skew symmetry and vanishing diagonal separately in modulus four.

Check the results against the published coordinates and Frobenius edges
of both kernels. Supply a native replay, negative controls, exact counts
with denominators and a source-linked report. Limit claims to these
two finite groups, without discrete-log solving or conclusions about
the ambient varieties.
