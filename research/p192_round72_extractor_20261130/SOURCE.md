# Coordinate extractor: source checkpoint

The missing Round72 extractor is implemented in native C++/GMP. It accepts Q
solely by coordinates, localizes zero-valued baby/chunks, verifies signed point
pairs and extracts a scalar only when the resulting denominator is invertible.
The complete prospective tests and accounting boundaries are in PROTOCOL.md.

Development builds 01 and 02 and the F11 k=0..3 tests passed before source
freeze. The full finite suites, P192 prefix controls and CM transport tests
have not run at this checkpoint. No scientific outcome is asserted here.

The CM arm transports the entire F211 j=0 problem through an explicit cubic
endomorphism and separately transforms only the target. It records actual
extraction work and tests scalar invariance versus the changed-generator-basis
effect. This is a finite coordinate control, not a P192 cheap-endomorphism claim.

The unchanged Round71 formulas and existing GMP field/group implementation
are reused. The direct-index reference shares those arithmetic primitives;
an independently implemented arithmetic verifier remains a separate obligation.
No timing comparison is part of this correctness run. Existing degree311
benchmark dashboards stay unchanged because they describe different workloads.

Source/runtime hashes are fixed before execution. Incremental raw rows survive
later failures. The diagnostic source rebuild must reproduce every result and
counter; altered scalar and witness outputs must fail native replay.

Sources: Round71 surface-product-proof.md and native/src/surface.rs; Round72
scope.json; retained P192 degree311/class-group assessment; Jao–Miller–Venkatesan
theorem 1.1 and Figure 1 (linked in PROTOCOL.md). KB and Conductor executables
are absent; the documented source fallback applies. Original local public-fixture
and Git custody authorization continues, with S3 unavailability recorded.
