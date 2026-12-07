# Candidate M61 Dickson lift counts — unqualified scratch

These three files copy the earlier native Rust lift-count scratch receipt
byte for byte. The call preceded this follow-up, but did **not** pass the
repository's S3 pre-run checkpoint gate. Its seven lines are therefore
inputs to a conditional finite-cost sensitivity table, not admitted
measurements or a solver result. The source has no target-point or
unknown-scalar input. It checks the norm-one torus order, enumerates
distinct Dickson roots, and counts rational curve lifts.

The preflight file pins the original source/binary hashes and resource
cap. The binary is not committed. A future qualified census requires a
fresh checkpoint-admitted, source-frozen call and an independent
verifier. No replay was launched for this PR.
