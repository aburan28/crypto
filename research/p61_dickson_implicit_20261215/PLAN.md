# Implicit lifts and signed multiplicities

15 December 2026 · [PR #8388](https://github.com/isogeny-labs/crypto/pull/8388) · Fixed before the new numerical checks

Start from the [Dickson roots](../p61_dickson_m7_20261127/PROOF_NOTE.md) and [rank study](../p61_dickson_blocks_20261215/REPORT.md). Semaev's [2015 paper, §4.1](https://arxiv.org/pdf/1504.01175#page=5) treats extension-only contributions at shortest length. Test what can be retained at a fixed length, allowing the repeated abscissae, signs and cancellations in the [ordinary coefficient contract](../p61_dickson_coefficients_20261215/PLAN.md). [pcc:unverified]

## Finite controls

- For P-61, change the constant of the curve from B to −B. Use the same set of 1,024 roots under x ↦ −x, because −1 is a nonsquare. The expected complement of 486 rational coordinates has 538 entries. Repeat both independent [radius-three censuses](../p61_dickson_multiplicity_20261215/REPORT.md) on this fixed twist. Require agreement of whole sorted lists by count and digest. If a collision occurs, retain it as a failed hypothesis. Do not change the fixture. Recheck the inherited rational census. No input point or search interface. [pcc:unverified]
- Use small nonsingular curves with and without rational two-torsion. Compare an actual extension-group calculation to rational enumeration through seven terms. Include shorter lengths, all endpoints, repeated coordinates, empty intersections, failed queries, opposite signs, and an intentional negative control for an unjustified conversion. Check both ordinary and sign-symmetric weighted counts. [pcc:unverified]
- Test a purely abscissa-based geometric count against signs by propagating binary forms including infinity. Exercise zero and repeated roots of the forms. Check exact separation using formal convolution independently of any short-relation test. Include an independent small example with extra short relations. [pcc:unverified]
- Record the per-tuple algebra, count interfaces and missing costs. Compare the shortest-length shortcut, general correction and stronger conclusions conditional on a clean finite census. Give no extrapolation of an exact finite injectivity test. [pcc:unverified]

All tests are deterministic mathematics on public synthetic sets. No random streams, timing measurements, benchmark changes or external services. Use offline native programs in sequence with a 4 GiB address-space cap and a 600-second safety timeout per executable. Keep enough in ordinary Git for an offline replay. No S3, target solve or performance claim.
