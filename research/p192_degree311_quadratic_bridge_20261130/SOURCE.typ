#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set par(justify: false)
= Degree311: a quadratic-input bridge
Prospective source checkpoint · 2026-11-30 · tracking PR 5878

The existing P192 isogeny has coefficients in the prime field, while its
frozen evaluator accepts only prime-field points. Round72 uses an actual
quadratic shift. This implementation adds a separate signed evaluator over
that quadratic field, preserving the original API and rejection controls.
It needs no degree-ten extension implementation.

#image("bridge-flow.svg", width: 74%)

== Implemented boundary
For the supplied kernel certificate, reconstruct the full degree311 map over
Fp5. Check coefficient descent, normalization and the target polynomial
identity, then evaluate D, N and M over Fp2. The new map returns full signed
points, classifies infinity and poles explicitly, and counts Horner and
curve-guard field calls. Public transport accepts exactly the Round72
coordinate/label/layout schema; receipts stay in a separate file.

== Development evidence only
The O3 build completed without warnings. The declared four-point F7-squared
development mode passed all ten named checks: O, (0,1), (2,3), and (W,3+W),
including signs, a kernel pole, nonrational input, and normalization/input
rejection controls. The frozen base-only API still rejects the valid extension
point. These are four selected development inputs, not full qualification.

#pagebreak()
== Frozen scientific obligations
After publication and executable freeze, enumerate all F7-squared affine
coordinate pairs on the degree3 toy source and compare every curve point
with direct Velu, including poles and signed images. For P192, require the
28 saved signed rational outputs, actual R_6S image, nonzero denominators,
target membership, generator order and nonrational doubled shift. The signed
translation indices are -3, -1, 0, 1, 2, 5.

A fresh O2 build must match every semantic result field; only explicitly
named timing/RSS observations are excluded. Deliberate changed-y,
changed-counter, false-check and removed-point copies must be rejected.
Field/group arithmetic is shared with the reference. This is not independent
arithmetic replication. No complete toy or P192 mode has run at this checkpoint.

== Cost and claim limits
Setup, conversion, qualification and each evaluation have separate native
resource receipts. Counts include both curve guards; inversions, reductions,
allocations and shared internals remain opaque where not instrumented. Kernel
discovery is supplied, not priced. Durations are descriptive observations,
not admitted speed comparisons. Each scientific process is limited to
120 seconds and 2 GiB virtual memory.

The later endpoint study must compare source/codomain witnesses and verify
recovered scalars against original G,Q, charging map/shift/target transport.
This source checkpoint does not perform that study, provide a CM extractor,
close a five-edge class cycle or solve full-order P192 extraction.

Sources: frozen replay.cpp and its REPORT/PROTOCOL; Round54 P192-shift.json;
Round72 extractor and protocol. The KB wrapper has no executable in this
runtime; repository and existing primary-source references are the fallback.
See PROTOCOL.md for scope, failure rules, citations and exact commands.
