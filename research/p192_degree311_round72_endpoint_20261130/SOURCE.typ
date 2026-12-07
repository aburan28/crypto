#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set par(justify: false)
= Degree311 endpoint extraction controls
Prospective source checkpoint · 2026-11-30 · native C++ / GMP / FLINT

The previous study qualified the actual Round72 quadratic shift under the
degree311 map. This experiment next exercises the public transport interface
and asks whether the same bounded witnesses and recovered scalars survive on
the constructed codomain, with every transport call charged separately.
No scientific endpoint mode has run at this checkpoint.

#image("flow.svg", width: 100%)

== Fixed matrix and predictions
Nine synthetic public-coordinate inputs use coverage257, width16. For U=G
and U=G+Q, plant witness t at 16,17,256,257 by constructing the target outside
the solver. The formulas are k=(t−1)/t and k=(t−1)/(t+1), respectively, modulo
r. Keep fixture answers in a separate file. A ninth Q=2G, U=G−Q case should
produce a zero-denominator rejection at witness1.

Each of four solver arms runs on both endpoints: 72 public-coordinate outputs.
Per arm/endpoint, predict six recoveries, two outside-prefix no-hits and one
zero-denominator rejection. Compare actual complete witness sets; verify any
returned scalar against original G,Q. Polynomial surface hashes can change
across curves and are not used as a transport invariant.

== Costs and controls
Retain nine complete supplied-map setup receipts and all four separately
counted point evaluations per invocation, even for repeated coordinates.
Keep each solver's stage ledger and original-point verification costs.
Same-arm ledger equality is a falsifiable cost hypothesis, not an acceptance
condition: a difference is a result to preserve. Group and field call types
remain separate; uninstrumented internals are opaque, with timed boundaries.
Supplied-kernel discovery is unpriced; no GAE conversion is inferred.

Each command has a 120-second limit, 2-GiB virtual-memory cap and CPU0 pinning.
Native wait4 receipts describe whole-process resources. Per-case arithmetic
qualification is separate from solver costs. Fresh O2 builds repeat all public
transports and solver calls; semantic comparison excludes only declared
resource fields. Changed coordinates, costs, scalars and scope must reject.
All frozen sources, input hashes, command logs and failed attempts are retained.

== Reproduction and limits
PROTOCOL.md fixes the schedule and sources; build/run/replay scripts and the
native comparator implement it. Source and immutable executables are published
before scientific calls. Existing local/Git custody applies; no S3 or L2
admission and no timing ratio is claimed. Arithmetic primitives are shared,
so this is not independent arithmetic replication. Full-order scalar extraction
and an input-coordinate method for choosing useful labels remain open.
