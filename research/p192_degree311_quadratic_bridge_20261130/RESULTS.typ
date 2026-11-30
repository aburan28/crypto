#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set par(justify: false)
= Actual Round72 shift: degree311 bridge
Qualified coordinate compatibility · 2026-11-30 · source PR 5892

The actual quadratic shift R_6S maps to the constructed degree311 codomain
with nonzero denominator and a nonrational doubled image. Its signed
translations agree with the target group law. This supplies the tested shift
bridge needed for the later Round72 source/codomain experiment.

All 48 toy extension-field points agree with direct Velu, including infinity
and both finite kernel poles. All 28 saved signed rational P192 fixtures and
the signed translations at -3, -1, 0, 1, 2, 5 agree. The toy record has 12
passing named checks; the P192 record has 23. Kernel reconstruction,
coefficient descent, normalization and target identity match frozen inputs.

#image("shift-calls.svg", width: 100%)

The image of the actual shift, in Fp[W]/(W²+1), is:
#text(size: 8.5pt)[
x = 6168555544950184242414887816822496365669938290006818532407 \
y = 71028849706025484652655211142082701546645073944500622021 W
]

#pagebreak()

== Replay and deliberate failures
A fresh O2 build reproduced every semantic field in both complete outputs.
Only five explicitly declared resource fields were excluded. Changed y and
changed cost copies failed semantic comparison; a false check failed its
boolean condition; a removed point failed complete scope. Both diagnostic
builds had zero warnings. All 25 frozen hashes still matched. Arithmetic
primitives are shared; this is not independent arithmetic replication.

== Observed resource boundary
The P192 correctness process recorded 388,547,626 CPU ns, 388,569,186 wall ns
and peak RSS 6,928 KiB. Supplied-map reconstruction/qualification setup recorded
341,727,271 CPU ns; the qualification phase 44,127,214 CPU ns. The actual shift
call recorded 500,492 CPU ns. These are single descriptive observations,
not A/A-admitted timing comparisons. Nested timings are not additive totals.

The supplied kernel generator's discovery is unpriced. GMP/group internals,
allocation, reductions and inversion internals are opaque where not counted.
Whole-process resources include their execution. The generic Field reference
is not a fastest-evaluator claim, cold ECDLP price or GAE total.

== Custody and remaining work
Source 89ce9b8ca410b0e5e5403addad2674184ff9444f was published before calls;
all 27 study blobs matched remote Git. Raw/replay archives, JSON and hashes
are linked in README/RESULTS.md. Local CPU0 pinning, no dedicated occupancy
monitor, no L2 or S3 admission; existing local/Git custody applies.

Public --transport and the source/codomain Round72 scalar/witness/cost
comparison remain unrun. The next experiment must preserve labels and verify
recovered scalars against original G,Q, charging all transport. Full-order
P192 extraction and a KU backend remain open. No class-cycle claim is made.
