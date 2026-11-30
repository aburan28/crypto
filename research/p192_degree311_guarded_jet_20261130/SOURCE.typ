#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 9.5pt)
= Guarded polynomial jets for signed isogeny coordinates
Frozen candidate protocol · 2026-11-30 · no execution result yet

The prior base-x dispatcher evaluated D, N and M separately. This candidate
computes four divided derivatives of D in one monic Horner pass, reuses one
inverse and cached x², and evaluates the normalized x-map R and its derivative.
The output remains (R, y R′), preserving the full signed extension ordinate.
Full canonical/source/target guards, explicit infinity/poles and the frozen
generic fallback for nonrational x remain mandatory.

#image("flow.svg", width: 100%)

#table(columns: (1fr, 2fr), inset: 5pt,
 [Fixed main scope], [Required evidence],
 [F49 degree-three map], [All 48 points and negatives; 96 calls, direct Vélu and generic references; both poles],
 [P192 degree-311 panel], [45 candidate/generic pairs, including 28 signed rational fixtures with additional frozen-base references, actual R6 ± and six signed translations],
 [CM carrier], [Five signed scalar-image equalities; source and target companion actions, ten signed points distinct, subgroup and mutation controls],
 [New derivative control], [Negated computed R′ at actual R6 remains on the codomain but must fail exact signed-reference comparison; extra work counted separately],
)

== Exact boundaries before measurement
Retain every base arithmetic call, jet step, extension scale/coefficient product,
both guard ledgers and generic references separately. Small-constant products
remain multiplication calls. Cache x² between f and f′. The prospective core
count645M/632A/1I is source-derived, not a result. Prior938M/934A/1I uses the same
base-call labels; no physical-cost or timing ratio follows from that comparison.

Each P192 mode reconstructs the supplied Fp5 map independently. Kernel discovery
is unperformed and unpriced. Scalar construction, subgroup and matrix work,
reference evaluations and all extra controls remain qualification costs. GMP
internals, allocations and uninstrumented field/group work remain opaque.

Publish reviewed native sources, immutable binaries and exact input/runtime
hashes before scientific modes. CPU0,120 seconds and2 GiB per command; preserve
native wait4 resources. Fresh O2 replay, strict complete-record comparisons and
eight corruption controls are required. Equality of two incomplete copies does
not qualify the result. Preserve all failures and use new output paths.

== Evidence and limits
Formula source: Rust BasePolynomial::jets/evaluate at base_polynomial.rs:111;
normalized derivative identity: Bostan–Morain–Salvy–Schost, section4.1,
Proposition4.1. Full links, exact scopes and custody are in PROTOCOL.md.
The prior dispatcher results are PR6086; this separate candidate is PR6088.

Coordinate transport lands in E′⁴. Cheap same-curve CM action, a quotient walk
and full-order scalar extraction remain open. Existing local/Git custody applies;
artifact migration credentials are failing, with no S3 or L2 admission. KB and
Conductor are unavailable; repository/primary sources are the declared fallback.
