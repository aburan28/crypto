#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
= Degree-311: base-field-x dispatch and carrier coordinates
Prospective source checkpoint · 2026-11-30 · native local controls

The existing normalized map is (N(x)/D(x)², y M(x)/D(x)³), with
M=N′D−2ND′ and D,N,M in Fp. For x in Fp, evaluate the polynomials and inverse
in Fp, then scale the full signed extension y. Both full curve guards remain.
Nonrational x uses the existing generic evaluator unchanged.

#image("flow.svg", width: 100%)

#table(columns: (1fr, 2fr), inset: 5pt,
 [Fixed scope], [Required coordinate evidence],
 [F49 degree-three control], [All 48 points and their negatives; direct Vélu and generic outputs; both finite poles],
 [P-192 degree-311 panel], [28 saved signed rational fixtures, actual R_6S ±, signed translations j=−3,−1,0,1,2,5, and infinity],
 [Transported carrier], [Five points Y_i=phi([mu^i]G) equal independently constructed [mu^i]phi(G); both matrix actions; ten signed images distinct],
 [Negative controls], [Malformed coordinates, normalized-map sign/target errors, carrier sign/matrix/subgroup checks; four altered-result plus four common-omission rejections],
)

== What the experiment can establish
Exact dispatch compatibility and its separate base-core, scale and guard costs.
The carrier check concerns actual points in E′⁴. It does not construct a dual
return, a cheap mu action or a quotient walk. Full-order extraction stays open.

Each P-192 mode charges full reconstruction from the supplied Fp5 kernel in its
setup receipt. Kernel discovery is unpriced. Candidate/reference calls, scalar
construction, subgroup checks and verification remain distinct. Uninstrumented
GMP/field/group internals are opaque. No GAE conversion or timing ratio is used.

Source review, immutable native executable and input/runtime hashes precede
publication and calls. CPU 0, 120 seconds and 2 GiB per command; native wait4
receipts, fresh O2 replay and eight rejected-result controls retained. Existing local/Git
custody applies; no L2, S3 or dedicated occupancy admission.

== Sources and prior evidence
Bostan–Morain–Salvy–Schost, section 4.1, Proposition 4.1, supplies the normalized
ordinate derivative identity. Banegas–Gilchrist–Le Dévéhat–Smith addresses
rational isogeny evaluation with extension kernels. Exact links and repository
source identities are in PROTOCOL.md. KB wrapper and Conductor are unavailable;
repository evidence is the declared fallback. No novelty claim is made.

Endpoint PR 6076 reports 72 replayed outputs, six planted recovered targets and
36 equal paired solver ledgers plus transport work. This successor tests a new
coordinate implementation; it does not turn that endpoint result into a speedup.
