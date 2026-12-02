#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
= Guarded jets preserve signed coordinates
Native local component results · 2026-11-30 · record 1815Z

All three original modes and fresh O2 semantic comparisons passed. All eight
corrupted-result controls rejected. The actual R6 derivative-sign control stayed
on the codomain but failed exact signed-reference equality as required.

#image("core-counts.svg", width: 100%)

#table(columns: (2fr,1fr,1fr), inset: 5pt,
 [Base-core boundary], [Prior D/N/M], [Four jets],
 [P192 R6 multiply / add / inverse], [938 / 934 / 1], [645 / 632 / 1],
 [Included Horner updates / polynomial evaluations], [934 / 3], [620 / 1],
 [F49 finite nonpole multiply / add / inverse], [14 / 10 / 1], [29 / 16 / 1],
 [F49 pole multiply / add; no inverse], [2 / 2], [4 / 4],
)

These are native arithmetic-call counts at the same base-core boundary, including
small-constant products. Jets reduce P192 core calls and increase toy work. They
do not establish a CPU ratio: reductions, inversion internals, allocations and
setup remain distinct. The prior counts are bound to PR6086 raw outputs.

For actual R6, each implementation separately uses one full-y scale with two
coefficient products, plus source and target guards. Each guard uses four
extension-capable multiplication and two addition calls, with canonical and
curve checks. The unchanged generic reference includes947M/938A/1I in its own
extension-capable units. None of these units is converted to GAE.

== Fixed signed scopes retained
All48 F49 points and their negatives:96 candidate calls,24 base-x and72 generic,
with96 generic and96 direct Vélu references; both finite kernel poles retained.
P192:45 main candidate/reference pairs,35 base-x and10 generic, plus28 frozen-base
references. Five base-x carrier points equal independently constructed codomain
scalar images and satisfy both companion actions. Ten signed orbit points remain
distinct on each curve. The actual computed [r]R6 is nonzero.

The image preserves the complete supplied y; no square-root sign recovery is
used. Infinity, poles, malformed/canonical/source/target guards, negative-M
normalization, signed translations, carrier sign and matrix controls remain.

#pagebreak()
== A wrong derivative can remain on the curve
The extra R6 control replaces computed R′ by −R′ before full-y scaling. Both
full guards pass, and a further membership check confirms the changed point is
on E′. It is the nontrivial negative of the generic reference, so exact signed
equality rejects. The comparator binds this control to the main R6 row and
requires only the point sign and one extra subtraction to change.

#table(columns: (2.2fr,1fr), inset: 5pt,
 [Extra control boundary, outside main arm totals], [Count],
 [Candidate base multiply / add / inverse], [645 / 633 / 1],
 [Full-y scale / coefficient products], [1 / 2],
 [Both full guards], [Retained],
 [Additional generic reference], [1 full call],
 [Additional membership / negation / rejected comparison], [1 / 1 / 1],
)
The toy rational-x images are2-torsion, making a y-sign control there vacuous;
actual R6 provides the nonzero ordinate needed for this test. Opaque internals
of membership, negation and comparisons remain explicit.

== Setup, carrier work and replay
Each mode retains jet setup: one base negate/reduce for the half-kernel root
sum and one integer degree derivation. P192 uses deg D=155 and map degree311;
its root sum is bound to the pinned D coefficient. Each P192 mode separately
reconstructs the full supplied Fp5 kernel/map. Discovery is unperformed/unpriced.
Jet setup has a separate descriptive clock; no setup reuse is inferred.

Carrier qualification retains1148 group additions on each scalar-construction
side,1670 on each five-point subgroup-check side, and three additions/one negation
for each companion action. R6 subgroup rejection uses334 group additions.
Signed-distinct and mutation controls, all references and opaque work remain in
the raw ledgers. Coordinate transport lands in E′⁴; it does not supply a cheap
same-curve CM action, quotient walk or full-order scalar extractor.

Source PR6093, commit0a2f7737a18e6968948d96e00373956eafb034df, preceded every mode;
32 remote source blobs matched and34 frozen hashes passed before and after.
Fresh O2 compilation was warning-free. The comparator requires complete schemas,
check/hash rosters, unique inputs, signed references and counter formulas. Only
six named timing/RSS observations are excluded. Shared field arithmetic means
fresh compilation is not independent arithmetic replication.

Eight mutations reject: altered y, count, false check, removed point, omitted
check, omitted hash, duplicated point and missing signed ledger. The last four
are compared with themselves, so equality cannot hide incomplete records.
Native resource receipts and complete archives are retained. Outer record clocks
are0.973s and24.801s including fresh compilation: different workflows, no timing
comparison. Local/Git custody applies; artifact migration remains unavailable.

See RESULTS.md, RUN.md and publication/RESULT_INPUTS.sha256 for full evidence.
The original scalar-extraction objective remains open.
