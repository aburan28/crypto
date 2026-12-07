#set page(paper: "a4", margin: 16mm)
#set text(font: "DejaVu Sans", size: 9.5pt)
= Round72 public-coordinate coverage plan
Source checkpoint · 2026-11-30 · tracking PR6117 · no scientific modes run

The test retains public_Q, mu_G and relation_lambda_G from the hash-pinned
Round57 source. Only their existing coordinates enter the solver. Names preserve
historical provenance; they do not establish that all three scalars are unknown.
No Q is synthesized from a chosen witness or generating scalar.

#image("flow.svg", width: 100%)

== Fixed coordinate scope
#table(columns: (1fr,1fr,2fr,2fr), inset: 5pt,
 [Coverage], [Width], [Full blocks / tail], [Clipped paired blocks],
 [1024], [32], [15 / 49], [16],
 [4096], [64], [31 / 97], [32],
)
Three targets × two layouts × four arms gives24 main outputs. Arm bit0 selects
the paired clipped tail; bit1 selects ordinary FLINT row multipoint evaluation.
This is not a Kedlaya–Umans backend. Layout entries are source-derived predictions.
The retained nonrational shift and all subgroup/label guards remain required.

Each case includes a separately charged sequential signed-coordinate reference.
Construct control U=[17](G−Q), alpha=17,beta=−17 using only coordinates; require
exact witness17,zero-denominator status and no scalar. Retain control construction,
solve, reference and qualification costs. An extra invalid-label solve must reject.
Original scope:24 main and24 zero-control results, plus24 rejected-label calls.

== Checks that precede a qualified result
Audit exactly24 unique target/coverage/arm identities. All four arms must agree
on witnesses/status/scalars; paired transcript comparisons are0/2 and1/3.
Unlike-arm costs remain separate. Fresh O2 repeats the full panel and all24
strict comparisons. Mathematical fields, counters, source/input hashes and
mandatory schemas remain included; only named duration/RSS observations differ.

Eight corruptions must reject: changed scalar,changed zero-control index,changed
cost,missing ledger,omitted check,omitted hash,missing case andduplicated case.
Incomplete case copies are also compared with themselves. Shared arithmetic
means neither fresh compilation nor the sequential reference is independent
arithmetic replication.

== Complete boundaries and custody
Retain import, field/curve setup, every candidate stage, references, controls,
localization, verification, logical slots, native CPU/wall/RSS, argv and exit.
Group/Field/FLINT calls have opaque internals and different costs. Uninstrumented
helpers are named explicitly; rejected work is not free. No setup amortization,
CPU ratio, A/A,L2,S3 or matched-rho advantage is admitted.

Original25 commands; fresh66 commands with8 required rejection exits. Per command:
CPU0,120 seconds,2GiB virtual memory. Source review/compile-only, immutable freeze
and checked remote publication precede execution. Preserve failures and use new
identities for repairs. Existing local/Git custody authorization applies.

== Open objective and source context
Scalar recovery from a useful signed witness is already implemented and checked
against the original G,Q. Locating that index over the full subgroup, or supplying
a priced coordinate selector, remains unresolved. Bounded no-hits do not solve it.
Prior F211 CM and transported E′⁴ carrier checks remain separate; they provide
no cheap same-curve P192 action or quotient-walk gain.

See PROTOCOL.md and the retained tail-multipoint extractor/row evaluator,
degree311 endpoint results and signed-extension results. Direct repository
review substitutes for unavailable KB/Conductor tools; no novelty claim is made.
