# Fixed public-coordinate Round72 coverage test

Tracking PR6117 registers this scope before implementation. No scientific mode
has run. Use a separate native adapter over the retained tail-row solver; do
not change a predecessor source, freeze, output or closed record.

## Question and unchanged target inputs

Measure the actual coordinate-search work and controls at two larger prefixes
on the same three historical public points. The unresolved objective is locating
the useful zero index across the full subgroup or supplying a priced coordinate
selector. A bounded no-hit is only a statement about that prefix. Final scalar
division is already implemented and is not the missing algorithm.

Use indices4,5,6, with exact names public_Q,mu_G,relation_lambda_G, from
research/cm-isogeny-attack-20261107/round57-p192/P192-degrees.json. These names
retain historical provenance; do not describe all three scalars as unknown.
The adapter imports their saved Q coordinates only. It must not use a generating
scalar, construct Q from a desired witness, or import planted fixture answers.

The historical input hashes are:

- round52-p192/input.json:
  25dd564a3bbe97139e8bc2e2a57a63191ed173e74493937eeda7c0a5f7d9e88f
- round54-p192/P192-shift.json:
  ebec6a4832b33307d855d248fb25434e77bdd111299481d512aa6fb628385268
- round57-p192/P192-degrees.json:
  4949cdc06b4d72372bb4691876722571cd725069ae75373565c13fb9fb1fdd72

All are relative to research/cm-isogeny-attack-20261107/. Restore exact tracked
bytes if sparse; a missing local file is not evidence that the historical input
does not exist. Freeze all three complete files and the executable dependency
closure. Each case retains their byte identities and its complete public input.

## Fixed main panel

Every target runs all four existing arms at both layouts:24 main outputs.

| Coverage | Width | Arm0/2 full blocks and direct tail | Arm1/3 clipped paired blocks | Product chunk width |
|---:|---:|---:|---:|---:|
| 1024 | 32 | 15 blocks,49 tail indices | 16 | 6 |
| 4096 | 64 | 31 blocks,97 tail indices | 32 | 8 |

These are source-derived layout predictions, not executed measurements. Arm bit0
selects the clipped paired tail; bit1 selects the ordinary FLINT row multipoint
backend. No arm implements Kedlaya–Umans evaluation. Each main input uses U=G,
alpha=1,beta=0 and the actual retained nonrational shift R_6S. Prefix indices are
0 through coverage−1. Clipped candidates must not create extra witnesses.

Each case runs cold and separately imports/checks its field/curve/points. The
unchanged solver receives only G,Q,P,U,r,alpha,beta,coverage,width. Preserve its
complete result, including layout, costs, surface transcript and zero chunks.
For a witness j, recovery checks (j+beta)k=j−alpha and finally [k]G=Q. With U=G,
a nonzero denominator would yield a candidate scalar; a no-hit supplies none.

## Separately charged references and controls

For each of24 cases, independently walk the two shifted coordinate sequences
over the complete selected prefix. Count every addition, equality check, parse,
membership/scalar check and witness/recovery verification at its named boundary.
This reference is not called inside solve and is not amortized across arms.
It shares arithmetic with the candidate, so it is not independent arithmetic
replication. Candidate and reference costs must not be mixed into one ratio.

For each case also construct U=[17](G−Q) solely from the supplied coordinates,
with labels alpha=17,beta=−17. Run the same full prefix, all guards, a separately
charged sequential reference and qualification. Require exact witness17,
zero_denominator status and null scalar. This is a rejection control, not a
new target or useful recovery. Retain its construction, candidate, reference,
localization, verification and resource work outside the main totals.

Each case includes one invalid-public-label solve invocation which must reject.
Account for its setup/construction and explicitly identify pre-exception solver
internals as opaque. Rejection never makes that work free. Thus the original
schedule has24 main solver results,24 zero-denominator solver results and24
additional rejected-label invocations. Any unexpected result invalidates the
component at this fixed scope; preserve it and repair additively.

## Strict native qualification

The native audit requires the exact24 unique target/coverage/arm tuples and
their prescribed filenames. It checks all mandatory root/nested/check/hash
rosters, public input bindings and mathematical result/ledger requirements.
All arms must agree on signed witnesses, recovered scalars/statuses and
sequential-reference outcomes. Transcript equality is required within arm
pairs0/2 and1/3, not between different tail layouts. Unlike-arm cost ledgers
are retained separately and are not required to match.

Fresh O2 compilation repeats the24 cases, followed by24 strict per-case semantic
comparisons and a fresh aggregate audit. Exclude only explicitly named duration
and RSS observations. Every public coordinate, result, witness, layout, counter,
required check and source/input hash remains included. Comparison/audit arithmetic
and its references are additional qualification work with separate ledgers.

Six case-artifact mutations must reject: scalar changed to1; zero-denominator
witness17 changed to18; changed solver cost; missing solver ledger; omitted
mandatory check; omitted input/source hash. Cost corruption is compared against
fresh output; missing-ledger/check/hash controls compare corrupted copies with
themselves. Two explicit audit-manifest corruptions must also reject: an omitted
case and a duplicated case. Equality alone must not qualify incomplete records.
All eight required rejections have exit1 and a specific retained error message.

The exact observation exclusions are input_import_duration, setup_duration,
solver_duration, reference_duration, qualification_duration,
control_construction_duration, invalid_label_duration, total_duration and
max_rss_kib. Audit and comparison re-import the inputs, repeat the complete
sequential walks and signed qualifications, and retain separate checker group
ledgers. They do not rerun the solver or independently regenerate its full
polynomial/FLINT count values. Schema/invariant checks plus fresh exact equality
provide the recorded counter qualification boundary.

## Costs, custody and stopping rules

Keep import/field/curve setup, public-input preparation, main solver stages,
reference, qualification, zero control, rejected-label call, comparisons and
audits separate. The inherited solver counts group calls, outside-group Field
calls, FLINT interfaces/conversions and logical slots at its existing boundaries.
Setup opaque-call entries are source-derived fixed invocation counts, while
GroupCalls counters increment actual calls. Preserve that distinction.
Group/inversion/GMP/FLINT internals, uninstrumented helper conversions/negations,
allocation, byte parsing and comparisons not explicitly counted remain named
opaque obligations. Logical slots are not peak bytes. Native wait4 receipts add
whole-command wall/user/system CPU, peak RSS, argv and exit, including wrapper
startup. No omitted work may be described as free or assumed amortized.

Original wrapper:24 cases plus audit,25 commands. Fresh wrapper:one build,
24 cases,24 comparisons,audit,12 case-mutant creation/rejection steps and four
audit-manifest mutation/rejection steps,66 commands. Every command uses CPU0,
120 seconds and2GiB virtual memory under the existing authorized native local
route. Retain every independent original case even if another fails; failed
qualification cannot promote a result. Preserve stdout/stderr/exits and start/end
UTC receipts, plus pre/post source/runtime/executable and output manifests.

Review and compile source without scientific modes; freeze immutable binaries,
source, protocol, wrappers, raw inputs and runtime/header closure. Publish and
check remote source blobs before creating a clean-source benchmark record and
running original/fresh modes. Use exclusive new output paths. A source repair
after any scientific call needs new freeze/record/output identities. Do not
overwrite failed or completed evidence. No A/A,L2,S3,matched-rho or timing-ratio
admission is proposed. Record resources descriptively and native costs with
their actual units. Existing local/Git custody authorization applies.

## CM and retained source context

The previous complete F211 j=0 CM controls preserved witness sets and solver
ledgers; target-only transforms retained extra conversion work. P192 Frobenius
on rational subgroup points, a long scalar mu, and kernel Frobenius order5 do
not provide a cheap same-curve CM action or a degree311 ideal-class cycle.
The signed degree311 carrier checks transport into E′⁴ and leave these gaps open.
This coverage panel tests the actual coordinate locator; it makes no new CM
mechanism, quotient-walk gain or full-order extraction claim.

Sources checked through retained direct repository review (KB MCP/wrapper and
Conductor unavailable):

- ../p192_round72_tail_multipoint_20261130/extractor.cpp: solve, exact public
  import, historical target selection and final scalar verification.
- ../p192_round72_tail_multipoint_20261130/row_evaluator.inc: four arms and
  ordinary row evaluator, explicit FLINT boundaries.
- ../p192_round72_tail_multipoint_20261130/RESULTS.md: complete finite controls,
  three earlier actual prefix27 no-hits and separate CM scope.
- ../p192_degree311_round72_endpoint_20261130/RESULTS.md: endpoint257 planted
  target controls and unchanged transported extractor ledgers.
- ../p192_degree311_signed_extension_jet_20261130/RESULTS.md: fixed signed map
  and carrier costs; full-order search and same-curve action remain open.
- ../cm-isogeny-attack-20261107/round47-p192/report.md and round48-p192/report.md:
  earlier three-coordinate labelled transition and the still-conditional
  point-descending invariant. Do not repeat known-scalar controls as a selector.

No novel algorithm or completed original scalar-extraction objective is implied
by implementing or completing this panel.
