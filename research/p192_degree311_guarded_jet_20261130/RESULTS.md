# Guarded polynomial jets qualified at the fixed coordinate scope

The guarded jet evaluator recorded **645 base multiplications, 632 base
additions and one base inverse** on the actual P-192 R_6S input. The preceding
D/N/M dispatcher recorded 938 multiplications, 934 additions and one inverse
at the same base-core boundary. Signed output, ordinate scaling and both
guards are preserved. The degree-three toy regressed from 14M/10A to 29M/16A
on finite nonpole base-x inputs, and its pole core increased from 2M/2A to
4M/4A. All of these outcomes are retained.

All three original modes and all three fresh O2 modes passed. The three strict
semantic comparisons passed, and all eight corrupted-result comparisons
rejected. The additional wrong-derivative control passed all four checks:
its image remains on the codomain but differs from the exact signed reference.
These results qualify coordinate behavior and operation-call accounting at the
fixed scope; they do not establish a CPU or wall-time improvement.

## Requested scope and executed evidence

| Requirement | Original native evidence | Fresh qualification |
|---|---|---|
| Complete F49 source curve | All 2,401 affine coordinate pairs examined; 48 curve points including infinity, each evaluated with its negative; 24 base-x and 72 generic candidate calls; both finite poles retained | Same semantic record reproduced |
| P-192 signed coordinate panel | 45 main candidate/reference pairs: 35 base-x including infinity and 10 generic; 28 signed rational fixtures, R_6S ±, six signed translations and two explicit repeated reference inputs | Same semantic record reproduced |
| Actual CM carrier coordinates | Five base-x images equal separately constructed codomain scalar images; both companion actions and ten signed-distinct points on each curve pass | Same semantic record reproduced |
| Derivative-specific corruption | One extra R_6S candidate with negated R′, one extra generic reference, and separately declared control calls | Same corrupted output, ledgers and rejection checks reproduced |
| Strict replay and incomplete-record rejection | Exact schemas, mandatory checks, hashes, unique identities, signed references and counter formulas | Three comparisons pass; four one-sided and four self-comparison corruptions reject |

The six translated indices are {-3,-1,0,1,2,5}, each with both signs. Nonzero
indices use the unchanged generic fallback; j=0 and actual R_6S use base-x.
The two extra main P-192 inputs are the generator and the retained translation
shift. They remain in the count of 45. Every main candidate has a separately
saved generic reference; the 28 rational rows additionally retain their
frozen-base evaluator outputs, and the toy retains all 96 direct Vélu calls.
The derivative control is outside the main arm totals. Across the three original
modes there are 147 candidate-output ledgers and 147 separate generic-reference
ledgers, including that control; fresh replay repeats this schedule without
amortization. The two toy and three P-192 rejected-input dispatch invocations
are additionally retained as opaque qualification-call counts.

## Map and native per-call ledgers

The candidate adapts the existing Rust monic four-component Taylor-jet formula,
using descended D and one inverse of D(x). It caches x² between f and f′ and
returns (R(x), scale(y,R′(x))). The complete supplied extension ordinate is
scaled; no square root selects its sign. The unchanged normalized-map
constructor still validates D/N/M and the codomain before dispatch.

| Base-core boundary | Previous D/N/M dispatcher M / A / I | Guarded jets M / A / I | Previous / current Horner updates | Previous / current polynomial evaluations |
|---|---:|---:|---:|---:|
| P-192 finite nonpole base-x input | 938 / 934 / 1 | 645 / 632 / 1 | 934 / 620 | 3 / 1 |
| Toy finite nonpole base-x input | 14 / 10 / 1 | 29 / 16 / 1 | 10 / 4 | 3 / 1 |
| Toy finite pole | 2 / 2 / 0 | 4 / 4 / 0 | 2 / 4 | 1 / 1 |
| Infinity | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 | 0 / 0 |

M includes constant scalar products; A includes additions/subtractions. The jet
core performs 4 deg(D) updates even at a finite pole. For finite nonpoles, its
source formula is 4 deg(D)+25 M, 4 deg(D)+12 A and one opaque inverse. The
native records confirm 645M/632A for degree(D)=155 and 29M/16A for degree(D)=1.
The old and new raw records are separate; the predecessor is not rewritten.

| Additional actual R_6S boundary, unchanged between dispatchers | Count per call |
|---|---:|
| Extension-by-base ordinate scale | 1 |
| Coefficient products inside the scale | 2 |
| Source guard: extension-capable multiplication / addition | 4 / 2 |
| Target guard: extension-capable multiplication / addition | 4 / 2 |
| Source / target canonical point checks | 1 / 1 |
| Source / target curve checks | 1 / 1 |
| Separate generic reference, guards included: extension-capable M / A / I | 947 / 938 / 1 |

Both stored y coefficients are charged by scaling, including its zero constant
coefficient. Rational-y inputs charge their actual stored coefficient count;
toy y=0 inputs still record a scale call with zero coefficient products. Poles
have no scale or inverse, retain the finite source guard, and check the infinity
output. Infinity has no field arithmetic but retains both canonical/curve checks.
Generic candidate calls retain the frozen evaluator and its original counters.

The actual R_6S image is unchanged:

    x = 6168555544950184242414887816822496365669938290006818532407
    y = 71028849706025484652655211142082701546645073944500622021 W,
    W² = −1.

These ledgers count different kinds of calls and are not summed into equivalent
operations. GMP reductions, inverse internals, allocation and uninstrumented
field/group internals remain opaque. No timing ratio follows from the count table.

## Nonvacuous wrong-derivative control

The test-only path replaces the computed R′ by −R′ before scaling the actual
R_6S ordinate. Its x coordinate and denominator are unchanged; its y coefficient
becomes 6206072885680655279183134212065583714537263626445824339258. The target
curve guard passes, but exact signed comparison rejects. The four stored checks
are `still_on_target`, `exact_signed_reference_rejected`,
`nontrivial_signed_negative` and `denominator_preserved`.

The extra candidate costs **645M/633A/1I**, including one added subtraction,
plus the same scale and both guards. Its extra generic reference records
947 extension-capable M, 938 A and one inverse. One additional target membership
call, one target negation and one rejected exact comparison are separately
declared with opaque internals. The strict comparator binds this control to the
main positive R_6S input/reference and requires its complete candidate object
to differ only in the signed image and the one additional subtraction.
The toy rational-x images are 2-torsion, so this sign control uses R_6S to avoid
a vacuous equality. The test-only path rejects infinity, poles and generic-branch
inputs; those exclusions are implemented source constraints, not additional
executed negative-control fixtures in this schedule.

## Setup and coordinate-carrier work

Each P-192 mode reconstructs the supplied Fp5 kernel/map, validates coefficient
descent and normalization, and creates its own quadratic evaluator. Kernel
discovery is unperformed and unpriced. Jet setup additionally records
degree(D)=155, map degree 311 and the exact half-kernel root sum

    5831157360698322853983726045735935711743154466717402154439.

The toy values are degree(D)=1, map degree 3 and root sum 0. Each constructor
records one base negate/reduce call and one integer degree-formula invocation;
these fixed source-derived setup-call counts are not measured primitive-operation
counts. The constants are checked against the pinned polynomial coefficients.

| Original setup observation | Process CPU ns | Wall ns |
|---|---:|---:|
| Toy complete setup | 158,833 | 157,828 |
| Toy jet-constant setup, nested within toy complete setup | 1,345 | 1,403 |
| P-192 supplied-map setup | 295,091,289 | 295,102,303 |
| P-192 jet-constant setup, separate from supplied-map setup | 2,365 | 2,349 |
| Carrier supplied-map setup | 297,571,128 | 297,607,104 |
| Carrier jet-constant setup, separate from supplied-map setup | 1,091 | 1,052 |

These are single descriptive observations, not per-query prices or a setup
distribution. In particular the two toy intervals overlap and must not be added.
All phase receipts remain in the raw JSON; fresh modes independently repeat setup.

The source and codomain carrier each retain four scalar-construction calls with
1,148 group additions, and five subgroup-check scalar calls with 1,670 group
additions and five membership calls. Each companion action costs three group
additions and one negation. Signed-distinctness controls use ten negations;
sign/matrix controls use three additions, one negation and two membership calls.
The actual R_6S subgroup check uses one scalar call, 334 additions and one
membership call, and returns a nonzero point. These ledgers are unchanged from
the preceding coordinate study. They transport the carrier into E′⁴; they do not
construct a same-curve return or replace scalar multiplication by a cheap action.

The P-192 panel also retains six source and six target scalar calls, six additions
on each curve, seven source and six target negations, and all malformed/map/field
control invocations. The direct/frozen-base algorithms and these qualification
calls have explicitly opaque internals. Kernel Frobenius order five does not
establish an ideal-class cycle of length five.

## Replay, custody and reproducibility

Source [PR6093](https://github.com/isogeny-labs/crypto/pull/6093), commit
0a2f7737a18e6968948d96e00373956eafb034df, was published and its 32 changed
study blobs verified remotely before scientific calls. The original schedule
ended 2026-11-30T18:15:19Z with all three native exits 0. Fresh qualification
ended 2026-11-30T18:15:57Z with launcher exit 0 and empty launcher stderr.
Its 23-command roster consists of one build, three modes, three comparisons,
eight mutation creations and eight expected rejections. All positive commands
exited 0, all eight rejections exited 1, and all three comparison reports contain
`strict_full_scope_semantic_match: true`.

| Corruption | Recorded rejection |
|---|---|
| Changed output y | signed generic reference mismatch |
| Changed multiplication count | dispatch counter formula |
| False mandatory check | false/nonboolean check |
| Removed toy row | exact array scope required |
| Omitted check, compared with itself | exact key roster required |
| Omitted source hash, compared with itself | exact key roster required |
| Duplicated toy row, compared with itself | duplicate toy input |
| Missing signed reference ledger, compared with itself | exact key roster required |

Only `setup_duration`, `jet_setup_duration`, `evaluation_duration`,
`qualification_duration`, `total_duration` and `max_rss_kib` observations are
excluded from semantic equality. Every mathematical field, branch, ledger,
mandatory check and source/input hash remains included. Source lineage binds
the previous dispatcher, Rust jet implementation, unchanged bridge and replay.
Fresh compilation shares arithmetic with the original; direct toy Vélu is a
different map algorithm over shared field primitives, not independent arithmetic
replication.

Native wait4 receipts preserve argv, wall/user/system CPU, peak RSS and exit under
CPU 0, a 120-second deadline and 2-GiB virtual-memory cap per command. They include
process startup and timeout/taskset overhead. No occupancy monitor, A/A timing
comparison or L2 admission was performed. Existing local/Git custody applies;
artifact-store migration remains unavailable with InvalidAccessKeyId.

Evidence: [toy](publication/toy.json), [P-192](publication/p192.json),
[carrier](publication/carrier.json), [original archive](publication/local-20261130-a.tar.gz),
[fresh qualification archive](publication/qualification.tar.gz),
[result hashes](publication/RESULT_INPUTS.sha256), [source custody](publication/source-custody.json),
[frozen protocol](PROTOCOL.md), [run instructions](RUN.md), and
[preceding dispatcher results](../p192_degree311_basex_carrier_20261130/RESULTS.md).

The requested fixed-coordinate candidate, complete scopes, derivative control,
fresh semantic replay and eight corruption controls are qualified. Physical
per-query benefit, kernel discovery, a cheap same-curve action and full-order
scalar extraction remain open. A later timing experiment would need its own
frozen matched workload and admission rules; the present count comparison does
not supply that measurement.

The next concrete gap is guarded finite nonpole signed extension-point evaluation,
not the jet formula itself. Existing `resultant/flint_jet.hpp:81` already supports
extension jets; `resultant/runner.cpp:69` checked 32 nonrational Fp5 abscissas
without ordinates and the 310 kernel poles. Its complete signed fixture API
remains base-only. A separate successor can reuse that formula for the full F49
curve and the ten nonrational-x P192 translations, with canonical/source/target
guards, signed controls and separate extension/conversion/setup costs.
