# Guarded signed extension jets qualified at the fixed coordinate scope

The nonrational-x P-192 jet arm recorded **646 extension multiplications,
632 additions and one inverse**, with the full signed-y multiplication included.
Its two guards add eight multiplications and four additions: **654M/636A/1I**
at the guarded boundary, compared with the separate frozen D/N/M reference's
**947M/938A/1I**. These are native Field API call counts, not equal-cost machine
operations or a timing result. The degree-three toy regressed at the same guarded
boundary from **23M/14A/1I to 38M/20A/1I**.

All three original modes and all three fresh O2 modes passed. Three strict
semantic comparisons passed, and all ten corrupted artifacts were rejected.
The two separately charged wrong-derivative controls remained on the codomain
while failing exact signed-reference equality. The study qualifies coordinates,
guards and call accounting at the fixed scope. Full-order scalar extraction,
a cheap same-curve action and a quotient-walk gain remain open.

## Requested and executed scope

| Fixed requirement | Native original evidence | Fresh qualification |
|---|---|---|
| Complete F49 curve | All 2,401 affine coordinate pairs examined; 48 curve points including infinity, each evaluated with its negative; 24 base-x and 72 extension-jet calls; both finite kernel poles retained | Complete semantic record reproduced |
| P-192 signed panel | 45 main candidate/reference pairs: 35 base-x including infinity and 10 extension-jet; 28 signed rational fixtures, actual R_6S ±, six signed translations and two repeated reference inputs | Complete semantic record reproduced |
| Coordinate carrier | Five base-x images equal separately constructed codomain scalar images; source/codomain companion actions and ten distinct signed points on each curve | Complete semantic record reproduced |
| Derivative-specific corruption | Extra base-x R_6S and nonrational-x j=1 candidates, each with an extra generic reference and four passing rejection checks | Both complete control records reproduced |
| Malformed extension inputs | Off-curve j=1 input and noncanonical second x coefficient rejected before map arithmetic | Both controls reproduced |
| Strict replay | Exact schemas, mandatory checks, hashes, unique identities, signed references, control bindings and counter formulas | Three comparisons pass; ten corruptions reject |

The translated indices are {-3,-1,0,1,2,5}, each with both signs. Nonzero
indices use `extension_jet`; j=0 and actual R_6S use `base_x`. Generator and
translation-shift reference calls are explicit repeats included in the P-192
total of 45. Every main candidate has a separately saved generic reference.
The 28 rational rows also retain frozen-base outputs; the toy retains 96 direct
Vélu references. The derivative controls lie outside the main arm totals.

Across the three original modes there are 146 main candidate-output ledgers
and two derivative-control candidate ledgers, with 148 separate generic-reference
ledgers. Fresh replay repeats that schedule without amortization. Two toy, three
retained P-192 and two new extension-input rejected dispatch invocations are
additional, explicitly named opaque qualification calls. These seven rejected
calls are not included in the 148 saved candidate outputs.

The finite toy poles have rational x. Neither the complete F49 curve nor the
fixed P-192 panel exercises a nonrational-x kernel pole. The extension D=0 path
is implemented but remains unqualified by an executed fixture in this schedule.
Base-arm poles and infinity are exercised. Test-only derivative-path exclusions
at infinity, poles and the wrong branch are source constraints, not extra
executed negative fixtures.

## Formula, measured calls and conversion boundaries

This candidate reuses the existing extension-jet formula from
[`flint_jet.hpp`](../p192_fp5_velu_20261129/resultant/flint_jet.hpp), adapting the
same cached-x² implementation as the preceding guarded base arm. For four monic
Taylor jets of D, write L=j1/j0, U=j2/j0, V=j3/j0, S2=L²−2U and
S3=L³−3LU+3V. With f=x³+ax+b and half-kernel root sum s,

    R  = ell*x − 2s − 2f′L + 4fS2,
    R′ = ell − 2f″L + 6f′S2 − 8fS3,
    phi(x,y) = (R, y*R′).

The complete supplied ordinate is used. No square root chooses a sign. The
unchanged constructor checks descended D/N/M, normalization and target identity.
Canonical representation and source membership precede map work; the target
guard checks the complete result. The generic D/N/M evaluator is a separate
reference on every point and is never a fallback after a candidate error.

| Finite nonpole extension input | Candidate core M / A / I | Both guards M / A | Candidate guarded total M / A / I | Frozen reference, guards included M / A / I |
|---|---:|---:|---:|---:|
| P-192, degree(D)=155 | 646 / 632 / 1 | 8 / 4 | 654 / 636 / 1 | 947 / 938 / 1 |
| F49 toy, degree(D)=1 | 30 / 16 / 1 | 8 / 4 | 38 / 20 / 1 | 23 / 14 / 1 |

The guarded totals are sums of the saved native ledgers. For n=degree(D), the
source formula is 4n+26 multiplications, 4n+12 additions/subtractions, one inverse,
4n jet updates and one polynomial evaluation. The native rows confirm those
formulas. The final full-y multiplication is inside the core. Twelve constant
products use the same `Field::mul` API and are a **subset** of its multiplication
count, not twelve additional operations. P-192 has 620 jet updates and the toy
has four, versus the reference's 934 and ten Horner updates over three polynomials.

| Conversion boundary | P-192 finite nonpole extension input | Toy finite nonpole extension input | Evidence type |
|---|---:|---:|---|
| Candidate extension core | 171 | 17 | Instrumented `Field::scalar` calls |
| Candidate source guard | 2 | 2 | Instrumented calls |
| Candidate target guard | 2 | 2 | Instrumented calls |
| Candidate sum | 175 | 21 | Sum of native ledgers |
| Frozen generic reference including guards | 938 | 14 | Source-derived invocation count, not instrumented |

The n+16 core conversions comprise n+1 monic/coefficient embeddings, four
embeddings of a,b,ell,s shared **within each evaluation**, and eleven literal
embeddings. Nothing is amortized across queries. Reference conversions are
explicitly labelled `base_to_extension_calls_source_derived`: Horner updates
plus two for each finite source/target guard. The frozen bridge is unchanged.
Each finite guard also records one canonical-point check and one curve check.

The rational-x arm retains its preceding arithmetic: P-192 645 base M/632 A/1 I,
toy finite nonpoles 29M/16A/1I, and toy poles 4M/4A/0I. The older D/N/M base
cores were respectively 938/934/1, 14/10/1 and 2/2/0. Thus both the finite-toy
and toy-pole regressions remain. Base ordinate scaling stays separate: actual
R_6S costs one scale and two stored-coefficient products, including its zero
coefficient. Rational ordinates use their actual stored length; toy y=0 still
records one scale with zero coefficient products. Base output boxing now
explicitly records two conversions at a finite nonpole, one at a pole and zero
at infinity. Both guards remain separate. Infinity has zero arithmetic and
retains the canonical/curve checks. None of these unlike call units is converted
into GAE, machine cycles or an end-to-end solver price.

## Two nonvacuous derivative controls

The retained base control negates R′ before scaling the actual positive R_6S
ordinate. The new extension control negates R′ before multiplying the stored
positive j=1 translated ordinate. Each preserves x and the denominator and
produces the nontrivial negative of the correct target point. All four checks
pass for each: `still_on_target`, `exact_signed_reference_rejected`,
`nontrivial_signed_negative` and `denominator_preserved`.

The extra base candidate costs **645 base M/633 A/1 I**, plus its unchanged
scale, boxing and guards. The extra extension candidate costs **646 extension
M/633 A/1 I**, including twelve constant products and 171 core conversions,
plus its unchanged guards. Each adds one subtraction to its main counterpart,
one full generic reference, one opaque target-membership call, one target
negation and one rejected exact comparison. The comparator binds each control
to its main input and reference and permits only the signed output and this
single extra subtraction to differ. Codomain membership alone would accept
these wrong signed outputs.

The extension malformed-input controls reuse the saved j=1 point. One changes
its ordinate to fail membership; the other adds p to the second x coefficient,
remaining nonrational while failing canonical validation. Their point parse,
field helper calls, membership work and rejected dispatch invocations remain
named in the opaque-call ledger; rejection does not make that work free.

## Setup, qualification work and carrier limits

Each P-192/carrier mode separately reconstructs the supplied Fp5 kernel/map and
checks coefficient descent, normalization and the curve identity. Kernel
discovery is unperformed and unpriced. Jet constants are degree(D)=155, ell=311
and root sum

    5831157360698322853983726045735935711743154466717402154439.

The toy uses degree(D)=1, ell=3 and root sum 0. Each jet constructor records one
base negate/reduce and one integer degree-formula invocation. Those fixed
source-derived invocation counts are not measured primitive-operation counts.

| Original setup observation | Process CPU ns | Wall ns |
|---|---:|---:|
| Toy complete setup | 398,634 | 397,835 |
| Toy jet constants, nested in complete toy setup | 1,501 | 1,585 |
| P-192 supplied-map setup | 364,107,120 | 375,444,838 |
| P-192 jet constants, separate | 1,869 | 1,695 |
| Carrier supplied-map setup | 358,298,538 | 358,294,201 |
| Carrier jet constants, separate | 1,090 | 1,056 |

These are single descriptive observations. The toy intervals overlap and must
not be added. All setup phases are retained, and fresh modes repeat them.
Reduction/inversion, allocation, `Field::base`, conversion internals, rejected
work before exceptions and the named raw group/control helpers remain opaque.

The source and target carrier each retain four scalar-construction calls with
1,148 group additions, and five subgroup scalar calls with 1,670 additions and
five memberships. Each companion action costs three additions and one negation.
Signed-distinctness controls use ten negations; sign/matrix controls use three
additions, one negation and two memberships. The actual R_6S subgroup control
uses one scalar call, 334 additions and one membership, and returns a nonzero
point. P-192 panel construction retains six source and six target scalar calls,
six additions on each curve, seven source and six target negations, all separate
references and map/field controls. These are qualification costs, not extraction.

The five transported carrier coordinates land in E′⁴. Their scalar-image and
companion-action equalities do not provide a cheap same-curve return. Frobenius
order five on the degree-311 kernel does not give a five-step ideal-class cycle.
No sqrt(10) walk or full-order recovery follows from this coordinate experiment.

## Custody and completed qualification

Source [PR6109](https://github.com/isogeny-labs/crypto/pull/6109), commit
`d4c17ac0a92fd51c3f5eaf9209b575440521b2e7`, was published and its study blobs
checked remotely at 18:56:26Z before scientific modes. Original execution ran
from 2026-11-30T18:56:38Z to 18:56:39Z, with all three mode exits 0. Fresh
qualification ran from 18:57:02Z to **18:57:32Z**, with launcher exit 0 and empty
launcher stderr. Its exact 27-command roster comprises one build, three modes,
three comparisons, ten mutation creations and ten required rejections. Positive
commands all exited 0; required rejections all exited 1. All three comparison
reports contain `strict_full_scope_semantic_match: true`.

| Corrupted artifact | Recorded rejection |
|---|---|
| Changed output y | signed generic reference mismatch |
| Changed base multiplication count | dispatch counter formula |
| False mandatory check | false/nonboolean check |
| Removed toy row | exact array scope required |
| Omitted check, compared with itself | exact key roster required |
| Omitted hash, compared with itself | exact key roster required |
| Duplicated toy row, compared with itself | duplicate toy input |
| Missing signed reference, compared with itself | exact key roster required |
| Changed extension multiplication count | dispatch counter formula |
| Missing extension ledger, compared with itself | exact key roster required |

Only `setup_duration`, `jet_setup_duration`, `evaluation_duration`,
`qualification_duration`, `total_duration` and `max_rss_kib` are excluded from
semantic equality. Exact source/input hash maps, mathematical data, scopes,
checks, both signs and ledgers remain mandatory. Source lineage binds both prior
dispatchers, Rust jets, existing FLINT jet/runner sources, bridge and replay.
Fresh compilation shares arithmetic; toy direct Vélu is a different formula
over shared field primitives, not independent arithmetic replication.

Native wait4 receipts preserve argv, wall/user/system CPU, peak RSS and exit
under CPU 0, a 120-second deadline and 2-GiB virtual-memory limit per command.
The clocks describe these workflows, including references and qualification.
There was no dedicated occupancy monitor, A/A timing comparison, L2 or S3
performance admission. The retained literature/repository fallback is documented
in the protocol; KB wrapper and Conductor were unavailable. No novelty claim is made.

Evidence: [toy](publication/toy.json), [P-192](publication/p192.json),
[carrier](publication/carrier.json), [original archive](publication/local-20261130-a.tar.gz),
[fresh archive](publication/qualification.tar.gz), [hashes](publication/RESULT_INPUTS.sha256),
[source custody](publication/source-custody.json), [protocol](PROTOCOL.md),
[run record](RUN.md), and [preceding guarded results](../p192_degree311_guarded_jet_20261130/RESULTS.md).

## Separate Round72 obligation

The retained Round72 solver already extracts and verifies k from a valid signed
witness j when `(j+beta)k=j-alpha` has nonzero coefficient. The open obstacle is
finding the unknown full-order index, or a concrete priced coordinate-derived
selector; it is not an unimplemented final division. Native tail-row evaluation
is ordinary row multipoint evaluation, not a full-order Kedlaya–Umans backend.
The endpoint study's six planted recoveries within coverage 257 preserve this gap.

A bounded discriminating follow-up can keep the three retained public P-192
targets unchanged, U=G, and compare all four arms at coverage/width 1024/32 and
4096/64, with a separately charged sequential reference, original-point scalar
verification, complete setup/evaluation/localization costs, invalid-label and
zero-denominator controls, and corrupted/incomplete-record rejection. A no-hit
would concern only those prefixes; a hit must verify against the original G,Q.
This proposed follow-up has not run and does not substitute for full-order
extraction. Sources: [tail solver](../p192_round72_tail_multipoint_20261130/extractor.cpp),
[row evaluator](../p192_round72_tail_multipoint_20261130/row_evaluator.inc), and
[endpoint results](../p192_degree311_round72_endpoint_20261130/RESULTS.md).

## Publication limitations

The source PR merged, but its CI is not all green. Retained job logs show the
artifact-size gate rejecting the frozen executable archive, automatic artifact
migration failing with `InvalidAccessKeyId`, the inherited lesson
`O-173207fc29e5` content/id mismatch, and the inherited
`20261029-ic-aimed-gather` registry raw-data hash mismatch in the validation gate.
The existing local/Git custody authorization applies; no S3 receipt is claimed.

The closed record contains 61 neutral native counter fields and full raw carrier
ledgers. An optional carrier-metric copy stopped on an uppercase metric key;
the closed record was preserved rather than rewritten. This metadata omission
does not remove carrier costs from the raw output or this report.
