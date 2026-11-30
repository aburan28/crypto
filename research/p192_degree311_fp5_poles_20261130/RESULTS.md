# Fp5 kernel poles and signed cosets qualified

All **310 nonzero points of the supplied degree-311 kernel** passed the
nonrational-x jet branch: D=0, infinity output and no inversion. Infinity and
the 12 selected finite signed inputs also matched both the frozen generic
D/N/M evaluator and the separately counted direct Vélu formula. The original,
fresh O2 and complete checker suites all passed their exact 323-input scope.
All four live rejection controls, the nontrivial wrong-derivative control and
the nine corrupted-artifact checks passed their required outcomes.

The pole path has a retained call-count regression. Its extension core records
**620M/620A/0I**, and its finite input guard adds 4M/2A, giving **624M/622A/0I**
at the guarded boundary. The generic denominator-only reference records
**160M/158A/0I** with its guards included. The finite coset jet path records
**654M/636A/1I** including both guards, versus **947M/938A/1I** for the generic
reference. These are Field API calls, not equal-cost machine operations or
measured speed ratios. No branch-policy optimization was made in this study.

This closes the previously unexecuted nonrational-x kernel-pole fixture gap
for this supplied map. The nonkernel scope is only ±G and the ten selected
signed cosets; all their images are rational points. It does not establish
arbitrary Fp5 input/output coverage or scalar extraction.

## Exact executed coordinate scope

The field is Fp[T]/(T^5−T−8), with the retained P-192 curve and generator.
The unchanged `P192Setup` reconstructs the supplied kernel and descended
normalized map from the two pinned historical records. A new adapter attaches
that map to its Fp5 source and calls the unchanged signed-jet evaluator.

| Ordered main inputs | Count | Candidate arm | Observed output |
|---|---:|---|---|
| K_j, j=1,…,310 | 310 | `extension_jet` | Infinity, D=0, no inverse |
| Infinity | 1 | `base_x` | Infinity, not classified as a finite pole |
| G and −G | 2 | `base_x` | ±phi(G), finite |
| ±(G+K_j), j∈{1,2,17,155,310} | 10 | `extension_jet` | ±phi(G), finite with nonzero D |

All 323 complete input encodings are unique and checked in this exact order.
Main arm totals are 320 extension-jet and three base-x calls. Every main input
has one separate generic evaluation and one separate direct evaluation, and
both complete signed outputs are retained. The 310 kernel inputs cover both
signs of 155 nonzero kernel abscissas. The signed checks also verify source
kernel pairs, target kernel pairs, the generator pair and each selected coset.

Finite JSON coordinates have exactly five canonical coefficient strings per
coordinate; infinity is null. Denominators retain their trimmed coefficient
arrays. Internal polynomial vectors are trimmed, so five output slots do not
imply five nonzero coefficients or five scale products. In particular the
finite coset inputs have nonrational x, but **all 12 finite outputs have only
their base-field coefficients nonzero**. Dense nonrational finite outputs and
nonkernel points outside these selected cosets remain outside the executed
scope. The high-coefficient malformed-input control separately tests canonical
rejection at coefficient index 4.

## Per-input evaluator boundaries

M, A and I denote the recorded multiplication, addition/subtraction and inverse
API calls. Base-core calls, extension calls, group calls and direct-reference
membership calls remain separate units. Operand sizes, reduction/inverse
internals and allocation can change their physical costs.

| Input class | Candidate core | Candidate guard arithmetic | Generic reference, guards included | Candidate core / generic Horner or jet updates |
|---|---|---|---|---:|
| Each K_j pole | 620 extension M, 620 A, 0 I | Source 4M/2A; infinity target 0M/0A | 160M/158A/0I | 620 / 156 |
| Each selected finite coset | 646 extension M, 632 A, 1 I | Source 4M/2A and target 4M/2A | 947M/938A/1I | 620 / 934 |
| Each ±G | 645 base M, 632 A, 1 I | Source 4 extension M/2A and target 4M/2A | 947M/938A/1I | 620 / 934 |
| Infinity | No core arithmetic | No guard arithmetic | No arithmetic | 0 / 0 |

Each candidate and generic evaluation retains two canonical checks and two
curve checks, including an infinity output guard at a pole. A pole evaluates
one polynomial in both methods. A finite nonpole evaluates one jet polynomial
in the candidate and three polynomials in the generic reference. Infinity
evaluates none. The jet pole path still forms the higher jets before learning
that D vanishes; the denominator-only reference avoids that work.

The finite extension core includes the complete y·R′ multiplication. Its
12 constant products use `Field::mul` and are a **subset** of the 646
multiplications, not an additional charge. Pole cores have zero constant
products. The base-x ±G path instead records one separate full-y scale and
one stored-coefficient product per input, plus two output-boxing conversions.
The padding in the five-slot JSON representation is not charged as five
coefficient products. Infinity has no scale or boxing.

| Conversion boundary | Pole K_j | Finite coset | ±G | Infinity |
|---|---:|---:|---:|---:|
| Candidate extension core, instrumented | 156 | 171 | 0 | 0 |
| Candidate source guard, instrumented | 2 | 2 | 2 | 0 |
| Candidate target guard, instrumented | 0 | 2 | 2 | 0 |
| Candidate base output boxing, instrumented | 0 | 0 | 2 | 0 |
| Generic reference, source-derived | 158 | 938 | 938 | 0 |

The candidate pole total is 158 actual conversion calls; the coset total is
175. Generic conversion counts are explicitly **source-derived** from frozen
Horner updates plus two coefficient embeddings for each finite guard, not
instrumented counters from an edited reference. The four finite-core embeddings
of a,b,ell and the root sum are shared within each evaluation, never across
queries. All coefficient/literal embeddings remain in the native ledger.

The [count figure](fp5-counts.svg) shows the named arithmetic boundaries. The
[PDF report](RESULTS.pdf) and raw ledgers retain the same pole regression;
neither converts unlike units into a timing claim.

## Direct Vélu and complete main aggregates

The direct reference follows the retained full-kernel formula and ordered
early-exit lookup, with canonical representation checks before arithmetic.
Its source membership check occurs on every input. At K_j it performs exactly
**j kernel equality checks**, then returns infinity without group addition,
coordinate accumulation or a target membership call. Infinity performs no
kernel lookup and also returns after its source check. These guard boundaries
differ from the candidate's explicit infinity output guard.

Each of the 12 finite nonpole direct calls performs 310 unsuccessful kernel
equality checks, 310 group additions, **620 outside-group Field additions and
620 Field subtractions**, and one source plus one target membership check.
There are two canonical checks for a finite nonpole and one for a pole or
infinity. Arithmetic inside its group additions and membership checks remains
opaque; it is not included in the outside-group accumulation counters.

The following values are copied from the native `row_totals` for one complete
323-row suite. They exclude the extra wrong-derivative candidate and all
construction, signed-check and rejected-control work.

| Native main aggregate | Recorded value |
|---|---:|
| Candidate / generic / direct calls | 323 / 323 / 323 |
| Extension core M / A / I | 198,660 / 198,520 / 10 |
| Extension core jet updates / polynomial evaluations | 198,400 / 320 |
| Extension core conversions / constant-product subset | 50,070 / 120 |
| Extension-arm source guards M / A / conversions | 1,280 / 640 / 640 |
| Extension-arm target guards M / A / conversions | 40 / 20 / 20 |
| Base core M / A / I | 1,290 / 1,264 / 2 |
| Base core jet updates / polynomial evaluations | 1,240 / 2 |
| Base-arm source guards M / A / conversions | 8 / 4 / 4 |
| Base-arm target guards M / A / conversions | 8 / 4 / 4 |
| Base scale calls / coefficient products / output boxing | 2 / 2 / 4 |
| Generic reference M / A / I, guards included | 60,964 / 60,236 / 12 |
| Generic Horner updates / polynomial evaluations | 59,568 / 346 |
| Generic conversions, source-derived | 60,236 |
| Direct group additions / Field additions / Field subtractions | 3,720 / 7,440 / 7,440 |
| Direct kernel equality checks | 51,925 |
| Direct source / target memberships | 323 / 12 |
| Direct canonical checks | 335 |

Each extension-arm guard has 320 canonical and 320 curve checks; each base-arm
guard has three of each. The generic reference totals 646 canonical and 646
curve checks, 310 denominator-zero inputs and one infinity input. Every main
row additionally records one candidate/generic point equality, one
candidate/direct point equality, one denominator equality and one pole-flag
equality: 323 of each per suite. Direct early exits are retained individually,
including K_1's one lookup and K_310's 310 lookups, rather than replaced by a
single assumed constant.

## Setup, construction, signed checks and controls

Cold setup retains full Fp5 kernel/map reconstruction, coefficient descent,
normalization and target-identity checks. It also retains the inherited Fp2
bridge construction and its negative-normalization controls even though this
experiment evaluates over Fp5. A separate validated Fp5 `RationalMap` attachment
is then created. Kernel discovery is unperformed and unpriced.

| Original setup observation | Process CPU ns | Wall ns |
|---|---:|---:|
| Historical import | 3,911,553 | 3,912,329 |
| Field and source checks | 10,155,913 | 10,156,579 |
| Kernel and map reconstruction | 143,434,555 | 143,688,349 |
| Coefficient certificates and inherited Fp2 bridge | 174,742,566 | 175,106,809 |
| Complete inherited setup, including the preceding phases | 332,259,255 | 332,873,356 |
| Separate Fp5 map attachment | 72,432,188 | 72,431,255 |
| Jet constants | 1,460 | 1,478 |

These are single descriptive observations; the complete setup interval includes
its listed phases and must not be added to them. Jet setup retains degree(D)=155,
ell=311 and root sum

    5831157360698322853983726045735935711743154466717402154439.

Its one base negate/reduce and one integer degree-formula invocation are fixed
source-derived counts. The opaque setup roster separately names one P192Setup,
one Fp5 map constructor, one jet constructor and two generator embeddings.
Uninstrumented constructor/field/group internals are included in the setup and
whole-command observations, not priced as zero.

Construction records **649 group additions, six negations, one scalar call and
one membership call**, plus 310 equalities with the saved kernel sequence. The
scalar-call entry and its internal double-and-add additions overlap as counter
boundaries; they are not disjoint primitive operations. Construction uses
counted recurrence to recreate every K_j, closes at 311, and constructs only
the five selected cosets and their negatives.

Separate signed qualification records **316 negations**. Its comparison counts
are 155 kernel-input sign equalities, 155 kernel-output sign equalities, one
generator-output sign equality, ten coset-image equalities and five
coset-output sign equalities. Re-importing saved point encodings, allocation
and comparison internals are uninstrumented and remain within its duration and
resource boundary. They are not a free cache or a scalar selector.

The four throwing controls reject with their required messages:

| Live control | Observed rejection |
|---|---|
| Noncanonical coefficient at index 4 | `noncanonical dispatch point` |
| Infinity flag carrying coordinates | `noncanonical dispatch point` |
| Off-curve altered ordinate | `extension input off source` |
| Wrong-derivative evaluation at K_1 | `derivative control requires nonpole input` |

The fifth live control negates R′ on the stored positive G+K_1 input. The output
remains on the target and is the nontrivial negative of the exact signed
reference, with the same denominator. All four control checks pass. Its extra
candidate records **646 extension M/633 A/1 I**, including one additional
subtraction, 171 core conversions and twelve constant multiplications as a
subset. Both guards remain 4M/2A/two conversions each.

That control explicitly reuses the main `G_plus_K_1_positive` generic reference:
**one new candidate, zero new generic calls and zero new direct calls**. It is
outside the 323-row main totals. Control verification separately records two
memberships, one negation, one negative-output equality, one rejected signed
equality and one denominator equality. Named source-derived construction calls
include one field addition and one embedding for the off-curve point, one
integer addition for the high coefficient and one malformed-infinity construction.

The four throwing candidate invocations have no returned arithmetic ledgers.
In particular the derivative-at-pole rejection occurs after jet work. Its
pre-exception work is explicitly opaque, not zero; control durations and native
command receipts are retained. No successful main row is substituted for that
rejected work.

## Fresh replay, complete checker and custody

Source [PR6144](https://github.com/isogeny-labs/crypto/pull/6144), head
`bcf8687ce0ddfbaefc53fff334a9a3393ed23462`, was remotely checked across all 32
study blobs before scientific calls. The 29-entry freeze binds the source,
unchanged predecessor identities, exact historical inputs, generated adapter,
executables and runtime custody. The clean-source record is
[`20261130T2007Z`](../../benchmarks/records/20261130T2007Z-p192-degree311-fp5-poles.json).

The original command and wrapper exited 0, with UTC start/end
**2026-11-30T20:08:01Z–20:08:03Z**. Fresh qualification ran from
**20:08:39Z to 20:09:15Z**, with wrapper exit 0. Its exact 21-command roster
contains a build, fresh suite, successful comparison, nine mutant creations
and nine required rejection comparisons: **12 exits 0 and nine exits 1**.
The comparison reports all three checks true: original and fresh each match
the complete recomputation, and strict full-scope semantics match.

The comparator performs **one additional complete 323-row suite**, retained
under `checker_recomputation`, and compares both original and fresh against it.
Its full setup, main candidate/generic/direct evaluations, construction,
signed checks and controls are additive. Thus original, fresh and successful
checker each have the main 323 calls per algorithm, one extra wrong-derivative
candidate and four throwing candidate invocations. Nothing is amortized between
these three suites. The checker totals reproduce the native main table above.

| Corrupted artifact | Recorded preflight rejection |
|---|---|
| Pole output changed to finite | `fixed pole/output mismatch` |
| Pole flags changed in both ledgers | `fixed pole flag mismatch` |
| Pole multiplication count changed | `candidate counter formula mismatch` |
| Missing candidate ledger | `candidate ledger: exact key roster required` |
| Omitted mandatory check | `mandatory checks: exact key roster required` |
| Omitted input hash | `exact input hash map required` |
| Omitted row | `main row roster: exact array scope required` |
| Duplicate row | `exact ordered row identity required` |
| Changed finite signed output | `signed generic output mismatch` |

All nine mutants were created successfully. The common-omission, duplicate,
pole-output and pole-flag controls compare malformed copies with themselves;
equality alone cannot qualify them. All nine rejected during preflight and
therefore did not run another complete checker suite. Their actual partial
work and command resource receipts remain retained.

Only `setup_duration`, `attachment_duration`, `jet_setup_duration`,
`construction_duration`, `evaluation_duration`, `qualification_duration`,
`controls_duration`, `total_duration` and `max_rss_kib` values are excluded
from semantic equality. Their structures remain required. All mathematical
fields, exact ordered inputs, source/input hashes, checks and nested ledgers
must match freshly generated source-bound coordinates and counters. The generic,
direct and jet formulas share field/group primitives; fresh compilation and a
different map formula do not constitute independent arithmetic replication.

Commands use CPU 0, a 180-second deadline and a 2-GiB virtual-memory limit.
Native wait4 records argv, wall time, user/system CPU, peak RSS and exit status.
The original whole-command receipt is 2,190,321,487 wall ns, 2,135,226 user CPU
microseconds, 37,238 system CPU microseconds and 12,316 KiB peak RSS. It includes
all three reference paths, setup and controls, not merely candidate queries.
These single workflow observations are descriptive. No matched timing, A/A,
L2, S3 or full-solver performance admission is made.

Evidence: [original metadata projection](publication/original-summary.json),
[fresh metadata projection](publication/fresh-summary.json),
[complete original archive](publication/original.tar.xz),
[complete qualification archive](publication/qualification.tar.xz),
[artifact hashes](publication/RESULT_INPUTS.sha256), [protocol](PROTOCOL.md),
[native source](poles.cpp), [count figure](fp5-counts.svg) and [report PDF](RESULTS.pdf).
The summary JSON files copy native totals and selected evidence for presentation;
they are **not standalone qualification artifacts**. Complete rows, checker
recomputation, failures, counters and resource receipts remain in the archives.

## Separate extraction obligation

The retained [Round49 analysis](https://github.com/isogeny-labs/crypto/blob/a5ccc09c051571ba18d6908af6cbc3f27a35f979/research/cm-isogeny-attack-20261107/round49-p192/report.md#L3) extracts k by derivatives from a genuinely descending division-free N/D circuit over Fr when its actual degree satisfies 2d<r and W_A≠0, but its [fixture builder](https://github.com/isogeny-labs/crypto/blob/a5ccc09c051571ba18d6908af6cbc3f27a35f979/research/cm-isogeny-attack-20261107/round49-p192/circuit.py#L17) supplies the known scalar; the coordinate-only constructor remains absent.
The retained [Round52 base-field graph encoding](https://github.com/isogeny-labs/crypto/blob/a5ccc09c051571ba18d6908af6cbc3f27a35f979/research/cm-isogeny-attack-20261107/round52-p192/report.md#L3) does not supply that Fr circuit.
[Round60](https://github.com/isogeny-labs/crypto/blob/a5ccc09c051571ba18d6908af6cbc3f27a35f979/research/cm-isogeny-attack-20261107/round60-p192/cross-norm-proof.md#L7) shows that its compact base norms and ordinary derivatives retain a Q↔−Q ambiguity while the graph-marked target selector differs; that is an interface-specific obstruction, not a general lower bound.
The missing construction is still a coordinate-descending Fr circuit or a graph-dependent transverse/unknown-index selector. This pole qualification does not provide either, and the original scalar-extraction goal remains open.
