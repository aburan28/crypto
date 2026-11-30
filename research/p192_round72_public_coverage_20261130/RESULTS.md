# Public-coordinate coverage through index 4095

All 24 main cases returned **`no_hit` with a null scalar and no witnesses**.
The complete sequential coordinate references agreed for `public_Q`, `mu_G`
and `relation_lambda_G`, at coverage/width 1024/32 and 4096/64, across all four
retained arms. Every one of the 24 zero-denominator controls located exact
witness 17 and returned a null scalar; all 24 invalid-label calls rejected.
Fresh O2 execution reproduced the complete semantic records, and all eight
artifact corruptions were rejected.

This advances the retained native coordinate test from the earlier prefix to
indices 0 through 4095 on those three points and measures its work at two larger
layouts. It supplies no recovered scalar. The two prefixes overlap, and the
four arms are repeated computations on the same three points. `mu_G` and
`relation_lambda_G` retain their historical scalar-based names; this report does
not describe all three generating scalars as unknown. The solver used saved
coordinates only and never constructed a target from a selected witness.

## Fixed inputs and completed scopes

The points are the unchanged Round57 entries at indices 4, 5 and 6. The source
curve/generator come from Round52 and the nonrational shift R_6S from Round54.
All three complete historical files are hash-pinned in the
[protocol](PROTOCOL.md), frozen manifest and every case record. Main inputs use
U=G, alpha=1 and beta=0. The complete 13-field public input is retained in each
case; no fixture answer or generating scalar is passed to the solver.

| Scope | Observed original result | Fresh result |
|---|---|---|
| 3 targets × 2 layouts × 4 arms | 24 main `no_hit` results, empty witness/zero-chunk arrays, null scalars | All 24 records reproduced |
| `U=[17](G−Q)`, alpha=17, beta=−17 | 24 exact-index-17 zero-denominator results, numerator=denominator=0, null scalars | All 24 records reproduced |
| Incorrect main alpha=2, beta=0 with U=G | 24 rejections at `invalid public U labels` | All 24 rejections reproduced |
| Complete native audit | Exact 24 unique cases, 36 cross-arm signed-result comparisons and 24 same-tail transcript comparisons | Fresh audit passed |
| Strict per-case comparison | All mathematical fields, ledgers and mandatory records included | 24 comparisons passed |
| Corrupted artifacts | Six case controls and two audit-roster controls | All eight rejected with exit 1 |

Arm 0 uses direct surface evaluation and an explicit tail; arm 1 pairs and clips
the tail; arm 2 adds FLINT row multipoint evaluation to arm 0; arm 3 combines
both changes. The row backend is ordinary row multipoint evaluation, not a
Kedlaya–Umans implementation. Arm pairs 0/2 and 1/3 have identical surface
transcripts and zero-chunk sets for the same target/layout/input family.
Different tail layouts are not required to have identical transcripts.

Every main surface evaluation was nonzero in this panel. Main leaf scanning,
scalar inversion and positive final scalar verification were therefore not
exercised. The zero controls exercise localization and signed-coordinate
qualification but deliberately yield the uninformative equation 0=0. No useful
scalar-recovery count is inferred from these controls: the native audit records
**zero original scalar verifications**.

## Exact solver costs at each layout

For each coverage/arm, all three target records have identical complete main
cost ledgers, complete zero-control cost ledgers and layouts. The following rows
therefore apply separately to each of the three targets. Coordinates, surface
digests and descriptive timings remain target-specific and are retained in the
archives. No cost variation is averaged away.

M and A below mean the native `extension_mul_outside_group` and
`extension_add_outside_group` calls. They exclude arithmetic inside group
operations and inside FLINT. They are not a complete field-operation price or
equal-cost machine operations.

| Coverage / width | Arm | Surface formation M / A | Surface evaluation M / A | Baby-chunk evaluations / transcript records |
|---|---:|---:|---:|---:|
| 1024 / 32 | 0 | 15,939 / 16,973 | 45,504 / 21,024 | 96 / 96 |
| 1024 / 32 | 1 | 17,066 / 18,177 | 49,344 / 22,816 | 96 / 96 |
| 1024 / 32 | 2 | 15,939 / 16,973 | 2,112 / 2,016 | 96 / 96 |
| 1024 / 32 | 3 | 17,066 / 18,177 | 2,240 / 2,144 | 96 / 96 |
| 4096 / 64 | 0 | 79,502 / 82,653 | 263,168 / 124,160 | 256 / 256 |
| 4096 / 64 | 1 | 88,341 / 91,685 | 279,040 / 131,840 | 256 / 256 |
| 4096 / 64 | 2 | 79,502 / 82,653 | 8,448 / 8,192 | 256 / 256 |
| 4096 / 64 | 3 | 88,341 / 91,685 | 8,704 / 8,448 | 256 / 256 |

Every main solve additionally records **670 group additions and four curve
memberships in guards**, and **two group additions in public-label validation**.
The remaining main group and signed-check stages are:

| Coverage | Arms | Layout group additions | Centre signed-pair checks | Explicit-tail group additions | Explicit-tail signed-pair checks |
|---|---|---:|---:|---:|---:|
| 1024 | 0, 2 | 125 | 15 | 132 | 49 |
| 1024 | 1, 3 | 129 | 16 | No tail stage | No tail stage |
| 4096 | 0, 2 | 253 | 31 | 236 | 97 |
| 4096 | 1, 3 | 257 | 32 | No tail stage | No tail stage |

Pairing removes the explicit tail stage but increases surface formation and
evaluation work and the stored point count. The row backend reduces the Field
calls outside FLINT while introducing the following separate interface work.
Its internal tree construction, polynomial arithmetic and reductions are opaque
at this ledger boundary and must not be treated as free.

| Coverage | Row arm | Root conversions / slots | Dense coefficient slots / coefficient conversions | Row calls | Point outputs / output conversions |
|---|---:|---:|---:|---:|---:|
| 1024 | 2 | 32 / 32 | 1,308 / 1,308 | 120 | 3,840 / 3,840 |
| 1024 | 3 | 32 / 32 | 1,420 / 1,420 | 128 | 4,096 / 4,096 |
| 4096 | 2 | 64 / 64 | 3,872 / 3,872 | 248 | 15,872 / 15,872 |
| 4096 | 3 | 64 / 64 | 4,112 / 4,112 | 256 | 16,384 / 16,384 |

Each row-backend solve also records one context initialization, one tree build,
one tree free and one context clear. There are no recorded zero-coefficient-row
events in these cases. Direct arms have no FLINT stages.

| Coverage | Arms | Full / paired blocks | Product chunk width | Stored point slots | Maximum individual degree | Maximum product coefficient slots / dense bound |
|---|---|---:|---:|---:|---:|---:|
| 1024 | 0, 2 | 15 / 15 | 6 | 101 | 12 | 290 / 338 |
| 1024 | 1, 3 | 15 / 16 | 6 | 103 | 12 | 290 / 338 |
| 4096 | 0, 2 | 31 / 31 | 8 | 197 | 16 | 514 / 578 |
| 4096 | 1, 3 | 31 / 32 | 8 | 199 | 16 | 514 / 578 |

These slots are logical storage measures, not bytes or peak process memory.
The exact per-stage records are retained, rather than combined into a group-add
equivalent or a purported full-query speed ratio.

## Zero-denominator, setup and reference work

Each zero-control solve repeats its matching main solve's guards, layout,
surface formation/evaluation, transcript, FLINT stages and any explicit tail.
Its label stage records **339 group additions**, in place of the main label
stage's two. It also incurs the following localization work:

| Coverage | Every arm: leaf-factor evaluations | Leaf scan M / A | Witness-check group additions / signed-pair checks | Located zero chunk |
|---|---:|---:|---:|---|
| 1024 | 6 | 156 / 66 | 4 / 2 | baby 15, blocks [0,6) |
| 4096 | 8 | 208 / 88 | 4 / 2 | baby 47, blocks [0,8) |

Both reach the same signed witness j=17. No scalar inverse or final scalar
verification is performed for the zero denominator. These controls are extra
solves, not substitutions for the main workload.

Every case separately retains the following work outside the two solver calls.
Group scalar-call counts are entry counts; their internal double-and-add
additions are also included in the group-add column, so those columns must not
be interpreted as disjoint primitive-operation totals.

| Per-case stage | Group additions | Scalar calls | Negations | Membership / canonical checks | Point equality checks |
|---|---:|---:|---:|---:|---:|
| Cold setup and source/subgroup checks | 670 | 3 | 0 | 3 / 3 | 1 |
| Construct and check `U=[17](G−Q)` | 7 | 1 | 1 | 1 / 1 | 0 |
| Main no-hit qualification | 1 | 0 | 1 | 0 / 0 | 0 |
| Zero-control signed qualification | 22 | 3 | 1 | 2 / 2 | 2 |
| Each complete reference, coverage 1024 | 2,047 | 0 | 0 | 0 / 0 | 1,024 |
| Each complete reference, coverage 4096 | 8,191 | 0 | 0 | 0 / 0 | 4,096 |

Each case has **two** complete references, one for the main input and one for
the zero control. They walk shifted coordinate sequences using recurrence and
are not called by the solver or amortized across arms. Zero qualification also
records two witness modular reductions. All equation-multiply/reduce and
original-scalar-verification counts are zero on the actual successful cases.

Cold setup's named opaque invocation roster is three historical JSON imports,
three point parses, two probable-prime calls, one irreducibility call and one
nonsingularity call. These are fixed **source-derived invocation counts**;
`GroupCalls` increments its actual method invocations. Field/curve setup, imports
and all named work have separate retained duration observations. Public-input
encoding, hashing, serialization, allocation, reductions and uninstrumented
helper operations remain opaque; whole-command resource receipts include them.

The invalid-label control calls the frozen solver once more with U=G but alpha=2,
beta=0. It rejects only after guards, subgroup, shift and label work. Its local
Meter is inaccessible after the exception, so there is no fabricated zero or
complete arithmetic ledger for that call. The record explicitly declares one
opaque solver invocation and preserves its duration, rejection message and
whole-command resource context. This work is additional to both retained solves.

## Audit and comparison costs are additional

The original native audit re-imports all 24 cases, reconstructs control U,
recomputes both complete references and signed qualifications, and checks the
invalid-label coordinate condition. It does **not** rerun the polynomial solver.
The native audit directly reports these retained-case and checker totals:

| Stage | Retained case group additions | Additional original-audit group additions |
|---|---:|---:|
| Setup | 16,080 | 16,080 |
| Control construction | 168 | 168 |
| Main reference | 122,856 | 122,856 |
| Zero-control reference | 122,856 | 122,856 |
| Main qualification | 24 | 24 |
| Zero-control qualification | 528 | 528 |
| Invalid-label coordinate proof | Not a separate case proof | 48 |

Each reference family also records 61,440 equality checks in each column's
workload. The audit repeats 48 zero-control witness reductions. Its additional
invalid-label coordinate proofs use 24 scalar calls and 24 equality checks;
they do not replace or rerun the 24 rejected solver calls. Both retained setup
and audit setup contain 72 imports, 72 point parses, 48 probable-prime calls,
24 irreducibility calls and 24 nonsingularity calls in their source-derived
opaque rosters. Complete membership/canonical/scalar/negation ledgers remain
in the native [original audit](publication/original-audit.json).

Fresh modes repeat the original case workload, and the fresh audit repeats its
checker work. Each of the 24 per-case comparisons additionally validates both
the original and fresh record. For example, the coverage-4096 comparison records
16,382 reference additions and 8,192 equality checks for **each** reference
family, plus 1,340 setup additions, 14 control-construction additions, two main
qualification additions, 44 zero-qualification additions and four additions
for invalid-label coordinate checks. Those are native copied counters from
the comparison record, not uncharged validation. Corruption checks also have
resource receipts; rejected partial checker work is not assumed free.

The audit enforces exact record schemas, mandatory checks, pins, case identities,
counter schemas and available invariants. It does not independently regenerate
all inherited polynomial/FLINT counter values. Fresh semantic comparison binds
every retained count. Both runs and the sequential coordinate references share
field/group primitives; this is not independent arithmetic replication.

## Source custody, completed replay and negative controls

Source [PR6129](https://github.com/isogeny-labs/crypto/pull/6129), head
`3167e8e8b7fa3e8d9cdc5ee3ce38ae064fb42e13`, had all 36 study blobs checked remotely
before scientific calls. The [source custody receipt](publication/source-custody.json)
records 2026-11-30T19:39:29.136883Z. Source, exact inputs, generated adapter,
executables and runtime/header closure remain bound by the 199-entry freeze.
The clean-source record is
[`20261130T1939Z`](../../benchmarks/records/20261130T1939Z-p192-round72-public-coverage.json).

Original execution ran from **19:39:29Z to 19:39:46Z** on 2026-11-30: all
25 commands (24 cases plus audit) and the wrapper exited 0. Fresh qualification
ran from **19:40:05Z to 19:41:07Z**: all 66 command receipts are present, comprising
58 exits 0 and eight required exits 1; its wrapper exited 0. The 24 strict
comparison records all contain `strict_full_case_semantic_match: true`.
The fresh audit has the same complete statuses and cross-arm checks. Pre/post
freeze checks and output manifests are retained. These timestamps describe
different workflows, not matched solver timing trials.

| Corrupted artifact | Recorded rejection |
|---|---|
| Main scalar changed to 1 | `original-point scalar verification failed` |
| Zero witness 17 changed to 18 | `witness numerator/denominator mismatch` |
| Main solver count changed | `strict case semantic/cost mismatch` |
| Missing solver ledger, self-comparison | `solver result: exact key roster required` |
| Omitted mandatory check, self-comparison | `mandatory checks: exact key roster required` |
| Omitted input hash, self-comparison | `exact input hash map required` |
| Missing audit case | `exact 24-case roster required` |
| Duplicate audit case | `duplicate case path in audit` |

The six case mutants and two audit mutants were created successfully before
their rejection checks. Incomplete records do not qualify merely because they
are compared with themselves. Audit case filenames are bound to their record
identities; resource and comparison reports are not mistaken for case files.
Integer bounds are checked before narrowing. All file binding calls use the
explicit `coverage72::bind_file` helper.

Only nine named observations are excluded from case semantic equality:
`input_import_duration`, `setup_duration`, `solver_duration`,
`reference_duration`, `qualification_duration`, `control_construction_duration`,
`invalid_label_duration`, `total_duration` and `max_rss_kib`. Every public input,
mathematical result, witness, layout, check, source/input hash and operation count
remains included.

Native wait4 receipts retain argv, exit/raw status, wall nanoseconds, user/system
CPU microseconds and peak RSS for every command, under CPU 0, a 120-second
deadline and 2-GiB virtual-memory limit. For example, the original
`public_Q-c4096-arm2` **whole case** receipt records 700,932,025 wall ns,
687,349 user CPU microseconds, 7,931 system CPU microseconds and 8,560 KiB RSS.
That command includes two solves, references, setup and controls; it is not an
online query price. Original audit's internal observation is 4,415,194,301 process
CPU ns and 4,429,139,050 wall ns. No A/A timing, occupancy, L2, S3 or matched-rho
performance admission was performed, and no wall-time speedup is claimed.

Evidence: [original audit](publication/original-audit.json),
[fresh audit](publication/fresh-audit.json),
[original archive](publication/original.tar.xz),
[fresh qualification archive](publication/qualification.tar.xz),
[public_Q coverage-1024 arm-0 case](publication/cases/public_Q-c1024-arm0.json),
[public_Q coverage-4096 arm-2 case](publication/cases/public_Q-c4096-arm2.json),
[source](coverage.cpp), [protocol](PROTOCOL.md), and [run instructions](RUN.md).
The archives retain every other target/arm case and all resource, failure-control
and comparison receipts.

## Remaining extraction and CM obligations

The bounded negative is precise: for these saved coordinates and U=G, none of
the indices in the executed prefixes produced the required signed collision.
This is not a full-subgroup negative, a rank-impossibility result or a new
general search bound. A useful signed witness j would still give
`(j+beta)k=j-alpha`, followed by verification on the original G,Q. The remaining
extraction problem is locating that unknown full-order index or constructing
a concrete, fully priced coordinate-derived selector. Repeated known-index
zero controls do not supply such a selector.

The retained [F211 CM controls](../p192_round72_tail_multipoint_20261130/RESULTS.md)
preserved solver ledgers under complete transport. The
[signed degree-311 study](../p192_degree311_signed_extension_jet_20261130/RESULTS.md)
qualified coordinate transport and evaluation costs into E′⁴. Neither supplies
a cheap same-curve P192 action or the missing index selector; kernel Frobenius
order five is not a five-step ideal-class cycle. This larger-prefix experiment
does not test the separately developing carrier-coordinate cache mechanism.
The original scalar-extraction objective remains open, with the present costs,
no-hits and controls preserved as its next concrete baseline.

The separate cache lead also has an existing baseline. Round44 already stores
the fifth orbit coordinate: [canonicalization](../cm-isogeny-attack-20261107/round44-p192/orbit.py#L37)
rotates the stored five-point tuple by permutation, with coordinate comparison
and sign selection. Its [generic transition](../cm-isogeny-attack-20261107/round44-p192/build.py#L16)
updates all five coordinates, and the [verifier](../cm-isogeny-attack-20261107/round44-p192/verify.py#L42)
checks those coordinate additions and their separate canonicalization costs.
Orbit canonicalization therefore cannot be priced as nine repeated companion-C
calls for that existing cache implementation. The retained
[Round44 report](../cm-isogeny-attack-20261107/round44-p192/report.md) also keeps
label, hashing, comparison, setup and storage boundaries explicit. This is a
read-only baseline clarification, not a new update formula or mixing result.
