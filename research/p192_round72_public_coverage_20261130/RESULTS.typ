#set page(paper: "a4", margin: 17mm)
#set text(font: "DejaVu Sans", size: 9.5pt)
= Public-coordinate Round72 coverage
Native local results · record 20261130T1939Z-p192-round72-public-coverage

All 24 original cases and 24 fresh O2 replays passed at the frozen scope. Each of
three historical targets was supplied by coordinates alone, with U=G, at
coverage/width 1024/32 and 4096/64, across four arms. All main cases returned
no_hit and null scalar. Complete sequential references found no witness in the
same prefixes. This observation covers indices 0–4095 only.

#image("coverage-counts.svg", width: 100%)

Recorded counters, one original run per case; no statistical interval. The three
targets have equal cost ledgers for each coverage/arm, but distinct coordinates
and transcripts. The graph displays public_Q. MME is ordinary FLINT row
multipoint evaluation; its internal arithmetic and conversions are additional,
so the smaller outer multiplication counter is not a total-work comparison.

== Scope and controls
The targets are public_Q, mu_G and relation_lambda_G from historical Round 57
indices 4, 5, 6. These saved names do not assert that every generating scalar is
unknown. No target was synthesized from a chosen witness. Every case checks
curve, field, subgroup, signed shift and labels before solving.

Each case separately constructs U = 17(G−Q), searches the same complete prefix,
and finds exact witness 17 with zero denominator and null scalar. Each also
invokes the solver once with invalid labels; rejection follows guard/label work
whose pre-exception internal counters are opaque, not free. The 24 main no-hits
exercise no useful scalar inverse or successful final recovery. Zero controls
exercise localization, but cannot yield the target scalar.

Both 24-case audits passed cross-arm signed agreement and same-tail transcript
agreement for arms 0/2 and 1/3. All 24 original/fresh comparisons passed. Eight
corruptions reject: scalar 1, witness 18, changed cost, missing ledger, omitted
check, omitted input hash, missing case and duplicated case. Incomplete copies
also reject when compared with themselves. The scalar mutation fails on the
original public point, not merely on an inconsistent duplicate field.

== Distinct accounting boundaries
Each case has 670 group additions in cold subgroup/setup checking and another 670
in solver guards, with labels/layout, surface formation/evaluation, direct tail,
reference and signed qualification separate. A full sequential reference costs
2047 additions at coverage 1024 or 8191 at 4096. Each case repeats that work for its
zero control. Each aggregate audit repeats 122856 reference additions for main
and another 122856 for zero controls, plus separately recorded setup and checks.

#pagebreak()
== Costs and retained uncertainty
Paired-tail handling removes the direct tail but adds a paired block and changes
polynomial work. All observed layout/cost rows, including this tradeoff and
FLINT conversions, appear in RESULTS.md and the native JSON. No common unit
combines group additions, outside-group extension calls, FLINT internals,
conversion counts and logical slots. No total acceleration is inferred.

Group calls are actual instrumented API calls. Fixed setup imports/primality/
irreducibility counts are source-derived invocations. Group/GMP/FLINT internals,
unrecorded helper conversions, allocation, parsing, serialization and rejected
solver internals remain opaque. Logical point/coefficient slots are not peak
bytes. Native wait4 receipts retain argv, wall and CPU clocks, maximum RSS and
exit for every command. Fresh compilation shares arithmetic; the sequential
reference is a different search path, not independent field/group arithmetic.

The strict checker re-imports original points and recomputes complete reference
walks and signed qualifications. It checks schemas/counter invariants and exact
fresh equality, but does not independently regenerate all polynomial/FLINT
counter values. Only nine named duration/RSS observations are excluded.

== CM reconciliation and next obligation
The degree-311 kernel's Frobenius order five explains its Fp5 coordinates; it does not
make the horizontal ideal class order five. The retained signed evaluator transports
E⁴ into E′⁴. It supplies no cheap same-curve action. Earlier Round 44 already
cached a fifth orbit coordinate: rotation is a permutation, while its generic
translation updates all five coordinates. Round 47 tested a three-coordinate
transition; Round 48 extraction still requires a point-descending invariant.
These prior mechanisms should not be renamed as a new selector.

Round72 already computes and checks k=(j−alpha)/(j+beta) when a useful witness
with nonzero denominator is found. The remaining construction is a priced
coordinate method for locating or narrowing j across the full subgroup. Simply
extending the same prefix again does not provide it. Complete finite control,
failed selections, recovery and original-point verification must accompany any
new selector. Full-order extraction remains open.

== Reproduction and custody
Source #link("https://github.com/isogeny-labs/crypto/pull/6129")[PR 6129], head
3167e8e8b7fa3e8d9cdc5ee3ce38ae064fb42e13: 36 remote study blobs matched before
any scientific call. All 199 frozen bindings passed before and after each
schedule. The record was initialized with commit_dirty:false.

Original: 19:39:29–19:39:46Z, 25 commands. Fresh: 19:40:05–19:41:07Z, 66 commands:
58 success exits and eight required rejection exits; both wrappers exit 0.
Outer clocks 17.69s/61.86s include different workloads and are descriptive.
Host b7106ef79ae4, Xeon8573C; CPU 0, 120 seconds/2 GiB per native command. No L2 or
statistical timing admission. Local/Git custody is retained; S3 is unadmitted.

Extract publication/original.tar.xz and publication/qualification.tar.xz at the
repository root; verify their retained output-sha256.txt manifests and
publication/RESULT_INPUTS.sha256. The latter binds exact audit and public_Q
case copies used by this report. Keep all original paths and failed development
logs. New execution requires a new record and exclusive output directories.

Full native ledger tables: RESULTS.md. Frozen method: PROTOCOL.md and RUN.md.
The source README and prospective PDF retain their pre-run wording. This report
adds the completed evidence without changing frozen bytes. Prior inherited
artifact-store, lesson-ID and registry issues remain; no full-suite-green claim.
