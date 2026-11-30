# The tested degree311 endpoint preserves Round72 extraction and adds transport

All 72 bounded solver outputs pass the native arithmetic checks on the source curve
and the constructed degree311 codomain. Every same-arm endpoint comparison
has an identical solver-stage ledger: 36 of 36 cases. The map preserves the
selected witness sets, rejection behavior and recovered scalars, but adds the
recorded transport work. This endpoint and fixed matrix show no reduction in counted solver work.
This does not rank CPU timings or establish a universal statement about CM.

The matrix uses nine synthetic coordinate-only inputs at coverage 257, width 16,
with four unchanged solver arms on both curves. Each endpoint/arm returns six
scalars, two no-hits and one zero-denominator rejection. The 48 successful
original-G,Q verifications repeat six planted target recoveries across the
arms/endpoints; they are not 48 independent targets or an unknown full-order
P192 solution. Fixture answers are separate from every public solver input.

The two positive families are U=G and U=G+Q, with witness indices 16, 17, 256.
Witness 257 lies outside the fixed interval 0 <= j < 257 and remains a no-hit.
Q=[2]G,U=G-Q produces witness 1 with numerator 0 and denominator 0, which is
rejected. Paired-tail arms retain their clipped out-of-prefix candidates.
The full bounded reference walks, scalar checks and signed map checks agree.

## Charged and opaque boundaries

[Native summary](publication/endpoint-summary.json) preserves every solver
stage total and all 36 endpoint comparisons. Each individual case report keeps
its source/codomain results, original-point checks, complete references and
full transport receipt. Surface hashes are compared across evaluator backends
only within an endpoint; they are not assumed invariant across curves.

| Additional recorded boundary | Native count |
|---|---:|
| Supplied-map setup receipts retained | 9 |
| Full-point transport calls | 36 |
| Extension-capable map multiply calls | 34,092 |
| Extension-capable map add calls | 33,768 |
| Map inverse calls | 36 |
| Included map curve guards | 72 |
| Separate original-point verification group additions | 14,392 |
| Separate bounded-reference group additions | 9,234 |

Map calls include G,Q,P,U independently for every fixture, even repeated points.
All nine complete map reconstructions are retained and are not amortized into
one build. Horner, membership and canonical checks are included in map counters;
counts with different meanings are not added into a group-addition equivalent.
The 14,392 original-point group additions and 9,234 reference additions belong
to the native qualifier, separately from each solver's own final-verification
stage and the measured command boundary. Qualification recomputes each of the
72 solver results; those repeated computations are qualification work.

Map setup, input import, source/subgroup/label guards, conversion and target
verification have separate native duration receipts. Every solver command has
an outer native wait4 receipt including startup/timeout/taskset overhead.
GMP, FLINT, primality/field checks and uninstrumented group internals remain
opaque where not explicitly counted. Their execution is retained in process
resources; these receipts are not primitive-operation totals or timing ratios.
The supplied kernel generator's discovery remains unperformed and unpriced.

The first schedule completed 92 commands, all exit 0, in 13.922 wrapper seconds.
This is a descriptive run duration, not an A/A-admitted speed measurement.
The current scope has no matched rho comparison, cold ECDLP price or S-score.

## Source custody and qualification

The v2 implementation is a1bbcd49c6c, published through source commit
1c73d8e161798da6500adcd8235b2091f183ac4b in [PR #6054](https://github.com/isogeny-labs/crypto/pull/6054)
before the first complete command. All 36 study blobs were compared with remote
Git; all 206 v2 frozen source/input/runtime hashes passed before and after the
first run. The native driver uses an adapter that renames only the old
extractor's outer main function; predecessor scientific sources are unchanged.

The initial unversioned freeze 3075340dab2 was never executed. Pre-call review
found that whole-file float rejection would reject legacy descriptive timing
ratios in a certificate. V2 parses only those two exact-hash-pinned legacy
containers permissively; all mathematical coefficients remain canonical strings,
and new public inputs/results still reject floats. Both freezes and development
compiler failures remain in Git. No scientific result was erased by the fix.

Fresh O2 calls and all nine per-case semantic comparisons passed, but the
original final replay aggregation failed with `missing file bindings`.
Unqualified `bind` calls selected `std::bind` for some argument categories,
leaving incomplete or empty hash maps. The first record 1656Z remains invalid;
[FIRST_ATTEMPT.md](FIRST_ATTEMPT.md) and its PDF preserve that failure.

A separately published native JSON/OpenSSL supplement subsequently passed.
It compared and bound the existing complete original/fresh scope, recomputed
summary counters, checked all 92 original successful command receipts plus 90
fresh successes and the retained failed aggregate, and emitted 1,172 file
bindings. No original transport or solver output was regenerated. This is byte
binding and metadata qualification, not new independent curve arithmetic.

All four previously unreached prospective mutations then rejected with their
specified errors: target y (`transport target off curve: Q`), cost/scalar
(`native solver result/cost replay mismatch: ug_t16/target/3`), and scope
(`exact nine-fixture roster required`). The final native checker bound 1,213
files and verified the mutation source/output hashes, argv, exits and rejection
classes. [Final native receipt](publication/requalified-summary.json) and
[complete binding receipt](publication/complete-bindings.json) preserve the
new qualification; [raw supplement archive](publication/requalification.tar.gz)
and [hash manifest](publication/REQUALIFIED.sha256) preserve all command evidence.

Supplement source d4de5d26d89 was published in
[PR #6072](https://github.com/isogeny-labs/crypto/pull/6072) before its execution;
all 36 changed study blobs and 216 supplemental hashes passed. Requalification
record 1716Z is separate from the invalid first record. Its 2.277 wrapper seconds
measure only supplementary checks/mutations, not another solver run or a speedup.
All original and supplemental native builds and failures remain retained.
Shared arithmetic is not independent arithmetic replication. [RUN.md](RUN.md)
describes reproduction and both qualification stages.

## Next concrete work

This closes the public-transport and bounded endpoint compatibility obligation.
The remaining evaluator lead is an exact base-field-x branch: evaluate D,N,M
in Fp, preserve signed extension y by base scaling, keep both full curve guards,
and use the generic path for nonrational x. Actual R_6S and rational G,Q,U can
exercise that branch; five saved translated shifts force fallback. That branch
is not implemented or benchmarked here. Full-order scalar extraction and a KU
backend remain open.
