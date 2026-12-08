# Run report: E40 five-column ordinary-CNF B16

Run date: 2026-12-08 UTC

Cell: p=8191, B=16, nine public Dickson columns

Standing: `[pcc:unverified]`

## Purpose and frozen boundary

This was the first and only launch under the separately committed ordinary-CNF
B16 protocol. It tested the same typed five-selector elliptic-curve circuit as
the merged G0 study after removing only the rejected CNF-XOR arm. Candidate
inputs contained the public curve, base and target. Expected labels, supplied
witnesses, secret scalars, discrete logarithms, pair tables, half tables,
complete assignment lists and grader output were excluded.

The source, release executable and inherited solver toolchain were receipt-bound
on PR #7275 before relation generation. Each solver child received one thread,
a 120-second wall cap, a 2 GiB address-space cap and a 2 GiB file cap. All four
rows were attempted once in the committed order; no solver option, cap,
encoding or target changed after an outcome.

![Registered B16 outcomes](../../b16-outcome-flow.png)

## Execution and registered outcomes

| Backend | Target | Outcome | Required check |
| --- | --- | --- | --- |
| CaDiCaL CNF | planted | SAT at 102.690 solver s | model replay passed |
| CryptoMiniSat CNF | absent | timeout at 120.022 runner s | no verdict |
| CryptoMiniSat CNF | planted | timeout at 120.012 runner s | no verdict |
| CaDiCaL CNF | absent | timeout at 120.016 runner s | no verdict or certificate |

The completed CaDiCaL row recorded 659,907 conflicts, 2,041,512 decisions,
300,900,355 propagations and 35,929 restarts. Its sampled peak RSS was
131,497,984 bytes. The three timed-out rows emitted no complete native counter
set. Their sampled peaks were 200,007,680 bytes, 201,691,136 bytes and
130,674,688 bytes respectively, well below the address-space cap.

One of four required rows completed with an admitted verdict. The protocol
therefore rejects this representation at B16 and does not admit the held
p131071 cell.

## Formula shape and finite growth

| Target | Semantic bits | Signed assignments | Variables | Clauses |
| --- | ---: | ---: | ---: | ---: |
| planted | 25 | 4,032 | 98,661 | 339,665 |
| absent | 25 | 4,032 | 98,251 | 338,211 |

The assignment space grew 126-fold from B8, while serialized formula size grew
by less than one percent. On the sole completed matching row, CaDiCaL planted
conflicts grew 1.6361-fold, decisions 1.3613-fold, propagations 1.6020-fold and
restarts 1.3324-fold from G0. Those diagnostic ratios do not satisfy the
registered scaling gate because the other three B16 verdicts are missing.

Wall readings remain shared-host diagnostics and are not a cross-backend speed
comparison.

## Post-solver truth and replay

Only after every candidate solver exited, the isolated grader enumerated all
4,032 signed assignments per target. It charged 20,160 affine additions per
target, recovered indices `[0,1,2,3,4]` with all-positive signs for the planted
target, and found no witness for the absent target.

Post-run checks reproduced both formula hashes, replayed the CaDiCaL SAT model
with independent affine arithmetic, reproduced both truth-grade files byte for
byte, parsed every JSON artifact, and matched all 51 original post-call
manifest entries before custody compression.

## Evidence and Git-only custody

The pre-call manifest records exact top-level argv, working directory, start
time, receipt hashes, executable hashes, solver order, formula identities and
limits. The post-call manifest binds 51 original artifacts.

CaDiCaL wrote a 276,273,063-byte trace on the SAT row and a 373,411,840-byte
partial trace on the timed-out absent row. Neither is a negative certificate.
After all solver calls, both were replaced by deterministic gzip members of
50,854,959 and 70,394,347 bytes. `gzip -t` passed, decompression reproduces the
raw SHA-256 values, and `CUSTODY_COMPRESSION.json` binds the replacement. Per
owner direction, all artifacts remain in Git and no S3 call was attempted.

## Accounting caveat

The raw summary initializes `forbidden_counters_zero=false` for a timed-out
CryptoMiniSat call because the wrapper was killed before emitting normalized
JSON. Both timeout stdout files are empty. Those solver-side counters are
therefore unavailable, not observed nonzero. The public-input pre-call checks
and both formula-generation forbidden counters are zero. The derived
`ANALYSIS.json` records the null interpretation without modifying raw output.

## Operational incident

The first top-level launch selected a fresh nested output child whose parent
did not exist. It stopped at directory creation before generating a relation,
rendering a formula or invoking a solver. Creating only the parent and
repeating the identical native runner argv was the sole operational retry.
`LAUNCH_INCIDENT.md` retains the exact boundary.

## Conclusion

The direct exact five-selector EC circuit is closed at B16 for these ordinary
CNF backends and registered limits. No solver row is rerun or tuned. Any next
SAT experiment must change the predicate or representation materially; the
separate m3 relation-enumeration/AllSAT proposal is a different lead and must
charge relation yield, blocking clauses, linear algebra and descent before
promotion. This run makes no M61, asymptotic, complete-ECDLP, matched-rho or
security claim. `[pcc:unverified]`

