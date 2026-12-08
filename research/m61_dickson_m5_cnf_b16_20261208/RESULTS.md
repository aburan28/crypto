# Result: ordinary-CNF five-column selector stops at B16

Date: 2026-12-08 UTC. Run: `evidence/b16_20261208T0220Z`.
Standing: `[pcc:unverified]`.

## Outcome

The separately frozen ordinary-CNF successor is rejected at p8191/B16 under
the unchanged one-thread, 120-second and 2 GiB child limits. CaDiCaL completed
the planted row with a checked model. Both CryptoMiniSat rows and the CaDiCaL
absent row timed out without a verdict. Three required rows therefore lacked
checked outcomes, and no held-field successor is admitted.

![B16 outcome flow](b16-outcome-flow.png)

| order | target | backend | result | runner wall | recorded work |
| ---: | --- | --- | --- | ---: | --- |
| 1 | planted | CaDiCaL CNF | SAT; model replay passed | 102.722 s | 659,907 conflicts; 2,041,512 decisions; 300,900,355 propagations |
| 2 | absent | CryptoMiniSat CNF | timeout; no verdict | 120.022 s | counters unavailable |
| 3 | planted | CryptoMiniSat CNF | timeout; no verdict | 120.012 s | counters unavailable |
| 4 | absent | CaDiCaL CNF | timeout; no verdict or certificate | 120.016 s | counters unavailable |

Wall readings are shared-host diagnostics, not cross-backend speed claims.

## Formula and truth controls

The B16 planted formula has 98,661 variables and 339,665 clauses; the absent
formula has 98,251 variables and 338,211 clauses. Both have 25 semantic bits,
4,032 signed assignments and zero formula-generation forbidden counters. No
CNF-XOR formula was rendered.

After every solver exited, the isolated grader enumerated all 4,032 assignments
for each target and charged 20,160 affine additions per target. It recovered
the planted witness `(indices=[0,1,2,3,4], signs=[+,+,+,+,+])` and confirmed
that the absent target has no witness in the frozen space.

The completed CaDiCaL planted row grew only 1.6361x in conflicts and 1.3613x
in decisions from B8 while the semantic space grew 126x. That isolated row
cannot activate the scaling rule because the other three required B16 rows did
not complete.

## Independent replay and custody

Before custody compression, all 51 entries in the post-call manifest matched
their recorded lengths and SHA-256 values. Both formulas passed the strict
parser/checker again; the CaDiCaL SAT model independently replayed to the same
five indices/signs; both isolated truth-grade files reproduced byte for byte;
and every JSON artifact parsed.

CaDiCaL emitted a 276,273,063-byte SAT-side trace and a 373,411,840-byte
partial absent trace. Neither is a negative certificate. They were replaced
losslessly by deterministic gzip members after all solver calls. The original
post-call manifest retains the raw hashes, and `CUSTODY_COMPRESSION.json` binds
both compressed members to those exact raw bytes. No S3 call was attempted.

The raw summary writes `forbidden_counters_zero=false` on both timed-out
CryptoMiniSat rows because the wrapper was killed before emitting normalized
JSON. Both stdout files are empty, so those solver-side counters are
unavailable, not observed nonzero. The pre-call exclusions and both formula
manifests remain zero. `ANALYSIS.json` preserves this normalization without
altering the raw summary.

## Scope

This closes the tested exact five-selector EC circuit with ordinary CNF at the
registered B16 rung and resource limits. It does not reject SAT generally,
finite-field Boolean circuits generally, or unrelated decompositions. It does
not establish an M61 relation rate, complete index calculus, asymptotic lower
bound, ECDLP improvement or security conclusion.
`[pcc:unverified]`

