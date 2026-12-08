# Five-column E40 selector-SAT result

Date: 2026-12-08 UTC

Outcome: **the registered CNF-XOR encoding is rejected at G0; ordinary CNF
remains a narrower live lead**

Standing: `[pcc:unverified]`. The records below are producer evidence; no
independently signed PCC verdict or end-to-end ECDLP claim is made.

## Result

The five-selector Boolean circuit was equivalent to direct elliptic-curve
arithmetic on every frozen test, and five of the six required G0 solver rows
completed correctly. The absent CryptoMiniSat CNF-XOR row reached the frozen
120-second wall limit without a verdict. Section 7 of the
[protocol](PROTOCOL.md) classifies any required G0 timeout as an encoding
rejection, so G1--G3 were not launched in this study.

This rejects the registered native-XOR rendering/backend pair. It does not
reject the common typed circuit or ordinary CNF: CaDiCaL and CryptoMiniSat on
ordinary CNF both completed the planted and absent G0 controls. It supplies no
asymptotic index-calculus result or M61 relation claim.

![G0 outcome flow: both ordinary-CNF backends completed both controls; the
required CNF-XOR absent row timed out and stopped the registered
protocol.](g0-outcome-flow.png)

## G0 outcomes

The isolated grader was run only after all candidate solver processes had
exited. It exhaustively checked all 32 signed assignments, recovered the
planted relation, and confirmed the absent target. Every SAT model passed full
gate reevaluation and independent affine EC replay. The CaDiCaL negative proof
was accepted by the pinned `drat-trim` binary.

| Backend/rendering | Case | Outcome | Check |
| --- | --- | ---: | --- |
| CaDiCaL 3.0.1, CNF | planted | SAT; 58.28 s; 403,342 conflicts | model replay |
| CaDiCaL 3.0.1, CNF | absent | UNSAT; 24.53 s; 141,846 conflicts | DRAT proof |
| CryptoMiniSat 5.8.0-rust1, CNF | planted | SAT; 8.704 s; 24,662 conflicts | model replay |
| CryptoMiniSat 5.8.0-rust1, CNF | absent | UNSAT; 49.949 s; 111,929 conflicts | matching proof |
| CryptoMiniSat 5.8.0-rust1, CNF-XOR | planted | SAT; 61.269 s; 87,054 conflicts | model replay |
| CryptoMiniSat 5.8.0-rust1, CNF-XOR | absent | timeout at 120.014 s | no verdict |

Wall time is diagnostic on the shared host. All calls used one thread, a 2 GiB
address-space cap, a 2 GiB output-file cap, and the first bounded outcome with
no retry or tuning. The timed-out process reached only about 146 MB sampled
RSS, so the observed refusal is time, not memory.

## Circuit and formula size

The planted and absent circuits differ slightly because target constants are
propagated during gate construction.

| Quantity | Planted | Absent |
| --- | ---: | ---: |
| semantic assignments | 32 | 32 |
| semantic input bits | 20 | 20 |
| Boolean variables | 98,016 | 97,613 |
| AND gates | 54,393 | 54,211 |
| XOR gates | 43,603 | 43,382 |
| ordinary CNF clauses | 337,627 | 336,197 |
| CNF-XOR ordinary clauses | 163,215 | 162,669 |
| native XOR rows | 43,603 | 43,382 |
| ordinary CNF bytes | 6,468,594 | 6,440,121 |
| CNF-XOR bytes | 3,762,195 | 3,747,645 |

Each circuit contains four strict index comparators, four mixed Jacobian
additions, four exceptional-branch doublings, 88 field multiplications, and
388 field additions. All forbidden candidate counters were zero. No expected
label, witness, secret scalar, discrete logarithm, pair table, half table, or
grader record entered a candidate solver process.

## Interpretation and next lead

Native XOR reduced the serialized constraint count but was the slowest arm on
both target classes and failed the tiny absent control. The next experiment
must therefore be separately frozen as a CNF-only discriminator: retain the
same canonical circuit and exact proof/model checks, drop the rejected native
XOR arm, and test the p8191/B16 planted/absent pair with CaDiCaL CNF and
CryptoMiniSat CNF. This is justified by both CNF solvers completing G0, not by
changing the failed protocol after observing its result.

If either CNF backend fails B16 under unchanged limits, close selector SAT at
that rung. If both complete, compare conflicts and propagations with the 4,032
transparent assignments before considering the held 17-bit cells. A finite
completion would still not establish subgeneric scaling.

## Evidence and custody

- [Benchmark record](../../benchmarks/records/20261208T0131Z-m61-dickson-m5-selector-sat-g0.json)
- [Descriptive run report](reports/g0_20261208T0115Z/RUN_REPORT.md)
- [Editable G0 outcome diagram](g0-outcome-flow.svg)
- [Cell summary](evidence/g0_20261208T0115Z/summary.json)
- [Pre-call manifest](evidence/g0_20261208T0115Z/pre_call_manifest.json)
- [Original 82-artifact post-call manifest](evidence/g0_20261208T0115Z/post_call_manifest.json)
- [Lossless proof-compression receipt](evidence/g0_20261208T0115Z/CUSTODY_COMPRESSION.json)
- [Absent CaDiCaL proof-check record](evidence/g0_20261208T0115Z/commands/check-proof-case-b-cadical-cnf.record.json)
- [Timed-out CNF-XOR record](evidence/g0_20261208T0115Z/commands/solve-case-b-cms-xnf.record.json)

All 82 original post-call identities were independently checked before custody
compression. The two DRAT traces were then replaced by deterministic gzip
members because the SAT-side trace exceeded GitHub's single-file limit.
`gzip -t` passed, and decompression reproduces both original SHA-256 values.
The owner directed Git-only custody, so no S3 upload was attempted.
