# Round72 extractor implemented; CM transport preserves its work

The native coordinate-input extractor passes the complete original Round72
finite scope and all prescribed P192 prefix controls. The separate CM arm
passes too: full transport preserves every witness set and recorded solver
operation ledger. This use of the CM endomorphism adds transport work; it
does not reduce the extraction work measured here.

Run: `runs/local-20261130-a`, benchmark record
`20261130T0302Z-p192-round72-extractor`. Frozen source published in #5808 at
`8b50168925b9e5a30ed7eb19c93cebd567f61b99`, with all 26 remote blobs checked
before execution. Native evidence: `qualification/AUDIT.json`; complete
source, protocol, raw rows and replay commands accompany this report.

| Prescribed control | Exact observed result |
| --- | --- |
| All k on F11/r7, F17/r19 and F211/r199, two layouts | 450/450 scalar answers pass; includes 12 coordinate shortcuts |
| U=O and U=2(G-Q), all nontrivial finite k/layouts | 876/876 witnesses localized; zero denominator rejected |
| Complete CM transport on F211 | 398/398 identical witness sets and solver ledgers |
| CM applied only to Q | 398/398 return lambda*k; original k rejected for every nonzero target |
| Historical P192 planted-U controls | 24/24 localize the recorded witness and reject zero denominator |
| Synthetic P192 U=G targets | 9/9 recover with final scalar verification |
| Actual public_Q, mu_G, relation_lambda_G | 3/3 have no hit within indices 0..26 |

The last row says nothing about indices outside the fixed prefix. The synthetic
targets were deliberately chosen to put their witness in that prefix. Their
generating scalar is available only to the fixture harness; `solve` receives
coordinates, public labels and layout parameters. The CLI `--solve` exposes
that same boundary for supplied coordinate inputs. No O(r) table or coverage
bitmap is allocated by the candidate.

## CM and the actual operation tradeoff

F211 has the explicit cubic automorphism psi(x,y)=(14x,y), calibrated on the
public generator with eigenvalue 106 modulo 199. Transporting G,Q,P,U preserves
k; transporting Q alone changes the logarithm relative to the unchanged G.
The experiment exercises these actions through complete coordinate extraction,
not solely through known scalar-action identities.

![Exact native operation totals](cm-costs.svg)

| F211 layout, 199 standard targets | Group-addition calls | Multiplications outside group calls | Baby/chunk evaluations |
| --- | ---: | ---: | ---: |
| sqrt, b=7 | 27,267 | 1,513,514 | 6,895 |
| cubic, b=35 | 50,345 | 616,494 | 6,895 |

Each full-CM counterpart has exactly the same values and the same per-target
stage ledgers. Complete transport adds 1,590 field multiplications over the
398 cases. Public-generator calibration adds 20 group-addition calls and one
field multiplication; the small root searches are outside these counters.
The layout tradeoff is real: fewer field calls in the cubic layout accompany
more group calls. The cubic layout has a 57-index direct tail, versus four in
the sqrt layout. These are separate operation units; no wall-time advantage
or weighted sum is inferred.

CM context from the reviewed Jao–Miller–Venkatesan table: P192 has c_pi=1.
Its degree311 kernel's five-step Frobenius action is not a five-edge CM class
cycle; this F211 automorphism control is not a P192 endomorphism construction.

## Qualification, failures and costs

Both scientific commands completed with exit 0 and unchanged pre/post hashes.
A fresh O2 build reproduces both full output files byte for byte. A changed
small scalar and changed P192 witness each fail replay specifically with
`full native replay differs`. The native audit checks complete membership,
recovery equations, summary counters and all 1,362 incremental rows. Every
standard finite target also rejects a rational shift and altered scalar;
every nontrivial finite target rejects the wrong witness sign.

One qualification attempt failed before arithmetic: the inherited 4 MiB reader
limit rejected the 4.3 MiB pretty small result. The failed stderr is retained.
Fresh native output/cmp and lossless compact transport resolve the check without
changing any frozen evaluator or result. See `QUALIFICATION.md`. The first
evidence-utility build had an indentation warning, fixed before invocation;
both build logs remain. There were no scientific retries or omitted cases.

Candidate ledgers include guards, labels, layout, centres, product formation,
evaluation, localization, signed witnesses, tail, scalar inversion and final
verification. Group calls are opaque; field counts outside them are not a
complete expanded field cost. Logical point/coefficient slots are not peak RSS.
Fixture generation, reference work, parsing, prime/irreducibility checks,
allocation and GMP internals are included in whole-command resource receipts,
not expanded into the candidate ledger. The direct reference shares arithmetic
primitives; fresh replay is not independent replication.

Resource receipts: Xeon Platinum 8573C, CPU0, one native process, 2 GiB cap,
120-second deadlines. Small/P192 whole commands took 19.407691/0.426404 seconds
and peaked at 27,816/14,208 KiB RSS. These include controls and reference work;
they are not solver latency measurements. Both wrappers report uncontended,
with 0.05/0 observed competing CPU seconds, but PSI is unavailable and host
visibility is partial. No A/A timing comparison or L2 admission is claimed.

S3 checkpoint push failed because no AWS profile or upload token is available.
The inherited local/Git custody exception applies; exact error and source
readback are retained in `publication/`. All raw evidence remains in Git.

## What this unlocks next

Round72's finite coordinate extractor is now executable and reproducible.
The next implementation targets are paired handling of the long clipped tail
and a genuinely faster multipoint backend. A prospective CM optimization must
reduce actual products/queries or per-query cost after charging transport;
complete transport by itself did not do that. Full-order P192 extraction,
the faster multivariate interface and independent arithmetic replication remain
open. The earlier degree311 benchmark is separate and unchanged.

Reviewed sources and exact formulas are linked in `PROTOCOL.md`. Existing
degree311 dashboards and immutable reports were checked and left unchanged
because this run does not measure those evaluators. This report, plot data
source, native qualification and progress-count exporter describe the new scope.

Raw SHA256: small `f390669d132e28058d503719e44b33d2879f23363d6f0f82ffc24777ee5a8b82`;
P192 `6daebbebb20a051541bce709c898f1b2b6f120aa99d7bd3fbf43760868893fce`.
