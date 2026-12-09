# Result: direct m3 projected-AllSAT stops at B8

Date: 2026-12-08 UTC. Run: `evidence/b8_20261208T0523Z`.
Standing: `[pcc:unverified]`.

## Outcome

The frozen p131071/B8 screen completed two of four required solver rows.
CaDiCaL exhausted the absent target, and CryptoMiniSat returned the planted
relation and then exhausted its projected model set. The complementary
CaDiCaL-planted and CryptoMiniSat-absent rows reached the registered 120-second
hard cap without verdicts. The protocol therefore sets
`solver_complete=false` and `admitted_to_rank=false`; the rank stream, B16 and
held-out B32 were not run. `[pcc:unverified]`

![B8 projected-AllSAT outcome flow](m3-b8-outcome-flow.png)

| order | target | backend | registered outcome | wall |
| ---: | --- | --- | --- | ---: |
| 1 | planted | CaDiCaL | timeout; no verdict | 120.021 s command |
| 2 | absent | CaDiCaL | exhausted UNSAT; empty set matched | 109.687 s candidate |
| 3 | planted | CryptoMiniSat | one model, projected block, terminal UNSAT | 46.964 s candidate |
| 4 | absent | CryptoMiniSat | timeout; no verdict | 120.023 s command |

The complete CryptoMiniSat planted row decoded indices `[0,1,2]` and signs
`[+,+,-]`. Its 12-literal blocker contains only the semantic index/sign prefix;
both circuit reevaluation and independent affine replay passed. The CaDiCaL
absent row returned no model and a terminal UNSAT verdict. CaDiCaL's raw
`restarts=-1` is an unavailable-statistic sentinel, not a negative count.
`[pcc:unverified]`

The complete CaDiCaL row recorded 331,969 conflicts, 947,711 decisions and
402,368,343 propagations. The complete CryptoMiniSat row recorded 109,206
conflicts, 200,139 decisions and 146,759,964 propagations. Timeout-side native
counters are unavailable.

## Formula and quarantine controls

The candidate received only the public curve, eight ordered base points and
target coordinates under neutral IDs `case-00` and `case-01`. Expected labels,
target scalars, witnesses, factor-base logarithms, pair or half tables, truth
inventory and rank state remained in the isolated fixture/grader path. Every
pre-call and formula-level forbidden-input counter is zero; both completed
candidate rows also report zero forbidden counters. Timeout-side candidate
counters are unavailable because the bounded processes were killed before
writing result JSON. `[pcc:unverified]`

| case | variables | clauses | bytes | semantic domain | render wall |
| --- | ---: | ---: | ---: | ---: | ---: |
| case-00 | 77,390 | 267,384 | 5,106,541 | 448 | 142.320 ms |
| case-01 | 77,420 | 267,514 | 5,109,461 | 448 | 133.128 ms |

Each exact circuit has three selector words, three signs, two complete mixed
elliptic-curve additions and 17-bit Mersenne reduction. The formula manifests
charge 46 field multiplications, 200 field additions, two Jacobian doublings
and two mixed additions per target. Formula rendering occurred before solver
calls and is included in the custody tree, not hidden in solver time.

## Independent truth and native 2+1 reference

After all candidate children exited, the isolated grader enumerated all 448
canonical signed triples per target. It found exactly one planted row and no
absent row. Both native 2+1 outputs equal those truth sets, and every returned
row replayed with separate affine arithmetic. `[pcc:unverified]`

The grader implementation rebuilt its pair table separately for each target,
so its 117.400 µs and 76.757 µs wall readings are fresh-setup diagnostics and
must not be presented as a shared-table timing. The exact counters do permit
the protocol's intended normalization: one shared table costs 112 group
additions, 112 entries and at least 5,376 payload bytes; the two queries add 32
group additions and 32 probes. Thus the exact two-target native total is 144
group additions plus lookups. No solver/native wall-speed ratio is claimed.

## Custody and replay

The pre-call manifest froze 23 identities before any solver call. The
post-call manifest binds 56 files, including all four command records, both
complete result JSON files, independent grades and the normalized summary.
All 56 recorded byte lengths and SHA-256 values rehashed successfully. Both
complete candidate sets matched truth, every returned witness replayed, and
no projected duplicate appeared. `[pcc:unverified]`

The source, lockfile and executable receipt predate fixture generation. The
scientific launch used clean commit `48bb2cfc59`; the result custody is in Git,
and no S3 call was attempted.

## Static ceiling and scope

For subgroup order `r` and base size `B`, a random target has expected signed
triple yield `Theta(B^3/r)`. Collecting `Theta(B)` rows therefore requires
`Theta(r/B^2)` targets even with a perfect constant-time relation oracle, while
sparse linear algebra costs `Theta(B^2)`. Balancing at
`B=Theta(r^(1/4))` leaves `Theta(r^(1/2))` total work. Consequently this m3
collector cannot supply the sought `r^(2/5)` exponent even under its idealized
oracle assumption. `[pcc:unverified]`

The finite outcome rejects only this direct exact projected-AllSAT
representation at B8 under the registered CaDiCaL/CryptoMiniSat, one-thread,
120-second and 2 GiB limits. It does not reject SAT generally, Boolean
finite-field arithmetic generally, or materially different predicates. It
makes no M61, complete-index-calculus, matched-rho, security or asymptotic
solver lower-bound claim. `[pcc:unverified]`

Sources and interpretation were frozen in [PROTOCOL.md](PROTOCOL.md), including
the prior binary AllSAT, prime-field SMT, native m3, selector-SAT and certified
E40 toy studies. The machine-readable derivation is
[`ANALYSIS.json`](evidence/b8_20261208T0523Z/ANALYSIS.json); raw outcomes remain
beside it.
