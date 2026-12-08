# Run report: prime-field m3 projected-AllSAT B8

Run date: 2026-12-08 UTC

Cell: `p=131071`, prime subgroup `r=3541`, `B=8`, two public targets

Standing: `[pcc:unverified]`

## Purpose and frozen boundary

This run tested whether incremental SAT could completely enumerate canonical
signed three-point relations from an exact prime-field elliptic-curve circuit.
The predicate was

```text
(-1)^e1 P_i + (-1)^e2 P_j + (-1)^e3 P_k = T,
0 <= i < j < k < 8.
```

The candidate saw only public coordinates. Labels, target scalars, planted
witnesses, factor-base logarithms, pair or half tables, truth sets and rank
state were quarantined from candidate arguments and parsers. The source,
lockfile, three release executable hashes and pre-call inputs were committed
before the first solver process. `[pcc:unverified]`

Each candidate child used one thread, a cumulative 120-second wall cap, a 2 GiB
address-space cap and a 2 GiB output cap. Calls were attempted once in the
registered order. G0 required all four backend/target rows to terminate in
checked UNSAT after every checked projected model; any timeout stopped rank and
larger rungs.

![Registered B8 outcomes](../../m3-b8-outcome-flow.png)

## Execution and registered outcomes

| order | backend | target | outcome | command wall | peak RSS |
| ---: | --- | --- | --- | ---: | ---: |
| 1 | CaDiCaL 3.0.1 | planted | hard timeout; no result JSON | 120.021 s | 132,059,136 B sampled |
| 2 | CaDiCaL 3.0.1 | absent | exhausted UNSAT; zero models | 109.730 s | 131,174,400 B candidate |
| 3 | CryptoMiniSat 5.8 | planted | one model, then UNSAT | 46.983 s | 142,880,768 B candidate |
| 4 | CryptoMiniSat 5.8 | absent | hard timeout; no result JSON | 120.023 s | 149,618,688 B sampled |

The complete CaDiCaL absent row used 109.687 candidate wall seconds and
109.606 CPU seconds, with 331,969 conflicts, 947,711 decisions and
402,368,343 propagations. The wrapper's raw restart value `-1` means that the
native statistic was unavailable.

The complete CryptoMiniSat planted row used 46.964 candidate wall seconds and
46.895 CPU seconds. Its first call returned the unique relation after 46.161
seconds and 108,941 conflicts; the 12-semantic-literal blocking clause then led
to terminal UNSAT in 0.561 seconds and 265 further conflicts. Aggregate counts
were 109,206 conflicts, 200,139 decisions and 146,759,964 propagations. The
decoded `[0,1,2]`, `[+,+,-]` row passed circuit and independent affine replay.
`[pcc:unverified]`

Two of four required rows therefore completed. The normalized summary records
`solver_complete=false`, `admitted_to_rank=false` and
`direct-projected-allsat-rejected-or-censored`. The 16-target rank stream,
B16 controls and held-out B32 controls were not invoked.

## Formula shape and candidate isolation

| target | semantic bits | assignments | variables | clauses | bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| planted | 12 | 448 | 77,390 | 267,384 | 5,106,541 |
| absent | 12 | 448 | 77,420 | 267,514 | 5,109,461 |

Rendering took 142.320 ms and 133.128 ms respectively. Both circuits contained
exact 17-bit Mersenne arithmetic, two complete mixed additions and projective
equality against the public target. Pre-call and formula counters for every
forbidden input category are zero. Both complete solver rows repeat those zero
counters. Timeout-side solver counters are null because the bounded processes
were killed before emitting candidate JSON; they are unavailable, not observed
nonzero.

## Independent grade and native reference

Only after every candidate child exited, the isolated grader enumerated all
448 semantic assignments per target. It found one planted relation and no
absent relation. The two complete solver sets equal the relevant truth sets,
and the exact native 2+1 reference returned the same two sets. `[pcc:unverified]`

Each grader target charged 896 affine additions, 896 inversions and 32,256
field multiplications. The native implementation reported 112 pair entries,
112 distinct keys, a 5,376-byte payload lower bound, 112 setup additions, 16
query additions and 16 probes per target. Because this implementation rebuilt
the table for each grade, its 117.400 µs planted and 76.757 µs absent wall
readings include separate setup and are not the protocol's shared-table wall
measurement. Exact normalized accounting for both targets is one 112-addition
setup plus 32 query additions and 32 probes.

## Custody and replay

The pre-call manifest contains 23 hash-bound identities and records zero prior
solver calls. The candidate, grader and runner hashes match the separately
committed executable receipt. Candidate-visible relation files use only
neutral `case-NN` IDs.

The post-call manifest binds 56 artifacts. Every recorded byte length and
SHA-256 value rehashed successfully; both complete candidate result sets match
the isolated grades; every returned row independently replays; and projected
duplicate counts are zero. The two timeout command records retain signal 9,
wall lower bounds and sampled memory without inventing missing solver counters.
`[pcc:unverified]`

All evidence remains in Git at the user's direction. No S3 operation was
attempted.

## Operational incidents

Before preparation, the first command found that the new `evidence/` parent
directory did not exist and stopped before creating the selected output,
generating a fixture or invoking a scientific child. Creating only that parent
and repeating the unchanged preparation command was the sole operational
retry.

Tracking PR #7305 merged at the pre-call custody head while the controls were
running. The mandatory pre-push check prevented later commits from being sent
to that merged branch; raw outcomes and this report moved unchanged to draft
successor PR #7308. This repository event did not alter an executable, input,
limit or call.

## Interpretation

The direct exact projected-AllSAT representation is stopped at B8 under these
registered backends and limits. The complementary backend/target timeouts show
case-dependent solver behavior, but the incomplete matrix does not support a
scaling fit or solver-family lower bound. No row is rerun or tuned.

Independently of finite timing, an ideal constant-time m3 query still requires
`Theta(r/B^2)` targets for `Theta(B)` rows and `Theta(B^2)` sparse linear
algebra. Their balance is `Theta(r^(1/2))`, so this relation structure cannot
provide the sought `r^(2/5)` exponent. This run makes no M61, complete-ECDLP,
matched-rho or security claim. `[pcc:unverified]`
